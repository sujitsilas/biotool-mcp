"""Metadata-first triage for local tables, single-cell matrices and microscopy images."""

from __future__ import annotations

import csv
import gzip
import re
from itertools import islice
from pathlib import Path
from typing import Any

from ..config import CONFIG
from ..errors import BadParam, NotFound
from ._base import Ctx, tool


def _hdf5(path: Path) -> dict[str, Any]:
    import h5py

    def child(group, name):
        if isinstance(group, h5py.Group) and isinstance(group.get(name, getlink=True), h5py.HardLink):
            return group[name]
        return None

    def names(group):
        return [str(k)[:80] for k in islice(group.keys(), 20)]

    def shape(obj):
        if isinstance(obj, h5py.Dataset):
            return list(obj.shape)
        if isinstance(obj, h5py.Group):
            if "shape" in obj.attrs:
                attr = obj.attrs.get_id("shape")
                if attr.shape == (2,) and attr.dtype.kind in "iu":
                    return list(map(int, obj.attrs["shape"]))
            ds = child(obj, "shape")
            if (isinstance(ds, h5py.Dataset) and ds.shape == (2,) and ds.dtype.kind in "iu"
                    and not ds.external and not ds.is_virtual):
                return list(map(int, ds[()]))
        return None

    with h5py.File(path, "r") as h:
        out = {"groups": names(h)}
        for key in ("X", "matrix"):
            dims = shape(child(h, key))
            if dims is not None:
                out[f"{key}_shape"] = dims
        for key in ("obs", "var", "obsm", "layers", "uns", "features"):
            group = child(h, key)
            if isinstance(group, h5py.Group):
                out[key] = names(group)
        return out


def _image(path: Path) -> dict[str, Any]:
    import tifffile

    with tifffile.TiffFile(path) as image:
        page = image.pages[0]
        out = {"shape": list(page.shape), "axes": page.axes, "dtype": str(page.dtype),
               "tiled": bool(page.is_tiled), "svs": bool(image.is_svs)}
        mpp = re.search(r"\bMPP\s*=\s*([\d.]+)", page.description or "")
        if mpp:
            out["micrometres_per_pixel"] = float(mpp.group(1))
        return out


def _header(path: Path, ext: str) -> dict[str, Any]:
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        line = f.readline(131073)
    if not line.strip() or len(line) > 131072 or "\x00" in line:
        raise BadParam("Expected a nonempty, single-line header up to 128 KiB.")
    fields = next(csv.reader([line], delimiter="," if ext == ".csv" else "\t", strict=True))
    return {"n_columns": len(fields), "columns": [s[:80] for s in fields[:40]]}


@tool("bio.data.inspect", category="data")
def inspect(path: str, project_id: str = "", dry_run: bool = False, seed: int = 0, *,
            ctx: Ctx) -> None:
    """Inspect local file metadata without reading observations, expression values or pixels.

    Shapes use on-disk axis order. Names are previews of up to 20 keys per group or
    40 header fields. TIFF information is for the first page only.

    Args:
        path: H5AD, H5/HDF5, TIFF/TIF/SVS or CSV/TSV (optionally gzipped) path.
        project_id: Defaults to the active project.
        dry_run: Check path and format only.
        seed: Recorded for consistency.
    """
    if not path or "://" in path or "\x00" in path:
        raise BadParam("Provide a local file path.")
    p = CONFIG.resolve_input(path)
    if not p.is_file():
        raise NotFound(f"No local file at {p}.")
    ext = p.suffix.lower()
    table_ext = Path(p.name.lower().removesuffix(".gz")).suffix
    if table_ext in {".csv", ".tsv"}:
        kind = "table"
        ctx.suggest("bio.table.inspect")
    elif ext in {".h5ad", ".h5", ".hdf5"}:
        kind = "hdf5"
        ctx.suggest("cell.io.load_h5ad" if ext == ".h5ad" else "cell.io.load_10x")
    elif ext in {".tif", ".tiff", ".svs"}:
        kind = "image"
    else:
        raise BadParam("Expected a CSV, TSV, H5AD, H5, HDF5, TIF, TIFF or SVS file.")
    try:
        ctx.summary = {"file": p.name, "bytes": p.stat().st_size, "kind": kind}
        ctx.inputs = {"path": str(p.resolve()), "bytes": p.stat().st_size}
        if not dry_run:
            if kind == "table":
                ctx.summary.update(_header(p, table_ext))
            elif kind == "image":
                ctx.summary.update(_image(p))
            else:
                ctx.summary.update(_hdf5(p))
    except (OSError, ValueError, csv.Error, EOFError, IndexError, RuntimeError) as exc:
        raise BadParam(f"Cannot read {kind} metadata. Check file format and integrity.") from exc

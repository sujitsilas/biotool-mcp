"""Metadata-first triage for local tables, single-cell matrices and microscopy images."""

from __future__ import annotations

import csv
import gzip
import json
import re
from itertools import islice
from pathlib import Path
from typing import Any

from ..config import CONFIG
from ..errors import BadParam, NotFound
from ._base import Ctx, tool


def _hdf5(path: Path, obs_offset: int = 0) -> dict[str, Any]:
    import h5py

    def child(group, name):
        if not isinstance(group, h5py.Group) or not isinstance(
            group.get(name, getlink=True), h5py.HardLink
        ):
            return None
        obj = group[name]
        if isinstance(obj, h5py.Dataset) and (obj.external or obj.is_virtual):
            return None
        return obj

    # Reserve room for shapes and the result envelope. A generic size clamp could
    # otherwise shorten a page after its continuation offset has been computed.
    remaining = 2800

    def preview(group, *, offset=0, limit=20, budget=600, first=None):
        nonlocal remaining
        names = [first] if first else []
        used = len(json.dumps(names))
        cursor = offset
        for key in islice(group.keys(), offset, offset + limit):
            if len(names) == limit:
                break
            if key == first or not isinstance(key, str) or child(group, key) is None:
                cursor += 1
                continue
            size = len(json.dumps(key)) + 2
            if size + used <= min(remaining, budget):
                names.append(key)
                used += size
            elif names:
                break
            # Skip an oversized first key so the cursor always advances.
            cursor += 1
        remaining -= used
        return names, cursor

    def shape(obj):
        if isinstance(obj, h5py.Dataset) and obj.shape is not None:
            return list(obj.shape)
        if isinstance(obj, h5py.Group):
            if "shape" in obj.attrs:
                attr = obj.attrs.get_id("shape")
                if attr.shape == (2,) and attr.dtype.kind in "iu":
                    return list(map(int, obj.attrs["shape"]))
            ds = child(obj, "shape")
            if isinstance(ds, h5py.Dataset) and ds.shape == (2,) and ds.dtype.kind in "iu":
                return list(map(int, ds[()]))
        return None

    with h5py.File(path, "r") as h:
        out: dict[str, Any] = {}
        obs = child(h, "obs")
        if obs_offset and (not isinstance(obs, h5py.Group) or obs_offset >= len(obs)):
            raise BadParam("obs_offset is out of range. Use the previous next_obs_offset.")
        if isinstance(obs, h5py.Group):
            fields, cursor = preview(obs, offset=obs_offset, limit=50, budget=1800)
            out.update(obs=fields, obs_count=len(obs), obs_offset=obs_offset,
                       obs_truncated=len(fields) < len(obs) - obs_offset)
            if cursor < len(obs):
                out["next_obs_offset"] = cursor

        obsm = child(h, "obsm")
        xy = child(obsm, "X_umap")
        out["has_umap"] = isinstance(xy, h5py.Dataset) and xy.ndim == 2 and (
            xy.shape[1] >= 2 and xy.dtype.kind in "iuf"
        )
        if out["has_umap"]:
            out["umap_shape"] = list(xy.shape)
        if isinstance(obsm, h5py.Group):
            keys, _ = preview(obsm, first="X_umap" if out["has_umap"] else None)
            out.update(obsm=keys, obsm_count=len(obsm), obsm_truncated=len(keys) < len(obsm))

        out["groups"], _ = preview(h)
        for key in ("X", "matrix"):
            dims = shape(child(h, key))
            if dims is not None:
                out[f"{key}_shape"] = dims
        for key in ("var", "layers", "uns", "features"):
            group = child(h, key)
            if isinstance(group, h5py.Group):
                out[key], _ = preview(group)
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
            obs_offset: int = 0, ctx: Ctx) -> None:
    """Inspect local file metadata without reading observations, expression values or pixels.

    Shapes use on-disk axis order. Preview up to 50 obs keys, 20 other keys per
    group or 40 header fields. HDF5 counts include all keys, previews skip
    nonlocal arrays and links. TIFF information is for the first page only.

    Args:
        path: H5AD, H5/HDF5, TIFF/TIF/SVS or CSV/TSV (optionally gzipped) path.
        project_id: Defaults to the active project.
        dry_run: Check path and format only.
        seed: Recorded for consistency.
        obs_offset: Pass next_obs_offset from the previous HDF5 preview for more obs keys.
    """
    if not path or "://" in path or "\x00" in path:
        raise BadParam("Provide a local file path.")
    p = CONFIG.resolve_input(path)
    if not p.is_file():
        raise NotFound(f"No local file at {p}.")
    ext = p.suffix.lower()
    table_ext = Path(p.name.lower().removesuffix(".gz")).suffix
    if obs_offset < 0 or (obs_offset and ext not in {".h5ad", ".h5", ".hdf5"}):
        raise BadParam("Use a nonnegative obs_offset for HDF5 files only.")
    if table_ext in {".csv", ".tsv"}:
        kind = "table"
        ctx.suggest("bio.table.inspect")
    elif ext in {".h5ad", ".h5", ".hdf5"}:
        kind = "hdf5"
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
                ctx.summary.update(_hdf5(p, obs_offset))
        if kind == "hdf5":
            if (ext == ".h5ad" and ctx.summary.get("obs") and ctx.summary.get("has_umap")
                    and 0 < ctx.summary["umap_shape"][0] <= 1_000_000):
                ctx.suggest("bio.figure.split_umap")
            else:
                ctx.suggest("cell.io.load_h5ad" if ext == ".h5ad" else "cell.io.load_10x")
    except (OSError, ValueError, csv.Error, EOFError, IndexError, KeyError, RuntimeError) as exc:
        raise BadParam(f"Cannot read {kind} metadata. Check file format and integrity.") from exc

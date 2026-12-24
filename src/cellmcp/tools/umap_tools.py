"""Compare groups on one existing UMAP without loading an expression matrix."""

from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd

from ..config import CONFIG
from ..errors import BadParam, InvalidHandle, MissingEmbedding, MissingObsKey, NotFound
from ..memory import store
from ..style.palettes import CONTEXT_GREY, PRINT_GROUPS, natural_order
from ..tables import load_table, numeric_columns
from ._base import Ctx, tool
from ._panel import save_panel


def _h5ad(path: Path, split_by: str, color: str) -> pd.DataFrame:
    """Read only dense coordinates and the requested observation columns."""
    import h5py

    def child(parent, key, error=BadParam):
        if (not isinstance(parent, h5py.Group) or "/" in key or key in (".", "..")
                or not isinstance(parent.get(key, getlink=True), h5py.HardLink)):
            raise error(f"Expected a local H5AD field {key!r}.",
                        suggested_tool="bio.data.inspect")
        obj = parent[key]
        if isinstance(obj, h5py.Dataset) and (obj.external or obj.is_virtual):
            raise BadParam("External or virtual HDF5 arrays are not supported.")
        return obj

    def vector(obj):
        if not isinstance(obj, h5py.Dataset) or obj.ndim != 1 or len(obj) > 1_000_000:
            raise BadParam("Expected a 1D obs array with up to one million entries.")
        if h5py.check_string_dtype(obj.dtype):
            return obj.asstr()[:]
        if obj.dtype.kind not in "iufb":
            raise BadParam("Expected numeric or text observation values.")
        return obj[:]

    def column(obs, key):
        obj = child(obs, key, MissingObsKey)
        if isinstance(obj, h5py.Dataset):
            return pd.Series(vector(obj))
        if "codes" in obj:
            codes = vector(child(obj, "codes"))
            labels = vector(child(obj, "categories"))
            return pd.Series(pd.Categorical.from_codes(codes, labels))
        values = pd.Series(vector(child(obj, "values"))).convert_dtypes()
        mask = vector(child(obj, "mask"))
        if mask.dtype.kind != "b" or len(values) != len(mask):
            raise BadParam("Invalid nullable observation column.")
        return values.mask(mask)

    if not path.is_file():
        raise NotFound(f"No local H5AD at {path}.")
    try:
        with h5py.File(path, "r") as h:
            xy = child(child(h, "obsm", MissingEmbedding), "X_umap", MissingEmbedding)
            if (not isinstance(xy, h5py.Dataset) or xy.ndim != 2
                    or xy.shape[1] < 2 or xy.dtype.kind not in "iuf"):
                raise MissingEmbedding("Expected a dense numeric obsm/X_umap with two columns.")
            if len(xy) > 1_000_000:
                raise BadParam("Select a subset of at most one million cells.")
            obs = child(h, "obs")
            facet = column(obs, split_by)
            value = facet if color == split_by else column(obs, color)
            if len(facet) != len(xy) or len(value) != len(xy):
                raise BadParam("The obs columns and X_umap must have identical lengths.")
            return pd.DataFrame({"x": xy[:, 0], "y": xy[:, 1], "facet": facet, "value": value})
    except (OSError, ValueError, TypeError, KeyError, RuntimeError, IndexError) as exc:
        raise BadParam("Cannot read H5AD coordinates or observation columns.",
                       suggested_tool="bio.data.inspect") from exc


def _points(ctx: Ctx, source: str, split_by: str, color: str, x: str, y: str) -> pd.DataFrame:
    path = None
    if not source or "\x00" in source:
        raise BadParam("Provide a local file or project handle.")
    if source.lower().endswith(".h5ad") and "://" not in source:
        path = CONFIG.resolve_input(source).resolve()
    elif "/" not in source and not Path(source).suffix and not source.startswith("art_"):
        handle = store.resolve_dataset_ref(ctx.project_id, source)
        if not handle:
            raise InvalidHandle("Unknown dataset. Supply a registered handle or local path.")
        path = Path(store.get_dataset(ctx.project_id, handle)["path"])
        ctx.dataset_id = handle
        ctx.inputs["dataset_id"] = handle
    if path is not None:
        if (x, y) != ("UMAP1", "UMAP2"):
            raise BadParam("x and y apply to tables. H5AD uses the first two X_umap coordinates.")
        frame = _h5ad(path, split_by, color)
        ctx.inputs.update(source=str(path), bytes=path.stat().st_size, embedding="obsm/X_umap")
        return frame
    table = load_table(ctx.project_id, source)
    ctx.inputs.update(source=table.attrs["path"], sha256=table.attrs["sha256"], x=x, y=y)
    for key in (split_by, color):
        if key not in table:
            raise BadParam(f"Unknown column {key!r}.", suggested_tool="bio.table.inspect")
    xy = numeric_columns(table, [x, y])
    return pd.DataFrame({"x": xy[x], "y": xy[y], "facet": table[split_by], "value": table[color]})


def _levels(series: pd.Series, requested: list[str] | None, previous: list[str],
            limit: int, param: str) -> list[str]:
    observed = set(series.unique())
    if len(observed) > limit:
        raise BadParam(f"Too many levels for {param}. Select at most {limit} groups.")
    if requested is None:
        requested = previous + natural_order(sorted(observed - set(previous)))
    if (len(requested) > limit or len(set(requested)) != len(requested)
            or not observed.issubset(requested)
            or (param == "order" and set(requested) != observed)):
        raise BadParam(f"Supply {param} containing all observed groups once, up to {limit} slots.")
    if any(not s.strip() or not s.isprintable() or len(s) > 32 for s in requested):
        raise BadParam("Use printable group labels of up to 32 characters.")
    return requested


def _render_umap(tables, settings):
    """Draw all facets on identical coordinates with one key for the entire page."""
    import math
    import textwrap

    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.lines import Line2D

    data = tables["points"].astype({"x": float, "y": float})
    facets, marks = settings["order"], settings["marks"]
    cols = 2 if len(facets) == 4 else min(3, len(facets))
    rows = math.ceil(len(facets) / cols)
    context = settings["show_context"] and len(facets) > 1
    handles = []
    if not marks and settings["range"][0] == settings["range"][1]:
        # A constant measurement has a single key, never a fictitious color range.
        label = str(settings["range"][0])
        data["value"] = label
        marks = {label: ("#2267B5", "o", True)}
    if marks:
        for label, (ink, marker, filled) in marks.items():
            handles.append(Line2D([], [], linestyle="", color=ink, marker=marker,
                                  markerfacecolor=ink if filled else "white", markersize=6,
                                  label=textwrap.fill(label, 18)))
        if context:
            handles.append(Line2D([], [], linestyle="", color=settings["grey"], marker="o",
                                  label="Other panels"))
        longest = max(len(h.get_label()) for h in handles)
        columns = 5 if longest <= 12 else 3
        legend_height = 10 + 9 * math.ceil(len(handles) / columns)
    else:
        data["value"] = data.value.astype(float)
        norm = Normalize(*settings["range"])
        cmap = LinearSegmentedColormap.from_list("score", plt.cm.Blues([0.38, 0.6, 0.8, 1.0]))
        legend_height = 23

    width = 183
    height = legend_height + rows * (62 if cols == 3 else 81)
    # Equal-size dots let readers compare point densities between panels.
    size = max(1.5, min(14, 1500 / data.facet.value_counts().max()**0.75))
    fig, axes = plt.subplots(rows, cols, figsize=(width / 25.4, height / 25.4),
                             squeeze=False, layout="constrained", sharex=True, sharey=True)
    for i, ax in enumerate(axes.flat):
        if i >= len(facets):
            ax.set_axis_off()
            continue
        group = facets[i]
        subset = data.loc[data.facet == group]
        if context:
            rest = data.loc[data.facet != group]
            ax.scatter(rest.x, rest.y, s=min(size, 6), c=settings["grey"], linewidths=0,
                       rasterized=len(rest) > 2000)
        if marks:
            for label, (ink, marker, filled) in marks.items():
                selected = subset.loc[subset.value == label]
                if not selected.empty:
                    ax.scatter(selected.x, selected.y, s=size, marker=marker, edgecolors=ink,
                               facecolors=ink if filled else "white", linewidths=0.35,
                               rasterized=len(subset) > 2000)
        else:
            dots = ax.scatter(subset.x, subset.y, c=subset.value, s=size, cmap=cmap,
                              norm=norm, linewidths=0, rasterized=len(subset) > 2000)
        ax.set_title(textwrap.fill(group, 19 if cols == 3 else 27))
        ax.set(xticks=[], yticks=[], xlim=settings["xlim"], ylim=settings["ylim"], aspect="equal")
        if i % cols == 0:
            ax.set_ylabel("UMAP 2")
        if i + cols >= len(facets):
            ax.set_xlabel("UMAP 1")
    if marks:
        legend = fig.legend(handles=handles, title=textwrap.fill(settings["color"], 50),
                            loc="outside upper center", ncols=columns, handletextpad=0.3,
                            columnspacing=1, handlelength=1)
        legend.get_title().set_weight("bold")
    else:
        label = settings["color"] + ("   (grey = other panels)" if context else "")
        bar = fig.colorbar(dots, ax=list(axes.flat), location="bottom", shrink=0.7,
                           aspect=44, pad=0.04)
        bar.set_label(textwrap.fill(label, 54))
    return fig


@tool("bio.figure.split_umap", category="figure")
def split_umap(source: str, split_by: str, color: str, x: str = "UMAP1", y: str = "UMAP2",
               order: list[str] | None = None,
               color_mode: Literal["auto", "categorical", "continuous"] = "auto",
               group_order: list[str] | None = None, show_context: bool = True,
               project_id: str = "", dry_run: bool = False, seed: int = 0, *, ctx: Ctx) -> None:
    """Split an existing UMAP by group with shared axes and a common legend or scale.

    Args:
        source: Local CSV/TSV, table ID, H5AD with X_umap or dataset handle.
        split_by: Column or obs field for up to 12 panels.
        color: Column or obs field for categories or scores.
        x: Table column for UMAP 1.
        y: Table column for UMAP 2.
        order: Optional panel order.
        color_mode: Auto uses continuous for numbers. Set categorical for cluster IDs.
        group_order: Category color slots, up to eight.
        show_context: Show other panels' cells in grey.
        project_id: Defaults to the active project.
        dry_run: Validate and count without exporting.
        seed: Recorded for reproducibility.
    """
    if color_mode not in {"auto", "categorical", "continuous"}:
        raise BadParam("Use auto, categorical or continuous for color_mode.")
    if not all(s.strip() and s.isprintable() and len(s) <= 64 for s in (split_by, color)):
        raise BadParam("Use nonempty split_by and color fields up to 64 characters.")
    points = _points(ctx, source, split_by, color, x, y)
    ctx.inputs.update(split_by=split_by, color=color)
    points.insert(0, "row_index", points.index)
    for col in ("facet", "value"):
        blank = points[col].astype("string").str.strip() == ""
        if blank.any():
            points.loc[blank, col] = pd.NA
    if color_mode == "auto":
        categorical = (group_order is not None or isinstance(points.value.dtype, pd.CategoricalDtype)
                       or pd.api.types.is_bool_dtype(points.value)
                       or pd.to_numeric(points.value.dropna(), errors="coerce").isna().any())
        color_mode = "categorical" if categorical else "continuous"
    if color_mode == "continuous":
        if group_order is not None:
            raise BadParam("group_order is only valid for categorical colors.")
        points["value"] = numeric_columns(points, ["value"])["value"]
    if np.isinf(points[["x", "y"]].to_numpy()).any():
        raise BadParam("Infinite UMAP coordinates are invalid.")
    n = len(points)
    points = points.dropna().copy()
    if points.empty:
        raise BadParam("No complete rows with coordinates, panel and color.")
    if n > len(points):
        ctx.warn(f"Excluded {n - len(points)} rows missing coordinates, panel or color.")
    points["facet"] = points.facet.astype(str)
    order = _levels(points.facet, order, [], 12, "order")
    counts = points.facet.value_counts().reindex(order).to_dict()
    settings = {"order": order, "color": color, "show_context": show_context,
                "grey": CONTEXT_GREY, "marks": {}}
    for axis in ("x", "y"):
        low, high = float(points[axis].min()), float(points[axis].max())
        margin = (high - low) * 0.07 or 0.5
        settings[f"{axis}lim"] = [low - margin, high + margin]
    ctx.summary.update(plotted=len(points), excluded=n - len(points), counts=counts,
                       order=order, color_mode=color_mode)
    if color_mode == "categorical":
        points["value"] = points.value.astype(str)
        wide = store.get_param(ctx.project_id, f"umap_order.{color}")
        saved = wide or store.get_param(ctx.project_id, f"figure_order.{color}")
        prior = saved["value"] if saved else []
        if not isinstance(prior, list) or not all(isinstance(s, str) for s in prior):
            raise BadParam("Invalid saved group order in project memory.")
        slots = _levels(points.value, group_order, prior, 8, "group_order")
        # A second set of open symbols complements the four filled print colors.
        symbols = [(c, m, True) for c, m in PRINT_GROUPS]
        symbols.extend((c, m, False) for (c, _), m in zip(PRINT_GROUPS, "vphP", strict=True))
        observed = set(points.value)
        marks = {s: symbols[i] for i, s in enumerate(slots) if s in observed}
        settings["marks"] = marks
        ctx.summary["marks"] = marks
    else:
        limits = [float(points.value.min()), float(points.value.max())]
        settings["range"] = limits
        ctx.summary["range"] = limits
    save_panel(ctx, "split_umap", _render_umap, {"points": points}, settings,
               f"UMAP split by {split_by}, colored by {color}")
    if color_mode == "categorical" and not dry_run:
        key = "umap_order" if wide or len(slots) > 4 else "figure_order"
        store.set_param(ctx.project_id, f"{key}.{color}", slots, "global", ctx.tool,
                        "Keep UMAP symbol and color slots across related panels.")

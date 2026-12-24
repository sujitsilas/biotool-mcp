"""Typed, local table figures with editable exports and independent redraws."""

import inspect
import math
import tempfile
from pathlib import Path
from pprint import pformat
from typing import Literal

import numpy as np
import pandas as pd

from ..errors import BadParam
from ..memory import store
from ..style.palettes import PRINT_GROUPS, PRINT_SYMBOLS, natural_order
from ..style.rcparams import PUB_PRINT, font_warning, style
from ..tables import load_table, numeric_columns
from ._base import Ctx, tool


def render_table(data_csv, settings, directory=None):
    """Draw only from saved plot coordinates. Also copied to the standalone script."""
    import tempfile
    import textwrap
    from pathlib import Path

    import matplotlib.pyplot as plt
    import pandas as pd

    # Preserve numeric-looking category names such as 001.
    points = pd.read_csv(data_csv, dtype={"series": str}, keep_default_na=False,
                         float_precision="round_trip")
    kind = settings["kind"]
    marks = settings["marks"]
    width = settings["width_mm"]
    size = (width / 25.4, (85 if width == 89 else 103) / 25.4)
    wrapped = 31 if width == 89 else 58
    fig, ax = plt.subplots(figsize=size, layout="constrained")
    try:
        if settings["title"]:
            fig.suptitle(textwrap.fill(settings["title"], wrapped))
        if kind == "volcano":
            ax.axhline(-math.log10(float(settings["padj_threshold"])), color="#686868",
                       ls="--", lw=0.8, zorder=0)
            effect = float(settings["effect_threshold"])
            for limit in sorted({-effect, effect}):
                ax.axvline(limit, color="#686868", ls="--", lw=0.8, zorder=0)

        present = set(points["series"])
        groups = [key for key in marks if key in present]
        dense = len(points) > 2000
        open_groups = settings.get("open_groups", ())
        size_pt2 = (12 if dense else 36) if open_groups else (7 if dense else 23)
        for i, label in enumerate(groups):
            color, marker = marks[label]
            filled = label not in open_groups
            subset = points.loc[points["series"] == label]
            if kind == "box":
                ax.boxplot(subset["plot_y"], positions=[i], widths=0.5, showfliers=False,
                           manage_ticks=False, medianprops={"color": "black", "lw": 1.6})
            small = kind == "volcano" and label == "Other"
            ax.scatter(subset["plot_x"], subset["plot_y"], s=7 if small else size_pt2,
                       marker=marker, facecolors=color if filled else "white",
                       edgecolors="white" if filled else color,
                       linewidths=(0.0 if dense else 0.35) if filled else 0.85,
                       rasterized=dense, label=textwrap.fill(label, 18), zorder=3)

        if kind == "box":
            chars = min(14, 72 // len(groups))
            ax.set_xticks(range(len(groups)), [textwrap.fill(g, chars) for g in groups])
            ax.set_xlim(-0.5, len(groups) - 0.5)
        elif settings["legend"]:
            longest = max(map(len, groups))
            columns = 2 if longest > 15 or len(groups) == 4 else 3
            if len(groups) >= 7 and longest <= 10:
                columns = 4
            ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), borderaxespad=0,
                      handlelength=1, handletextpad=0.35, columnspacing=1,
                      ncols=min(len(groups), columns))
        if kind == "volcano":
            bound = max(abs(v) for v in ax.get_xlim())
            ax.set_xlim(-bound, bound)
        ax.set_xlabel(textwrap.fill(settings["x_label"], wrapped))
        ax.set_ylabel(textwrap.fill(settings["y_label"], 32))
        fig.canvas.draw()
        bbox = fig.get_tightbbox(fig.canvas.get_renderer())
        if bbox.x0 < 0 or bbox.y0 < 0 or bbox.x1 > size[0] or bbox.y1 > size[1]:
            raise ValueError("Figure labels exceed the page. Shorten titles or group labels.")
        fig.set_layout_engine("none")  # identical placement across vector and raster exports
        if directory is None:
            directory = tempfile.mkdtemp(prefix="redraw_", dir=Path(data_csv).parent)
        paths = {}
        for fmt in ("pdf", "png", "svg"):
            target = Path(directory) / f"{kind}.{fmt}"
            fig.savefig(target, dpi=600, facecolor="white")
            paths[fmt] = str(target)
        return paths
    finally:
        plt.close(fig)


def _redraw_script(settings: dict) -> str:
    """Save the same renderer, independent of the server and the original analysis."""
    preset = {**PUB_PRINT, "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"]}
    return (
        '"""Run with Python, pandas and matplotlib to write a new redraw directory."""\n'
        "import math\nfrom pathlib import Path\n\n"
        'import matplotlib\nmatplotlib.use("Agg")\n\n'
        f"SETTINGS = {pformat(settings, sort_dicts=False)}\n"
        f"PRINT = {pformat(preset)}\n\n\n"
        f"{inspect.getsource(render_table)}\n\n"
        'if __name__ == "__main__":\n'
        '    with matplotlib.rc_context(PRINT):\n'
        '        render_table(Path(__file__).with_name("points.csv"), SETTINGS)\n'
    )


def _order(project: str, column: str, present: set[str],
           requested: list[str] | None) -> tuple[str, list[str]]:
    """Keep group slots even when a subsequent panel omits one of the groups."""
    # Existing split UMAP panels store wide palettes under a separate key.
    wide = store.get_param(project, f"umap_order.{column}")
    key = f"umap_order.{column}" if wide else f"figure_order.{column}"
    param = wide or store.get_param(project, key)
    saved = param["value"] if param else []
    if not isinstance(saved, list) or not all(isinstance(v, str) for v in saved):
        raise BadParam("Invalid saved group order in project memory.")
    order = requested if requested is not None else saved + natural_order(sorted(present - set(saved)))
    if len(set(order)) != len(order) or not present.issubset(order):
        raise BadParam("group_order must contain each observed group exactly once.")
    if len(order) > len(PRINT_SYMBOLS):
        raise BadParam("Up to eight group slots are available.",
                       remedy="Split the panel across smaller tables." if len(present) > 8 else
                       "Pass an explicit group_order with all observed groups and up to eight slots.")
    for label in order:
        if not label.strip() or not label.isprintable() or len(label) > 32:
            raise BadParam("Use short printable group labels of up to 32 characters.")
    return key, order


def _volcano(points: pd.DataFrame, padj: float, effect: float, ctx: Ctx) -> None:
    if not 0 < padj < 1 or not math.isfinite(effect) or effect < 0:
        raise BadParam("Use 0 < padj_threshold < 1 and a finite, nonnegative effect_threshold.")
    if not points.y.between(0, 1).all():
        raise BadParam("Volcano y must contain adjusted P values from 0 to 1.")
    points["series"] = np.select(
        [(points.y < padj) & (points.x < -effect), (points.y < padj) & (points.x > effect)],
        ["Negative", "Positive"], default="Other",
    )
    points["plot_y"] = -np.log10(points.y.where(points.y > 0))
    zeros = int((points.y == 0).sum())
    if zeros:
        # A reported zero usually reflects underflow. Plot it above every finite
        # point, preserving the original input and documenting the display cap.
        cap = 1 + max(-math.log10(padj), points.plot_y.max())
        points.loc[points.y == 0, "plot_y"] = cap
        ctx.warn(f"{zeros} adjusted P values were zero. Displayed at {cap:.3g} on the −log10 axis.")
        ctx.summary["zero_padj"] = {"count": zeros, "display_height": cap}


@tool("bio.figure.plot", category="figure",
      summary="Draw scatter, box or volcano figures from a local table or project artifact.")
def plot(source: str, x: str, y: str, kind: Literal["scatter", "box", "volcano"] = "scatter",
         group: str = "", group_order: list[str] | None = None, id_column: str = "",
         x_label: str = "", y_label: str = "", title: str = "", padj_threshold: float = 0.05,
         effect_threshold: float = 0.0, project_id: str = "", dry_run: bool = False,
         seed: int = 0, *, ctx: Ctx) -> None:
    """Plot a local table and save PDF, SVG, 600 dpi PNG, point data and a redraw script.

    Args:
        source: Local CSV/TSV path (gzip supported) or a project table artifact ID.
        x: Numeric column (e.g. PC1), box category or signed volcano effect.
        y: Numeric column (e.g. PC2) or adjusted P values for a volcano.
        kind: Scatter, box with individual points, or volcano.
        group: Optional scatter group column. For box plots use x instead.
        group_order: Up to eight levels. Stored per column for consistent colors and shapes.
        id_column: Optional sample or feature identifier to keep in the saved point data.
        x_label: Horizontal axis title including units or contrast.
        y_label: Vertical axis title including units, after any transformation.
        title: Optional brief panel title.
        padj_threshold: Volcano adjusted P cutoff (strictly below).
        effect_threshold: Volcano absolute effect cutoff (strictly above, in x units).
        project_id: Defaults to the active project.
        dry_run: Validate data and report counts without drawing.
        seed: Seed for horizontal box jitter.
    """
    if kind not in {"scatter", "volcano", "box"}:
        raise BadParam("kind must be scatter, box or volcano.")
    if group and kind != "scatter":
        raise BadParam("group is only for scatter plots. A box plot uses x for grouping.")
    category = x if kind == "box" else group
    if group_order is not None and not category:
        raise BadParam("group_order needs a categorical x or a scatter group column.")
    frame = load_table(ctx.project_id, source)
    ctx.inputs.update(source=frame.attrs["path"], sha256=frame.attrs["sha256"])
    if id_column and id_column not in frame:
        raise BadParam(f"Unknown identifier column {id_column!r}.")
    numeric = numeric_columns(frame, [y] if kind == "box" else [x, y], category)
    keep = numeric.notna().all(axis=1)
    if not keep.any():
        raise BadParam("No complete observations for the selected axes.")
    omitted = int((~keep).sum())
    if omitted:
        ctx.warn(f"Excluded {omitted} rows with missing axis values.")
    points = pd.DataFrame({"source_row": frame.index[keep] + 1,
                           "x": frame.loc[keep, x] if kind == "box" else numeric.loc[keep, x],
                           "y": numeric.loc[keep, y]})
    if id_column:
        points["identifier"] = frame.loc[keep, id_column]
    points["plot_x"], points["plot_y"] = points.x, points.y
    points["series"] = frame.loc[keep, category] if category else "All"
    ctx.summary = {"kind": kind, "plotted": len(points), "excluded": omitted}
    settings = {"kind": kind, "x_label": x_label or x, "title": title,
                "y_label": y_label or ("−log10(adjusted P)" if kind == "volcano" else y),
                "legend": bool(group) or kind == "volcano"}
    for key in ("title", "x_label", "y_label"):
        if len(settings[key]) > 95 or not settings[key].isprintable():
            raise BadParam("Use printable titles and axis labels up to 95 characters.")
    caption = f"{settings['y_label']} by {settings['x_label']}. {len(points)} rows plotted."
    if kind == "volcano":
        _volcano(points, padj_threshold, effect_threshold, ctx)
        # Keep tiny thresholds exact even when the summary rounds ordinary floats.
        settings.update(padj_threshold=str(padj_threshold), effect_threshold=str(effect_threshold))
        caption += f" Adjusted P < {padj_threshold:g}, absolute effect > {effect_threshold:g}."
    if kind == "box":
        caption += " Median, quartiles and whiskers to the last value within 1.5 IQR. Each row shown."

    # The shared style lock also serializes read/update of the project palette.
    with style("publication"):
        if kind == "volcano":
            marks = {"Other": ("#919191", "o"), "Negative": (PRINT_GROUPS[0][0], "v"),
                     "Positive": (PRINT_GROUPS[1][0], "^")}
        elif category:
            present = set(points.series)
            order_key, order = _order(ctx.project_id, category, present, group_order)
            # Preserve the two-element marks used by existing clients and redraws.
            marks = {label: PRINT_SYMBOLS[i][:2] for i, label in enumerate(order)}
            open_groups = [label for i, label in enumerate(order) if not PRINT_SYMBOLS[i][2]]
            if open_groups:
                settings["open_groups"] = ctx.summary["open_groups"] = open_groups
            ctx.summary["group_order"] = order
            if kind == "box":
                positions = {k: i for i, k in enumerate(k for k in order if k in present)}
                jitter = np.random.default_rng(seed).uniform(-0.15, 0.15, len(points))
                points["plot_x"] = points.series.map(positions) + jitter
        else:
            marks = {"All": PRINT_GROUPS[0]}
        wide = len(marks) > 3 or max(map(len, marks)) > 10
        settings.update(marks=marks, width_mm=183 if wide else 89)
        ctx.summary.update(counts=points.series.value_counts().to_dict(),
                           marks=marks, width_mm=settings["width_mm"], caption=caption)
        if dry_run:
            return
        if warning := font_warning():
            ctx.warn(warning)
        try:
            directory = Path(tempfile.mkdtemp(prefix=f"{kind}_", dir=ctx.figdir("table")))
            csv = directory / "points.csv"
            script = directory / "redraw.py"
            points.to_csv(csv, index=False)
            paths = render_table(csv, settings, directory)
            script.write_text(_redraw_script(settings), encoding="utf-8")
        except (ValueError, OSError) as exc:
            raise BadParam(f"Could not render figure: {exc}") from exc
        if category:
            store.set_param(ctx.project_id, order_key, order, "global",
                            ctx.tool, "Keep category colors and markers across related panels.")

    metadata = {**ctx.inputs, **settings, "x": x, "y": y, "id_column": id_column,
                "group": group, "seed": seed, "excluded": omitted, "warnings": ctx.warnings}
    aid = ctx.add_artifact("figure", paths["pdf"], caption, metadata)
    ctx.add_artifact("table", csv, "Plotted rows and exact display coordinates", metadata)
    ctx.add_artifact("text", script, "Run with pandas and matplotlib to redraw")
    ctx.summary.update(artifact_id=aid, paths={**paths, "data": str(csv), "script": str(script)})
    ctx.suggest("cell.memory.timeline")
    ctx.code = (
        "from cellmcp.tools.figure_tools import render_table\n"
        "from cellmcp.style.rcparams import style\n"
        "with style('publication'):\n"
        f"    render_table({str(csv)!r}, {settings!r})\n"
    )

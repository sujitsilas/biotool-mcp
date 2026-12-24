"""Directional gene set over-representation alongside a volcano plot."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from .. import pathways
from ..errors import BadParam
from ..style.palettes import BURN, NS_GREY, PRINT_GROUPS, SHAM
from ..tables import load_table, numeric_columns
from ._base import Ctx, tool
from ._panel import save_panel

_GENERIC = {
    "cellular process", "metabolic process", "gene expression", "signal transduction",
    "cellular component organization", "cell differentiation",
}


def _shown(results, n_terms, threshold):
    """Filter the display only. Redundancy uses hit sets within each direction."""
    keep, previous = [], []
    for row in results.itertuples():
        if row.padj >= threshold or len(keep) == n_terms:
            break
        name = re.sub(r"\s*\(GO:\d+\)$", "", row.term)
        hits = set(row.genes.split(";"))
        if name.lower() in _GENERIC or any(
            len(hits & other) / len(hits | other) > 0.5 for other in previous
        ):
            continue
        keep.append(row.Index)
        previous.append(hits)
    return results.loc[keep]


def _scores(values):
    # Preserve the supplied probabilities, including zeros, in saved tables.
    return -np.log10(values.astype(float).clip(lower=1e-300))


def _render(tables, settings):
    """Draw in points at 183 mm width, with one shared scale for both sets of terms."""
    import textwrap

    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.font_manager import FontProperties
    from matplotlib.textpath import TextToPath

    groups = settings["groups"]
    genes, labels, shown = (tables[k].copy() for k in ("genes", "labels", "shown"))
    genes = genes[genes.direction != "excluded"]
    for frame in (genes, labels):
        for key in ("lfc", "score"):
            frame[key] = frame[key].astype(float)

    fonts = TextToPath()

    def measure(s, **style):
        font = FontProperties(size=9, **style)
        return fonts.get_text_width_height_descent(s, font, ismath=False)[0]

    def wrap(s, width, **style):
        for count in range(min(len(s), 60), 0, -1):
            lines = textwrap.wrap(s, count)
            if all(measure(line, **style) < width for line in lines):
                return "\n".join(lines)
        return s

    width, left, vw, start = 183 * 72 / 25.4, 45, 215, 293
    bw = width - start - 10
    # Each term has a label above its bar. Retain the complete GMT names in CSV.
    titles, rows, y = {}, [], 0
    for side in ("test", "reference"):
        title = wrap("Higher in " + groups[side]["name"], bw - 10, weight="bold")
        titles[side] = (y + 5, title)
        y += 14 + 12 * title.count("\n")
        terms = shown[shown.direction == side]
        if terms.empty:
            rows.append((y + 5, None, "No terms to display"))
            y += 22
        for term in terms.itertuples():
            name = wrap(term.label, bw)
            y += 11 * (1 + name.count("\n"))
            rows.append((y + 4, term, name))
            y += 13
        y += 6

    # Stagger labels vertically in y order, then position each beyond the local
    # envelope of the points. This works offline without a force solver or RNG.
    ann = []
    max_score = max(genes.score.max(), -np.log10(settings["padj_threshold"])) * 1.08
    sides = []
    for part in (labels[labels.lfc < 0], labels[labels.lfc >= 0]):
        side = []
        # Fan coincident P values toward the middle of the plot.
        order = np.where(part.score >= max_score / 2, part.lfc.abs(), -part.lfc.abs())
        for row in part.assign(order=order).sort_values(["score", "order"]).itertuples():
            label = wrap(row.gene, 64, style="italic")
            side.append((row, label, 13 + 11 * label.count("\n")))
        sides.append(side)
    plot_h = max(158, y - 6, *(sum(h for _, _, h in side) + 6 for side in sides))
    lim = max(float(genes.lfc.abs().max()), settings["effect_threshold"], 0.1) * 1.12
    point_y = (genes.score / max_score + 0.03) * plot_h / 1.03
    for sign, side in zip((-1, 1), sides):
        lower, remaining = 2, sum(h for _, _, h in side)
        for row, label, h in side:
            target = (row.score / max_score + 0.03) * plot_h / 1.03
            pos = np.clip(target, lower + h / 2, plot_h - 2 - remaining + h / 2)
            lower, remaining = pos + h / 2, remaining - h
            nearby = point_y.between(min(target, pos) - h / 2 - 2, max(target, pos) + h / 2 + 2)
            edge = max(sign * row.lfc, (sign * genes.lfc[nearby]).max())
            space = max(measure(line, style="italic") for line in label.splitlines()) + 12
            lim = max(lim, edge / (1 - 2 * space / vw))
            ann.append((row, label, sign, edge, pos))

    legends = {}
    for side, group in groups.items():
        legends[side] = wrap(f"↑ {group['name']} ({group['count']:,})", vw / 2 - 6, weight="bold")
    top = 42 + max(s.count("\n") for s in legends.values()) * 12
    height = plot_h + top + 39
    fig = plt.figure(figsize=(width / 72, height / 72))
    ax = fig.add_axes([left / width, 39 / height, vw / width, plot_h / height])
    bars = fig.add_axes([start / width, 39 / height, bw / width, plot_h / height])
    for letter, x, title in (("a", 5, "Differential expression"), ("b", start - 19, "Gene set enrichment")):
        fig.text(x / width, 1 - 17 / height, letter, size=16, weight="bold")
        fig.text((x + 20) / width, 1 - 17 / height, title, size=12, weight="bold")

    threshold = settings["effect_threshold"]
    for value in sorted({-threshold, threshold}):
        ax.axvline(value, color="#666666", lw=0.65, ls="--", zorder=0)
    ax.axhline(-np.log10(settings["padj_threshold"]), color="#666666", lw=0.65, ls="--", zorder=0)
    for side in ("other", "reference", "test"):
        part = genes[genes.direction == side]
        group = groups.get(side)
        ax.scatter(part.lfc, part.score, s=7 if group else 3,
                   marker=group["marker"] if group else "o",
                   color=group["color"] if group else settings["neutral"],
                   edgecolor="black", lw=0.2 if group else 0, rasterized=True)
        if group:
            right = side == "test"
            ax.text(int(right), 1 + 6 / plot_h, legends[side], transform=ax.transAxes,
                    ha="right" if right else "left", va="bottom", weight="bold")
    ax.set(xlim=(-lim, lim), ylim=(-0.03 * max_score, max_score),
           xlabel="log₂ fold change", ylabel="−log₁₀ adjusted P")
    ax.xaxis.set_major_locator(plt.MaxNLocator(nbins=5))
    ax.yaxis.set_major_locator(plt.MaxNLocator(nbins=5))
    for row, label, sign, edge, pos in ann:
        ax.annotate(label, (row.lfc, row.score),
                    xytext=(0.5 + sign * (edge / (2 * lim) + 7 / vw), pos / plot_h),
                    textcoords="axes fraction", ha="left" if sign > 0 else "right",
                    va="center", style="italic",
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.5},
                    arrowprops={"arrowstyle": "-", "lw": 0.5, "color": "#343434",
                                "relpos": (int(sign < 0), 0.5), "shrinkA": 0, "shrinkB": 1.5})

    bars.set_yticks([])
    bars.spines["left"].set_visible(False)
    bars.set_ylim(y - 6, 0)
    for side, (pos, title) in titles.items():
        group = groups[side]
        bars.plot(0, pos, marker=group["marker"], color=group["color"], ms=6, clip_on=False)
        bars.annotate(title, (0, pos), xytext=(8, 0), textcoords="offset points",
                      va="center_baseline", weight="bold")
    for pos, term, name in rows:
        if term is None:
            bars.text(0, pos, name, va="center", style="italic", color="#505050")
            continue
        value = float(term.score)
        bars.barh(pos, value, height=6, color=groups[term.direction]["color"])
        bars.vlines(-np.log10(settings["padj_threshold"]), pos - 3, pos + 3,
                    lw=0.75, linestyles="--", color="black")
        bars.text(0, pos - 4, name, va="bottom")
        bars.annotate(f"{term.hits}/{term.term_size}", (value, pos), xytext=(4, 0),
                      textcoords="offset points", va="center")
    if shown.empty:
        bars.set_xlim(0, 1)
        bars.set_axis_off()
    else:
        bars.set_xlim(0, shown.score.astype(float).max() * 1.25)
        bars.xaxis.set_major_locator(plt.MaxNLocator(nbins=5))
        bars.set_xlabel("−log₁₀ adjusted P")
    # Some Arial versions omit subscript numerals. Use font fallback per glyph.
    for axis in (ax.xaxis, ax.yaxis, bars.xaxis):
        axis.label.set_fontfamily(["Arial", "DejaVu Sans"])
    return fig


@tool("bio.figure.volcano_enrichment", category="figure")
def volcano_enrichment(
    source: str, test: str, reference: str, library: str = "GO_Biological_Process_2023",
    effect_threshold: float = 0.5, padj_threshold: float = 0.05,
    must_label: list[str] | None = None, n_label: int = 4, n_terms: int = 5,
    gene: str = "gene", effect: str = "lfc", padj: str = "padj", drop_predicted: bool = True,
    project_id: str = "", dry_run: bool = False, seed: int = 0, *, ctx: Ctx,
) -> None:
    """Plot a volcano and directional enrichment from all tested genes and a local GMT.

    Args:
        source: Full DE table path or table artifact ID. One row per gene.
        test: Group higher for positive log2 fold changes.
        reference: Group higher for negative changes.
        library: GMT path or name in BIOTOOL_GMT_DIR. Match species and IDs.
        effect_threshold: Require absolute log2 change above this. Try 1 for pseudobulk.
        padj_threshold: Require gene and term adjusted P below this.
        must_label: Extra gene symbols to label.
        n_label: Automatic labels per side, 0–10.
        n_terms: Top nonredundant terms per side, 1–8.
        gene: Gene column.
        effect: Log2 fold change column.
        padj: Adjusted P column.
        drop_predicted: Keep Gm-number and Rik genes only in the background.
        project_id: Active by default.
        dry_run: Check inputs and count hits without plotting or testing.
        seed: Unused.
    """
    test, reference = test.strip(), reference.strip()
    if test.casefold() == reference.casefold() or not all(
        0 < len(s) <= 28 and s.isprintable() for s in (test, reference)
    ):
        raise BadParam("Use two distinct, printable group names up to 28 characters.")
    if not np.isfinite(effect_threshold) or effect_threshold < 0 or not 0 < padj_threshold < 1:
        raise BadParam("Use a finite nonnegative effect_threshold and 0 < padj_threshold < 1.")
    if not (0 <= n_label <= 10 and 1 <= n_terms <= 8) or len(must_label or []) > 16:
        raise BadParam("Set n_label to 0–10, n_terms to 1–8 and supply up to 16 extra labels.")
    if gene in (effect, padj):
        raise BadParam("Supply distinct gene, effect and adjusted P columns.")

    frame = load_table(ctx.project_id, source)
    if gene not in frame:
        raise BadParam(f"Missing gene column {gene!r}.", suggested_tool="bio.table.inspect")
    for field, column, default in (("effect", effect, "lfc"), ("padj", padj, "padj")):
        if column not in frame:
            hint = (f"Omit {field} to use the existing {default!r} column." if default in frame
                    else "Inspect the table and use its exact column name.")
            raise BadParam(
                f"Unknown {field} column {column!r}.",
                remedy=(f"{field} is a column name. {hint} "
                        f"Set a numeric cutoff with {field}_threshold or omit it for the default."),
                suggested_tool="bio.table.inspect",
            )
    data = numeric_columns(frame, [effect, padj])
    data.columns = ["lfc", "padj"]
    data.insert(0, "gene", frame[gene].str.strip())
    if not data.padj.dropna().between(0, 1).all():
        raise BadParam("Adjusted P values must lie between 0 and 1.")
    if (data.gene.isna().any() or data.gene.str.upper().duplicated().any()
            or not data.gene.str.fullmatch(r"[^;\s]{1,100}").all()):
        raise BadParam("Use a unique gene per row ignoring case, up to 100 characters without spaces or semicolons.")
    data = data.dropna()
    if len(data) < 2:
        raise BadParam("Supply at least two genes with valid effects and adjusted P values.")
    if len(data) != len(frame):
        ctx.warn(f"Excluded {len(frame) - len(data)} rows with missing effects or adjusted P.")
    if (data.padj < 1e-300).any():
        ctx.warn("Plotted adjusted P values below 1e-300 at 1e-300.")
    data["score"] = _scores(data.padj)
    ids = data.gene.str.upper()
    background = set(ids)
    excluded = ids.str.fullmatch(r"GM\d+|.*RIK\d*") & drop_predicted
    selected = (data.padj < padj_threshold) & (data.lfc.abs() > effect_threshold)
    data["direction"] = np.select(
        [excluded.to_numpy(dtype=bool), selected & (data.lfc > 0), selected & (data.lfc < 0)],
        ["excluded", "test", "reference"], default="other",
    )
    if excluded.all():
        raise BadParam("All genes are excluded. Set drop_predicted=False.")
    terms, gmt = pathways.read_gmt(library)
    ctx.inputs = {"source": frame.attrs, "library": gmt}
    groups = {}
    colors = {"burn": BURN, "sham": SHAM}
    reverse = int(test.lower() == "sham" or reference.lower() == "burn")
    for side, name, (color, marker) in (
        ("test", test, PRINT_GROUPS[1 - reverse]), ("reference", reference, PRINT_GROUPS[reverse])
    ):
        count = int((data.direction == side).sum())
        if count == len(data):
            raise BadParam("Every gene passed in one direction. Supply the full tested universe.")
        groups[side] = {"name": name, "color": colors.get(name.lower(), color),
                        "marker": marker, "count": count}
    ctx.summary = {"n_background": len(data), "n_excluded": int(excluded.sum()),
                   "n_test": groups["test"]["count"], "n_reference": groups["reference"]["count"]}
    requested = {name.strip().upper() for name in must_label or []}
    forced = ids.isin(requested) & ~excluded
    if missing := requested - set(ids[forced]):
        ctx.warn(f"{len(missing)} requested labels were missing or excluded.")
    if dry_run:
        return

    rank = data.score * data.lfc.abs()
    auto = []
    results = []
    display = []
    for side, group in groups.items():
        mask = data.direction == side
        auto.extend(rank[mask].nlargest(n_label).index)
        if group["count"] < 3:
            ctx.warn(f"Fewer than three genes higher in {group['name']}. Skipped enrichment.")
            continue
        full = pathways.overrepresentation(set(ids[mask]), background, terms)
        full.insert(0, "direction", side)
        full["score"] = _scores(full.padj)
        results.append(full)
        display.append(_shown(full, n_terms, padj_threshold))
    labels = data[forced | data.index.isin(auto)]
    empty = pd.DataFrame(columns=[
        "direction", "term", "hits", "term_size", "genes", "n_query", "n_background",
        "fold_enrichment", "pvalue", "padj", "score",
    ])
    enrichment = pd.concat(results, ignore_index=True) if results else empty
    shown = pd.concat(display, ignore_index=True) if display else empty
    shown = shown.copy()
    names = shown.term.astype("string").str.replace(r"\s*\(GO:\d+\)$", "", regex=True)
    names = names.mask(names == "", shown.term)
    if (names.str.len() > 120).any():
        ctx.warn("Abbreviated long term labels. The shown table retains complete names.")
    shown["label"] = names.where(names.str.len() <= 120, names.str[:119] + "…")
    ctx.summary.update(terms_tested=len(enrichment), terms_shown=len(shown), labels=len(labels))
    if results and enrichment.empty:
        ctx.warn("No terms passed the size and overlap filters. Check species and gene identifiers.")
    settings = {"groups": groups, "neutral": NS_GREY, "effect_threshold": effect_threshold,
                "padj_threshold": padj_threshold}
    caption = (
        f"{test} relative to {reference}. Adjusted P < {padj_threshold:g} and absolute log2 "
        f"fold change > {effect_threshold:g}. {int(excluded.sum())} predicted genes retained "
        f"only in the background of {len(data)} tested genes. {Path(gmt['path']).stem} "
        "over-representation by one-sided hypergeometric test with BH correction per direction "
        "across terms with 10–500 background genes and at least three hits. "
        f"Up to {n_terms} terms per direction with adjusted P < {padj_threshold:g}, excluding "
        "generic terms and hit sets with Jaccard similarity > 0.5 to a higher-ranked displayed "
        "term. Bar labels give hits / term size within the background."
    )
    tables = {"genes": data, "labels": labels, "enrichment": enrichment, "shown": shown}
    save_panel(ctx, "volcano_enrichment", _render, tables, settings, caption)

"""Seeded gene modules and an optional local enrichment panel from group means."""

from __future__ import annotations

import re

import numpy as np
import pandas as pd

from ..errors import BadParam
from ..pathways import overrepresentation, read_gmt, read_symbols
from ..tables import load_table, numeric_columns
from ._base import Ctx, tool
from ._panel import save_panel

_PREDICTED = re.compile(
    r"^(Gm\d+|.*Rik\d*|[A-Z]{2}\d{6}|Olfr\d+|Vmn\d.*|Speer.*|Mir\d.*|Snor.*|LINC\d+|LOC\d+)$",
    re.IGNORECASE,
)


def _cluster(z: pd.DataFrame, k: int, distinct: int, seed: int):
    """Use a bounded sample for k selection, then refit on all variable genes."""
    from sklearn.cluster import KMeans
    from sklearn.metrics import silhouette_score
    from threadpoolctl import threadpool_limits

    x = z.to_numpy()
    sample = x
    if len(x) > 4000:
        sample = x[np.random.default_rng(seed).choice(len(x), 4000, replace=False)]
    scores = []
    with threadpool_limits(limits=1):
        if not k:
            high = min(10, distinct, len(sample) - 1, len(np.unique(sample.round(10), axis=0)))
            if high < 2:
                raise BadParam("Silhouette scoring needs three genes and two distinct profiles.",
                               remedy="Choose k=2 for two distinct genes.")
            for candidate in range(min(3, high), high + 1):
                labels = KMeans(n_clusters=candidate, n_init=20, random_state=seed).fit_predict(sample)
                scores.append((candidate, len(sample), silhouette_score(sample, labels)))
            k = max(scores, key=lambda item: item[2])[0]
        fit = KMeans(n_clusters=k, n_init=50, random_state=seed).fit(x)
    if len(np.unique(fit.labels_)) != k:
        raise BadParam("Fewer distinct clusters than requested. Reduce k.")
    centers = fit.cluster_centers_
    peaks = np.argmax(abs(centers), axis=1)
    # Break tied peaks by the centroid profile, independent of sklearn's label IDs.
    order = sorted(range(k), key=lambda i: (peaks[i], tuple(-centers[i])))
    module = np.argsort(order)[fit.labels_] + 1
    unit = centers / (np.linalg.norm(centers, axis=1, keepdims=True) + 1e-9)
    score = np.einsum("ij,ij->i", x, unit[fit.labels_])
    members = pd.DataFrame({"gene": z.index, "module": module, "score": score})
    members = members.sort_values(["module", "score", "gene"], ascending=[True, False, True])
    sweep = pd.DataFrame(scores or [(k, 0, None)], columns=["k", "sample_size", "silhouette"])
    sweep["selected"] = sweep.k == k
    return members.reset_index(drop=True), sweep


def _label_genes(members, requested):
    """Respect explicit labels, then take representative genes in centroid order."""
    chosen = set(requested)
    for _, block in members.groupby("module"):
        budget = max(1, int(24 * len(block) / len(members)))
        budget -= block.gene.isin(chosen).sum()
        for name in block.gene:
            if budget <= 0 or len(chosen) >= 24:
                break
            if (name not in chosen and name.isprintable() and len(name) <= 24
                    and not _PREDICTED.match(name)):
                chosen.add(name)
                budget -= 1
    return members.gene.isin(chosen)


def _enrichment(members, universe, terms):
    results = []
    for module, block in members.groupby("module"):
        table = overrepresentation(set(block.gene.str.upper()), universe, terms)
        table["module"] = module
        table["shown"] = False
        chosen = []
        for row in table.itertuples():
            if row.padj >= 0.05 or len(chosen) == 3:
                break
            shared = set(row.genes.split(";"))
            if any(len(shared & other) > 0.5 * len(shared | other) for other in chosen):
                continue
            table.at[row.Index, "shown"] = True
            chosen.append(shared)
        results.append(table)
    return pd.concat(results, ignore_index=True)


def _render_heatmap(tables, settings):
    """Lay out a two-column figure in points. Also runs in the standalone redraw."""
    import textwrap

    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.font_manager import FontProperties
    from matplotlib.patches import Rectangle
    from matplotlib.textpath import TextToPath

    members = tables["membership"]
    z = tables["z_scores"][settings["columns"]].to_numpy(dtype=float)
    labels = members.shown.astype(str).eq("True")
    modules = members.module.astype(int)
    colors = LinearSegmentedColormap.from_list("purple_orange", settings["palette"])
    width = 183 / 25.4 * 72
    metrics = TextToPath()

    def measure(text, **style):
        font = FontProperties(size=9, **style)
        return metrics.get_text_width_height_descent(text, font, ismath=False)[0]

    def wrap(text, limit, lines):
        # Keep long, unbroken identifiers inside the page as well as ordinary prose.
        n = max(1, int(limit / 4.5))
        while True:
            parts = textwrap.wrap(text, n, max_lines=lines, placeholder="…")
            if all(measure(part) <= limit for part in parts):
                return "\n".join(parts)
            n -= 1

    rows = [wrap(c, 105, 3) for c in settings["columns"]]
    if len(set(rows)) < len(rows):
        raise ValueError("Shorten similar condition labels to keep them distinct on the panel.")
    title = wrap(settings["title"], 310, 2)
    left = max(measure(s) for row in rows for s in row.split("\n")) + 17
    row_height = max(18, 11 * max(row.count("\n") + 1 for row in rows) + 5)
    gene_height = max((measure(g, style="italic") for g in members.gene[labels]), default=0)
    top = 10 + (23 + 16 * title.count("\n") if title else 0)
    top += gene_height + 19 if gene_height else 0
    bottom = top + len(rows) * row_height
    height = bottom + 63
    # Equal-width term columns keep text readable even for very small modules.
    annotations = []
    if "enrichment" in tables:
        terms = tables["enrichment"]
        terms = terms[terms.shown.astype(str).eq("True")]
        for module, group in terms.groupby(terms.module.astype(int)):
            text = "\n".join("• " + wrap(term, 199, 2) for term in group.term)
            annotations.append((module, text))
        for i in range(0, len(annotations), 2):
            height += max(11 * (t.count("\n") + 1) + 11 for _, t in annotations[i:i + 2])
        height += 24

    fig = plt.figure(figsize=(width / 72, height / 72))
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()
    if title:
        ax.text(10, 8, title, fontsize=12, weight="bold", va="top")
    for i, row in enumerate(rows):
        ax.text(left - 7, top + (i + 0.5) * row_height, row, va="center", ha="right")

    sizes = modules.value_counts().sort_index().to_numpy()
    available = width - left - 10 - 3 * (len(sizes) - 1) - 11 * len(sizes)
    # Keep widths proportional except where a module ID would no longer fit.
    widths = available * sizes / sizes.sum()
    while (widths < 16).any():
        fixed = widths <= 16
        widths[fixed] = 16
        widths[~fixed] = (available - 16 * fixed.sum()) * sizes[~fixed] / sizes[~fixed].sum()
    start = left
    centers = []
    for m, span in enumerate(widths, 1):
        block = z[modules == m]
        ax.imshow(block.T, aspect="auto", origin="upper", interpolation="nearest", cmap=colors,
                  vmin=-2, vmax=2, extent=(start + 11, start + 11 + span, bottom, top))
        # A signed module mean remains legible when the diverging colors print in gray.
        ax.add_patch(Rectangle((start, top), 11, bottom - top, color="#F0F0F0", lw=0))
        for i, mean in enumerate(block.mean(axis=0)):
            sign = "0" if abs(mean) < 1e-10 else "+" if mean > 0 else "−"
            ax.text(start + 5.5, top + (i + 0.5) * row_height, sign, weight="bold",
                    ha="center", va="center")
        ax.add_patch(Rectangle((start, bottom + 3), span + 11, 15, color="#333333", lw=0))
        ax.text(start + (span + 11) / 2, bottom + 10, f"M{m}", va="center", ha="center",
                weight="bold", color="white")
        centers.extend(start + 11 + span * (np.arange(len(block)) + 0.5) / len(block))
        start += span + 14

    targets = np.array(centers)[labels]
    x = targets.copy()
    for i in range(1, len(x)):
        x[i] = max(x[i], x[i - 1] + 13)
    if len(x) and x[-1] > width - 12:
        x[-1] = width - 12
        for i in range(len(x) - 2, -1, -1):
            x[i] = min(x[i], x[i + 1] - 13)
    for name, anchor, pos in zip(members.gene[labels], targets, x):
        ax.plot([anchor, anchor, pos], [top - 1, top - 4, top - 14], color="#555555", lw=0.6)
        ax.text(pos, top - 17, name, ha="center", va="bottom", rotation=90, style="italic")

    mid = width / 2 - 67
    ax.text(mid - 12, bottom + 36, "Gene z-score", weight="bold", fontsize=11,
            ha="right", va="center")
    ax.text(mid + 124, bottom + 36, "+ / −  Sign of module mean", va="center")
    ax.imshow(np.linspace(-2, 2, 256)[None, :], cmap=colors, aspect="auto",
              extent=(mid, mid + 96, bottom + 41, bottom + 31))
    for i, label in enumerate(["−2", "0", "2"]):
        ax.text(mid + i * 48, bottom + 44, label, ha="center", va="top")
    if "enrichment" in tables:
        heading = "Enriched terms" if annotations else "No enriched terms"
        heading += " (adjusted P < 0.05)"
        if tables["enrichment"].empty:
            heading = "No terms passed the size and overlap filters"
        ax.text(10, bottom + 65, heading, fontsize=11,
                weight="bold", va="top")
        y = bottom + 84
        for i in range(0, len(annotations), 2):
            pair = annotations[i:i + 2]
            for j, (module, terms) in enumerate(pair):
                x0 = 10 + j * width / 2
                ax.text(x0, y, f"M{module}", weight="bold", va="top")
                ax.text(x0 + 26, y, terms, linespacing=1.1, va="top")
            y += max(11 * (t.count("\n") + 1) + 11 for _, t in pair)
    return fig


@tool("bio.figure.kmeans_heatmap", category="figure")
def kmeans_heatmap(
    source: str,
    columns: list[str] | None = None,
    gene: str = "gene",
    k: int = 0,
    must_label: list[str] | None = None,
    library: str = "",
    background: str = "",
    background_column: str = "gene",
    title: str = "",
    project_id: str = "",
    dry_run: bool = False,
    seed: int = 0,
    *,
    ctx: Ctx,
) -> None:
    """Cluster genes by expression profile and plot a heatmap with optional enrichment.

    Args:
        source: Local CSV/TSV or table ID of normalized means, one row per gene.
        columns: Ordered conditions. Defaults to all columns except gene.
        gene: Unique identifier column.
        k: Number of modules (2–10), or 0 for peak silhouette.
        must_label: Up to 24 gene IDs to label.
        library: Optional local GMT file for per-module enrichment.
        background: All tested genes as TXT, CSV/TSV or table ID. Required with library.
        background_column: Gene column for a tabular background.
        title: Short optional panel title.
        project_id: Defaults to active project.
        dry_run: Validate without fitting or saving.
        seed: Sampling and k-means seed.
    """
    frame = load_table(ctx.project_id, source)
    ctx.inputs["source"] = frame.attrs
    columns = [c for c in frame if c != gene] if columns is None else columns
    if not gene or not 2 <= len(columns) <= 32:
        raise BadParam("Select a gene identifier and 2–32 conditions for a single panel.")
    if not title.isprintable() or len(title) > 50 or any(not c.isprintable() for c in columns):
        raise BadParam("Use printable condition names and a title up to 50 characters.")
    values = numeric_columns(frame, columns, sample_id=gene)
    if values.isna().any().any():
        raise BadParam("Missing expression means. Resolve missing values before clustering.")
    values.index = frame[gene].str.strip()
    varying = values.max(axis=1) > values.min(axis=1)
    if not varying.all():
        ctx.warn(f"Excluded {(~varying).sum()} constant genes without a defined z-score.")
    values = values.loc[varying]
    z = values.sub(values.mean(axis=1), axis=0).div(values.std(axis=1), axis=0)
    if not np.isfinite(z.to_numpy()).all():
        raise BadParam("Cannot standardize these values. Check the normalization and scale.")
    distinct = len(np.unique(z.to_numpy().round(10), axis=0))
    if distinct < 2:
        raise BadParam("Clustering requires at least two distinct nonconstant z-score profiles.")
    if k and not 2 <= k <= min(distinct, 10):
        raise BadParam(f"Choose k from 2 to {min(distinct, 10)}, or 0 for automatic selection.")
    if not k and len(z) < 3:
        raise BadParam("Automatic k needs at least three variable genes. Set k=2.")
    requested = set(must_label or [])
    if len(requested) > 24 or not requested.issubset(z.index):
        raise BadParam("Choose at most 24 labels from the variable gene IDs.")
    if any(not name.isprintable() or len(name) > 40 for name in requested):
        raise BadParam("Requested labels must be printable and at most 40 characters.")
    if bool(library) != bool(background):
        raise BadParam("Supply both a local GMT library and the tested background for enrichment.")
    if library:
        terms, ctx.inputs["library"] = read_gmt(library)
        universe, ctx.inputs["background"] = read_symbols(ctx.project_id, background, background_column)
        symbols = set(z.index.str.upper())
        if len(symbols) != len(z) or not symbols <= universe:
            raise BadParam("Enrichment needs distinct IDs present in the tested background, ignoring case.")
    ctx.summary.update(genes=len(z), excluded=len(frame) - len(z), conditions=len(columns),
                       k=k or "auto", k_selection="fixed" if k else "silhouette",
                       enrichment=bool(library))
    if ctx.dry_run:
        return
    members, scores = _cluster(z, k, distinct, seed)
    members["shown"] = _label_genes(members, requested)
    tables = {"membership": members, "z_scores": z.loc[members.gene].reset_index(),
              "k_scores": scores}
    sizes = members.groupby("module").size().tolist()
    ctx.summary.update(k=len(sizes), module_sizes=sizes, labeled=int(members.shown.sum()))
    if not k:
        ctx.summary["silhouette"] = float(scores.silhouette.max())
    caption = (f"Mean expression of {len(z)} genes, z-scored per gene using sample SD. "
               "Colors saturate at ±2. Signs show mean z-score direction per module. "
               f"K-means, {len(sizes)} modules, 50 restarts, seed {seed}. "
               + ("Fixed k." if k else "Selected k by peak mean silhouette."))
    if library:
        tables["enrichment"] = _enrichment(members, universe, terms)
        ctx.summary["shown_terms"] = int(tables["enrichment"].shown.sum())
        if tables["enrichment"].empty:
            ctx.warn("No terms met the size and overlap filters. Check identifiers and library.")
        caption += (f" Over-representation against {len(universe)} tested genes, one-sided "
                    "hypergeometric, BH per module over terms of size 10–500 with ≥3 hits. "
                    "Up to three terms per module with adjusted P < 0.05 and overlap Jaccard ≤0.5.")
    settings = {"columns": columns, "gene": gene, "title": title,
                "palette": ["#542788", "#998EC3", "#F7F7F7", "#F1A340", "#B35806"]}
    save_panel(ctx, "kmeans_heatmap", _render_heatmap, tables, settings, caption)

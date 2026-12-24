"""`cell.plot.*` — every figure the pipeline produces.

Every plot tool writes both `.pdf` (vector, fonttype 42 so text stays editable in
Illustrator) and `.png`, registers an artifact with a sidecar `.json` carrying
the tool, params, dataset_id and step_id, and returns the artifact id and paths
— never image bytes, unless `return_image=True` for a vision-capable client.
"""

from __future__ import annotations

import base64
import logging
import sys
from pathlib import Path
from typing import Any

from .. import knowledge as K
from .. import registry
from ..config import CONFIG
from ..errors import BadParam, NotFound
from ..memory import store
from ..style import palettes as PAL
from ..style import panels
from ..style.rcparams import font_warning, savefig, style
from ._base import Ctx, require_obs, tool

logger = logging.getLogger(__name__)


def _finish(ctx: Ctx, paths: dict[str, str], caption: str, params: dict[str, Any],
            return_image: bool, group: str = "") -> str:
    aid = ctx.add_artifact("figure", paths["pdf"], caption=caption, params=params)
    fw = font_warning()
    if fw:
        ctx.warn(fw)
    ctx.summary.update({"artifact_id": aid, "paths": paths,
                        "uri": f"cell://figure/{aid}"})
    if return_image:
        b = Path(paths["png"]).read_bytes()
        if len(b) < 700_000:
            ctx.summary["png_base64"] = base64.b64encode(b).decode()
        else:
            ctx.warn("PNG too large to inline; read it from the resource URI instead.")
    return aid


@tool("plot.umap", category="plot",
      summary="UMAP: a panel per colour key, or faceted by a categorical, with optional highlighting.")
def umap(dataset_id: str, color: list[str] | None = None, split_by: str = "",
         second_split: str = "", highlight: list[str] | None = None, ncols: int = 0,
         point_size: float = 0.0, cmap: str = "viridis", vcenter: float | None = None,
         legend_loc: str = "right margin", title: str = "",
         figsize: list[float] | None = None, palette: dict[str, str] | None = None,
         order: list[str] | None = None, save_prefix: str = "", group: str = "umap",
         return_image: bool = False, project_id: str = "", dry_run: bool = False,
         seed: int = 0, *, ctx: Ctx) -> None:
    """Plot the UMAP. One tool for the four shapes this figure actually takes.

    - a panel per colour key (obs columns, genes, or signature scores)
    - faceted by a categorical, every panel over grey context (`split_by`,
      plus `second_split` for a two-factor grid such as condition x timepoint)
    - a subset picked out against grey context (`highlight`)
    - and any combination: highlighting composes with faceting.

    `title`, `figsize`, `palette` and `order` override per figure without
    minting a new handle, so a figure can be tuned for a panel of a paper
    without changing the object every other figure is drawn from.

    Args:
        dataset_id: Handle or label with X_umap.
        color: obs columns and/or gene names. Empty and no `split_by` means
            every `score_*` / `HALLMARK_*` column, which is the signature grid.
        split_by: obs column to facet on (grid columns).
        second_split: second obs column (grid rows). Requires `split_by`.
        highlight: values of `color[0]` to draw in colour; everything else
            becomes grey context.
        ncols: panels per row. 0 picks a sensible default for the mode.
        point_size: foreground point size. 0 = automatic.
        cmap: colormap for continuous colours.
        vcenter: centre a diverging colormap here (signature scores want 0.0).
        legend_loc: "right margin", "on data", or "none".
        title: figure title. Default: derived from what is being drawn.
        figsize: [width, height] in inches, overriding the computed size.
        palette: {label: colour} for this figure only.
        order: category order for this figure only.
        save_prefix: filename stem. Default: derived, so two UMAPs of the same
            object do not overwrite each other.
        group: figure subdirectory.
        return_image: inline the PNG as base64 (vision-capable clients only).
        project_id: Defaults to the active project.
        dry_run: report the plan without drawing.
        seed: RNG seed.
    """
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    import scanpy as sc

    adata = registry.load(ctx.project_id, dataset_id)
    ctx.dataset_id = store.resolve_dataset_ref(ctx.project_id, dataset_id)
    if "X_umap" not in adata.obsm:
        from ..errors import no_embedding

        raise no_embedding("X_umap", list(adata.obsm.keys()))
    if second_split and not split_by:
        raise BadParam("second_split needs split_by",
                       remedy="split_by is the grid's columns; second_split adds rows.")

    def levels(key: str) -> list[str]:
        s = adata.obs[key]
        lv = (list(map(str, s.cat.categories)) if isinstance(s.dtype, pd.CategoricalDtype)
              else PAL.natural_order(s.astype(str)))
        if order:
            keep = [o for o in order if o in set(lv)]
            return keep or lv
        return lv

    XY = np.asarray(adata.obsm["X_umap"])

    # ---- faceted: one panel per level of split_by (x second_split) -----------
    if split_by:
        require_obs(adata, split_by)
        key = (color or [""])[0]
        if not key:
            raise BadParam("faceting needs a colour key",
                           remedy="Pass color=['cell_type'] alongside split_by.")
        require_obs(adata, key)
        if second_split:
            require_obs(adata, second_split)
        cols = levels(split_by)
        rows = levels(second_split) if second_split else [""]
        ctx.code = (
            "import matplotlib.pyplot as plt, numpy as np\n"
            f"XY = adata.obsm['X_umap']; lab = adata.obs[{key!r}].astype(str).to_numpy()\n"
            f"for r in {rows!r}:\n    for c in {cols!r}:\n"
            f"        m = adata.obs[{split_by!r}].astype(str).to_numpy() == c\n"
            "        ax.scatter(XY[:,0], XY[:,1], s=2, c='#E6E6E6', rasterized=True)\n"
            "        ax.scatter(XY[m,0], XY[m,1], s=4, rasterized=True)\n")
        if dry_run:
            ctx.summary = {"mode": "split", "grid": [len(rows), len(cols)],
                           "columns": cols, "rows": rows}
            return

        lab = adata.obs[key].astype(str).to_numpy()
        pal = dict(PAL.get_from_adata(adata, key) or PAL.celltype_palette(sorted(set(lab))))
        pal.update(palette or {})
        sk = adata.obs[split_by].astype(str).to_numpy()
        rk = adata.obs[second_split].astype(str).to_numpy() if second_split else None
        want = [str(x) for x in (highlight or [])] or None

        nc = len(cols) if second_split else min(ncols or 4, len(cols))
        nr = len(rows) if second_split else int(-(-len(cols) // nc))
        fs = tuple(figsize) if figsize else (4.6 * nc, 4.4 * nr)
        with style():
            fig, axes = plt.subplots(nr, nc, figsize=fs, squeeze=False)
            af = axes.flatten()
            plan = ([(r, c) for r in rows for c in cols] if second_split
                    else [("", c) for c in cols])
            counts: dict[str, int] = {}
            for ax, (r, c) in zip(af, plan):
                m = sk == c
                if second_split:
                    m = m & (rk == r)
                ax.scatter(XY[:, 0], XY[:, 1], s=2, c=PAL.CONTEXT_GREY, linewidths=0,
                           rasterized=True, zorder=1)
                shown = want if want else sorted(set(lab[m]))
                for lv in shown:
                    mm = m & (lab == lv)
                    if not mm.any():
                        continue
                    ax.scatter(XY[mm, 0], XY[mm, 1], s=point_size or 4,
                               c=pal.get(lv, PAL.UNKNOWN), linewidths=0,
                               rasterized=True, zorder=2, label=lv)
                t = f"{r} {c}".strip()
                counts[t] = int(m.sum())
                panels.style_umap_axis(ax, title=f"{t}  (n={int(m.sum())})", label_fs=16)
            for ax in af[len(plan):]:
                ax.set_visible(False)
            if title:
                fig.suptitle(title, fontweight="bold")
            if legend_loc != "none":
                h, lg = af[0].get_legend_handles_labels()
                if h:
                    fig.legend(h, lg, frameon=False, loc="center left",
                               bbox_to_anchor=(1.0, 0.5), markerscale=3)
            fig.tight_layout()
            stem = save_prefix or f"umap_split_{panels.slug(key)}_by_{panels.slug(split_by)}"
            paths = savefig(fig, ctx.figdir(group) / stem)
            plt.close(fig)

        ctx.summary = {"mode": "split", "color": key, "split_by": split_by,
                       "second_split": second_split or None,
                       "grid": [nr, nc], "n_per_panel": counts}
        _finish(ctx, paths, f"UMAP of {key} split by {split_by}",
                {"color": key, "split_by": split_by, "second_split": second_split},
                return_image, group)
        ctx.suggest("cell.plot.matrix", "cell.abundance.proportions")
        return

    # ---- panels: one per colour key ----------------------------------------
    keys = [c for c in (color or []) if c in adata.obs.columns or c in adata.var_names]
    missing = [c for c in (color or []) if c not in keys]
    if missing:
        ctx.warn(f"not found in obs or var: {missing} (skipped)")
    if not keys and not color:
        # No colour asked for: the signature grid, which is what score_* columns
        # are for. Diverging and centred, because a score is signed.
        keys = [c for c in adata.obs.columns
                if str(c).startswith(("score_", "HALLMARK_"))]
        if keys and vcenter is None:
            vcenter = 0.0
            if cmap == "viridis":
                cmap = "RdBu_r"
    if not keys:
        raise NotFound(
            f"none of {color} are obs columns or genes" if color else
            "no colour given and no score_* columns present",
            remedy="cell.io.describe lists the obs columns; cell.enrich.score_signature "
                   "writes score_* columns.",
            suggested_tool="cell.io.describe")

    ctx.code = (
        "import scanpy as sc\n"
        f"sc.pl.umap(adata, color={keys!r}, ncols={ncols or 2}, cmap={cmap!r},\n"
        f"           legend_loc={legend_loc!r}, frameon=True, show=False)\n")
    if dry_run:
        ctx.summary = {"mode": "highlight" if highlight else "panels", "color": keys,
                       "vcenter": vcenter}
        return

    want = [str(x) for x in (highlight or [])]
    nc = min(ncols or 2, len(keys))
    nr = int(-(-len(keys) // nc))
    fs = tuple(figsize) if figsize else (6.2 * nc, 5.8 * nr)
    with style():
        fig, axes = plt.subplots(nr, nc, figsize=fs, squeeze=False)
        af = axes.flatten()
        for ax, k in zip(af, keys):
            if want and k in adata.obs.columns:
                # Highlight mode: the chosen labels in colour, the rest as context.
                lab = adata.obs[k].astype(str).to_numpy()
                present = [v for v in want if v in set(lab)]
                if not present:
                    raise NotFound(f"none of {want} are in {k!r}",
                                   remedy=f"Present: {sorted(set(lab))[:20]}")
                pal = dict(PAL.get_from_adata(adata, k) or PAL.celltype_palette(present))
                pal.update(palette or {})
                ax.scatter(XY[:, 0], XY[:, 1], s=3, c=PAL.CONTEXT_GREY, linewidths=0,
                           rasterized=True, zorder=1)
                for lv in present:
                    m = lab == lv
                    ax.scatter(XY[m, 0], XY[m, 1], s=point_size or 8,
                               c=pal.get(lv, PAL.UNKNOWN), linewidths=0, rasterized=True,
                               zorder=2, label=f"{lv} (n={int(m.sum())})")
                if legend_loc != "none":
                    ax.legend(frameon=False, fontsize=12, loc="best", markerscale=2.0)
                panels.style_umap_axis(ax, title=title or k)
                continue

            kw: dict[str, Any] = {"show": False, "frameon": True, "cmap": cmap}
            if point_size:
                kw["size"] = point_size
            if vcenter is not None and k in adata.obs.columns and \
                    pd.api.types.is_numeric_dtype(adata.obs[k]):
                v = adata.obs[k].to_numpy(dtype=float)
                lim = float(np.nanpercentile(np.abs(v - vcenter), 99)) or 1.0
                kw["vmin"], kw["vmax"], kw["vcenter"] = vcenter - lim, vcenter + lim, vcenter
            if palette and k in adata.obs.columns:
                kw["palette"] = palette
            sc.pl.umap(adata, color=k, ax=ax,
                       legend_loc=(legend_loc if k in adata.obs.columns else None), **kw)
            panels.style_umap_axis(ax, title=title or k)
        for ax in af[len(keys):]:
            ax.set_visible(False)
        fig.tight_layout()
        stem = save_prefix or ("umap_highlight_" if want else "umap_") + \
            "_".join(panels.slug(k) for k in keys[:3])
        paths = savefig(fig, ctx.figdir(group) / stem)
        plt.close(fig)

    ctx.summary = {"mode": "highlight" if want else "panels", "color": keys,
                   "n_panels": len(keys), "n_cells": int(adata.n_obs),
                   "highlighted": want or None}
    _finish(ctx, paths, f"UMAP coloured by {keys}" + (f", highlighting {want}" if want else ""),
            {"color": keys, "cmap": cmap, "highlight": want or None}, return_image, group)
    ctx.suggest("cell.plot.matrix", "cell.plot.custom")


@tool("plot.matrix", category="plot",
      summary="Gene-by-group matrix as a dotplot or a heatmap.")
def matrix(dataset_id: str, groupby: str, genes: list[str] | None = None,
           gene_groups: dict[str, list[str]] | None = None, kind: str = "dot",
           cmap: str = "", standard_scale: str = "var", dot_max: float = 1.0,
           dendrogram: bool = False, cluster_genes: bool = False,
           order: list[str] | None = None, title: str = "",
           figsize: list[float] | None = None, save_prefix: str = "", group: str = "",
           return_image: bool = False, project_id: str = "", dry_run: bool = False,
           seed: int = 0, *, ctx: Ctx) -> None:
    """Expression of a gene panel across groups, as dots or a heatmap.

    Both are the same figure — genes on one axis, groups on the other, mean
    expression as colour — so they are one tool. The dotplot adds a second
    channel (fraction of cells expressing) as dot size; the heatmap is the right
    choice when that channel is noise, or when there are too many genes for dots
    to be legible.

    Args:
        dataset_id: Handle or label.
        groupby: obs column defining the groups (rows).
        genes: Genes to show. Empty uses the tissue pack's lineage markers.
        gene_groups: {header: [genes]} to draw with labelled brackets. Takes
            precedence over `genes`.
        kind: "dot" or "heatmap".
        cmap: Colormap. Default "Reds" for dots, "RdBu_r" for a heatmap.
        standard_scale: "var" (per gene), "group" (per group), or "none".
        dot_max: Largest dot as a fraction, dots only.
        dendrogram: Cluster the groups, dots only.
        cluster_genes: Order genes by expression similarity. Ignored when
            `gene_groups` is set, because the brackets define the order.
        order: Group order for this figure only, without minting a new handle.
        title: Figure title.
        figsize: [width, height] in inches, overriding the computed size.
        save_prefix: Filename stem.
        group: Figure subdirectory. Default: "dotplot" or "heatmap".
        return_image: Inline the PNG as base64.
        project_id: Defaults to the active project.
        dry_run: Report the gene selection only.
        seed: RNG seed.
    """
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    import scipy.sparse as sp

    if kind not in ("dot", "heatmap"):
        raise BadParam("kind must be 'dot' or 'heatmap'")
    cmap = cmap or ("Reds" if kind == "dot" else "RdBu_r")
    group = group or ("dotplot" if kind == "dot" else "heatmap")
    save_prefix = save_prefix or ("dotplot" if kind == "dot" else "heatmap")

    adata = registry.load(ctx.project_id, dataset_id, copy=True)
    require_obs(adata, groupby)
    organism = registry.get_organism(adata)
    ctx.dataset_id = store.resolve_dataset_ref(ctx.project_id, dataset_id)

    # A z-scaled X makes "expression" mean something else entirely; restore the
    # normalised layer rather than drawing a figure whose colour bar lies.
    if registry.get_x_state(adata) == "scaled" and "lognorm" in adata.layers:
        adata.X = adata.layers["lognorm"].copy()
        registry.set_x_state(adata, "lognorm")
        ctx.warn("X was z-scaled; restored layers['lognorm'] so colour means expression.")

    sel: Any
    if gene_groups:
        sel = {k: [g for g in v if g in adata.var_names] for k, v in gene_groups.items()}
        sel = {k: v for k, v in sel.items() if v}
        flat = [g for v in sel.values() for g in v]
    elif genes:
        flat = [g for g in genes if g in adata.var_names]
        sel = flat
    else:
        lin = K.lineages(organism)
        sel = {k: K.present(adata, v)[:4] for k, v in lin.items()}
        sel = {k: v for k, v in sel.items() if v}
        flat = [g for v in sel.values() for g in v]

    if dry_run:
        ctx.summary = {"kind": kind, "n_genes": len(flat),
                       "grouped": bool(gene_groups or not genes)}
        return
    if not flat:
        raise NotFound("none of the requested genes are in var_names",
                       remedy="cell.io.describe lists var_names; check the organism's "
                              "capitalisation (Trp53 vs TP53).")

    def group_order(index: Any = None) -> list[str]:
        s = adata.obs[groupby]
        lv = (list(map(str, s.cat.categories)) if isinstance(s.dtype, pd.CategoricalDtype)
              else PAL.natural_order(s.astype(str) if index is None else index))
        if order:
            keep = [o for o in order if o in set(lv)]
            return keep or lv
        return lv

    if kind == "dot":
        if cluster_genes and not isinstance(sel, dict):
            sel = panels.cluster_gene_order(adata, flat, groupby, group_order())
            flat = list(sel)
        if order:
            # panels.dotplot reads the categorical's order, so a per-figure order
            # is applied to a copy rather than to the stored object.
            adata.obs[groupby] = pd.Categorical(
                adata.obs[groupby].astype(str), categories=group_order(), ordered=True)
        res = panels.dotplot(adata, sel, groupby, ctx.figdir(group) / save_prefix,
                             cmap=cmap, dot_max=dot_max, title=title,
                             standard_scale=(None if standard_scale == "none"
                                             else standard_scale),
                             dendrogram=dendrogram)
        paths, n_groups = res["paths"], res["n_groups"]
    else:
        X = adata[:, flat].X
        X = X.toarray() if sp.issparse(X) else np.asarray(X)
        df = pd.DataFrame(X, columns=flat)
        df["_g"] = adata.obs[groupby].astype(str).to_numpy()
        M = df.groupby("_g", observed=True).mean()
        M = M.reindex([o for o in group_order(M.index) if o in M.index])
        if standard_scale == "var":
            M = (M - M.mean(axis=0)) / M.std(axis=0).replace(0, 1)
        elif standard_scale == "group":
            M = M.sub(M.mean(1), axis=0).div(M.std(1).replace(0, 1), axis=0)

        fs = tuple(figsize) if figsize else (0.30 * len(flat) + 3, 0.42 * len(M) + 2.5)
        with style():
            fig, ax = plt.subplots(figsize=fs)
            lim = float(np.nanmax(np.abs(M.to_numpy()))) or 1.0
            im = ax.imshow(M.to_numpy(), aspect="auto", cmap=cmap, vmin=-lim, vmax=lim)
            ax.set_xticks(range(len(flat)))
            ax.set_xticklabels(flat, rotation=90, fontsize=11, fontweight="bold")
            ax.set_yticks(range(len(M)))
            ax.set_yticklabels(M.index, fontsize=13, fontweight="bold")
            if title:
                ax.set_title(title, fontweight="bold")
            fig.colorbar(im, ax=ax, fraction=0.02, pad=0.02,
                         label="z-score" if standard_scale != "none" else "mean expression")
            fig.tight_layout()
            paths = savefig(fig, ctx.figdir(group) / save_prefix)
            plt.close(fig)
        n_groups = len(M)

    ctx.code = (
        "import scanpy as sc\n"
        + (f"sc.pl.dotplot(adata, {sel!r}, groupby={groupby!r}, cmap={cmap!r},\n"
           f"              standard_scale={standard_scale!r}, dot_max={dot_max}, show=False)\n"
           if kind == "dot" else
           f"sc.pl.matrixplot(adata, {flat!r}, groupby={groupby!r}, cmap={cmap!r},\n"
           f"                 standard_scale={standard_scale!r}, show=False)\n"))
    ctx.summary = {"kind": kind, "groupby": groupby, "n_genes": len(flat),
                   "n_groups": n_groups, "genes": flat[:40]}
    _finish(ctx, paths, f"{kind} of {len(flat)} genes by {groupby}",
            {"groupby": groupby, "cmap": cmap, "kind": kind, "n_genes": len(flat)},
            return_image, group)
    ctx.suggest("cell.annotate.apply_labels", "cell.plot.umap")


@tool("plot.de", category="plot",
      summary="Differential-expression figures: volcano grid, enrichment tile, or both.")
def de(kind: str = "volcano", de_run_id: str = "", enrich_run_ids: list[str] | None = None,
       labels: list[str] | None = None, library: str = "GO_Biological_Process_2023",
       ncols: int = 0, must_label: list[str] | None = None,
       highlight_genes: list[str] | None = None, fdr: float = 0.05, lfc: float = 0.5,
       n_label: int = 9, xlim_abs: float = 8.0, title: str = "", tile_size: float = 0.7,
       limit: int = 40, exclude_preset: str = "", top_n_terms: int = 5,
       save_prefix: str = "", group: str = "de", return_image: bool = False,
       project_id: str = "", dry_run: bool = False, seed: int = 0, *, ctx: Ctx) -> None:
    """Draw the figures that read out a DE run.

    Both group labels come from the run that was actually executed — never from
    a default. A volcano whose axes say "Burn" for a genotype comparison is
    worse than no figure, and the colours follow the same rule: the palette is
    derived from the contrast's own level names.

    Args:
        kind: "volcano" (grid of volcanoes, one per label), "enrichment" (fold
            enrichment tile from ORA runs), or "panel" (run ORA per label and
            draw both).
        de_run_id: The DE run. Required for "volcano" and "panel".
        enrich_run_ids: Enrichment runs to tile. Required for "enrichment".
        labels: Which cell-type panels to draw. Empty = every label in the run.
        library: Enrichment library, "panel" only.
        ncols: Panels per row. 0 = automatic.
        must_label: Genes to label even if they fall below the thresholds.
        highlight_genes: Genes to mark distinctly.
        fdr: FDR threshold for significance.
        lfc: |log2FC| threshold.
        n_label: Genes labelled per side.
        xlim_abs: Symmetric x-limit for the volcano.
        title: Figure title. Default: derived from the contrast.
        tile_size: Cell size of the enrichment tile.
        limit: Maximum pathways in the tile.
        exclude_preset: Named term-exclusion preset, "panel" only. Recorded in
            the sidecar and it must be stated in the figure legend.
        top_n_terms: Terms per direction, "panel" only.
        save_prefix: Filename stem.
        group: Figure subdirectory.
        return_image: Inline the PNG as base64.
        project_id: Defaults to the active project.
        dry_run: Report the plan only.
        seed: RNG seed.
    """
    import pandas as pd

    if kind not in ("volcano", "enrichment", "panel"):
        raise BadParam("kind must be 'volcano', 'enrichment' or 'panel'")

    def _contrast_of(run: dict[str, Any]) -> tuple[str, str]:
        """The two levels this run compared, or a typed refusal.

        Guessing here is how a figure ends up labelled with another
        experiment's condition names.
        """
        c = run["params"].get("contrast")
        if not c or len(c) < 2:
            raise BadParam(
                f"run {run.get('run_id', '?')!r} recorded no contrast, so the figure "
                f"cannot be labelled",
                remedy="Re-run the DE with an explicit contrast=[test, reference]. The "
                       "volcano's axis annotations and colours both come from it.",
                suggested_tool="cell.de.pseudobulk")
        return str(c[0]), str(c[1])

    # ---- enrichment tile ----------------------------------------------------
    if kind == "enrichment":
        if not enrich_run_ids:
            raise BadParam("kind='enrichment' needs enrich_run_ids",
                           remedy="cell.enrich.ora returns a run_id.",
                           suggested_tool="cell.enrich.ora")
        frames, params_seen = [], []
        for rid in enrich_run_ids:
            run = store.get_run(ctx.project_id, rid)
            if run is None:
                raise NotFound(f"unknown enrich run_id {rid!r}",
                               remedy="cell.memory.brief lists recent runs.")
            p = run["result"].get("table")
            if not p or not Path(p).exists():
                ctx.warn(f"{rid}: no result table on disk; skipped")
                continue
            frames.append(pd.read_csv(p))
            params_seen.append(run["params"])
        if not frames:
            raise NotFound("no enrichment tables to plot")
        df = pd.concat(frames, ignore_index=True)
        if df.empty:
            ctx.warn("The enrichment results are empty — nothing to plot.")
            ctx.summary = {"skipped": True, "reason": "no enriched terms"}
            return

        # Reference column first when the run recorded a contrast; otherwise let
        # the tile order by whatever directions are present rather than
        # asserting an order this experiment may not have.
        c = params_seen[0].get("contrast")
        order = [str(c[1]), str(c[0])] if c and len(c) >= 2 else []
        if not order:
            ctx.warn("This enrichment run recorded no contrast, so the tile's columns are "
                     "ordered by what is present rather than reference-first.")
        if dry_run:
            ctx.summary = {"kind": kind, "n_terms": int(df["pathway_clean"].nunique()),
                           "direction_order": order}
            return

        res = panels.enrichment_tile(df, ctx.figdir(group) / (save_prefix or "enrich_tile"),
                                     title=title, tile_size=tile_size, limit=limit,
                                     direction_order=order)
        if res.get("skipped"):
            ctx.summary = res
            return
        excl = params_seen[0].get("exclusion_preset")
        if excl:
            ctx.warn(f"This figure was produced with the exclusion preset {excl!r}. That is "
                     f"recorded in the sidecar JSON and must be stated in the figure legend.")
        ctx.summary = {"kind": kind, "n_terms": res["n_terms"],
                       "directions": res["directions"], "enrich_run_ids": enrich_run_ids,
                       "exclusion_preset": excl}
        _finish(ctx, res["paths"], title or "enrichment tile",
                {"enrich_run_ids": enrich_run_ids, "library": params_seen[0].get("library"),
                 "exclusion_preset": excl,
                 "excluded_terms": params_seen[0].get("excluded_terms"),
                 "background_size": params_seen[0].get("background_size")},
                return_image, group)
        ctx.suggest("cell.export.report")
        return

    # ---- volcano and panel both start from a DE run -------------------------
    if not de_run_id:
        raise BadParam(f"kind={kind!r} needs de_run_id",
                       remedy="cell.de.pseudobulk returns a de_run_id.",
                       suggested_tool="cell.de.pseudobulk")
    run = store.get_run(ctx.project_id, de_run_id)
    if run is None:
        raise NotFound(f"unknown de_run_id {de_run_id!r}",
                       remedy="cell.memory.brief lists recent runs.")
    tables = run["result"].get("tables", {})
    want = [str(x) for x in (labels or tables.keys())]
    missing = [x for x in want if x not in tables]
    if missing:
        raise NotFound(f"labels not in this run: {missing}",
                       remedy=f"Available: {sorted(tables)}")
    a, b = _contrast_of(run)
    level = run["result"].get("inference_level", run["params"].get("method"))

    if kind == "panel":
        from . import enrich_tools

        if dry_run:
            ctx.summary = {"kind": kind, "labels": want, "library": library,
                           "contrast": [a, b]}
            return
        v = de(kind="volcano", de_run_id=de_run_id, labels=want, ncols=ncols,
               must_label=must_label or [], highlight_genes=highlight_genes or [],
               fdr=fdr, lfc=lfc, group=group, project_id=ctx.project_id, seed=seed)
        for w in v.get("warnings", []):
            ctx.warn(f"[volcano] {w}")
        made = [{"kind": "volcano", "ok": v.get("ok"),
                 "artifact_id": v.get("summary", {}).get("artifact_id")}]
        for lb in want:
            e = enrich_tools.ora(de_run_id=de_run_id, label=lb, library=library, fdr=fdr,
                                 lfc=lfc, exclude_preset=exclude_preset,
                                 top_n_terms=top_n_terms, project_id=ctx.project_id,
                                 seed=seed)
            if not e.get("ok"):
                ctx.warn(f"[ora:{lb}] {e.get('error', {}).get('message', 'failed')}")
                continue
            t = de(kind="enrichment", enrich_run_ids=[e["summary"]["run_id"]],
                   title=f"{library.replace('_', ' ')} — {lb}",
                   save_prefix=f"enrich_tile_{panels.slug(lb)}", group=group,
                   project_id=ctx.project_id, seed=seed)
            made.append({"kind": "enrichment", "label": lb, "ok": t.get("ok"),
                         "artifact_id": t.get("summary", {}).get("artifact_id")})
        ctx.summary = {"kind": kind, "de_run_id": de_run_id, "contrast": [a, b],
                       "figures": made, "library": library, "labels": want}
        ctx.suggest("cell.export.report", "cell.memory.note")
        return

    # ---- volcano ------------------------------------------------------------
    if dry_run:
        ctx.summary = {"kind": kind, "panels": want, "contrast": [a, b],
                       "ncols": ncols or min(4, len(want))}
        return

    de_tables = {lb: pd.read_csv(tables[lb]) for lb in want}
    fname = (save_prefix or "volcano") + f"_{panels.slug(a)}_vs_{panels.slug(b)}"
    res = panels.volcano_grid(
        de_tables, ctx.figdir(group) / fname, group_a=a, group_b=b,
        ncols=(ncols or None), fdr=fdr, lfc=lfc, n_label=n_label,
        must_label=must_label or [], highlight_genes=highlight_genes or [],
        xlim=(-abs(xlim_abs), abs(xlim_abs)), title_suffix=title)

    if run["params"].get("method") == "wilcoxon" or level == "cell":
        ctx.warn("This DE run is cell-wise (EXPLORATORY). The per-panel counts are inflated "
                 "relative to pseudobulk because cells within a sample are treated as "
                 "independent replicates. The caption metadata records this.")

    ctx.summary = {"kind": kind, "de_run_id": de_run_id, "contrast": [a, b],
                   "counts": res["counts"], "n_panels": res["n_panels"],
                   "inference_level": level, "thresholds": {"fdr": fdr, "lfc": lfc}}
    _finish(ctx, res["paths"], f"volcano grid {a} vs {b} ({level} inference)",
            {"de_run_id": de_run_id, "contrast": [a, b], "fdr": fdr, "lfc": lfc,
             "inference_level": level, "method": run["params"].get("method")},
            return_image, group)
    ctx.suggest("cell.enrich.ora", "cell.export.report")


#: File kinds worth registering when agent-written plot code leaves them behind.
_PLOT_CAPTURED = {".png": "figure", ".pdf": "figure", ".svg": "figure",
                  ".csv": "table", ".tsv": "table"}


@tool("plot.custom", category="plot",
      summary="Run your own matplotlib against the house style. For figures no tool covers.")
def custom(code: str, dataset_id: str = "", caption: str = "", group: str = "custom",
           timeout_s: int = 300, project_id: str = "", dry_run: bool = False,
           seed: int = 0, *, ctx: Ctx) -> None:
    """Draw a figure the typed plot tools cannot.

    Runs in a subprocess against the managed venv, so a crash or a runaway loop
    kills the child and leaves the server answering. Unlike cell.runtime.exec it
    is not marked destructive and takes no `confirm`: drawing a figure is not the
    same risk as rewriting an experiment, and making them one switch meant the
    only way to change an axis label was to also permit arbitrary data mutation.
    It still executes real Python, so it is gated on --allow-plot-code.

    Read the `sop_figure_style` prompt first. Your code starts with the style
    layer already imported and the object's palette resolved, so staying on-style
    costs nothing:

        plt, np, pd, sc          matplotlib / numpy / pandas / scanpy
        adata                    the handle, already read (if dataset_id given)
        style, savefig           the style context manager and writer
        PAL, panels              palettes and the reusable panel builders
        FIGDIR                   where to write: FIGDIR / "<name>"
        PALETTE                  colours already on the object, keyed by label

    Whatever you write into FIGDIR is registered as an artifact and, unlike the
    typed tools, the code you wrote is recorded verbatim — so a custom figure is
    reproducible from the exported notebook.

    Args:
        code: Python source. Write files under FIGDIR; do not call plt.show().
        dataset_id: Handle or label to bind as `adata`.
        caption: What the figure shows. Goes in the artifact and its sidecar.
        group: Subdirectory under figures/, e.g. "umap" or "de".
        timeout_s: Wall-clock limit; the child is killed past it.
        project_id: Defaults to the active project.
        dry_run: Report what would run without executing.
        seed: Seeds random and numpy in the child.
    """
    from .. import registry
    from ..runtimes import bridge

    py = CONFIG.shared_python()
    if dry_run:
        ctx.summary = {"enabled": CONFIG.allow_plot_code, "n_chars": len(code),
                       "python": str(py), "venv_exists": py.exists(), "group": group}
        return
    if not CONFIG.allow_plot_code:
        raise BadParam(
            "agent-written plotting is disabled",
            remedy="Restart the server with --allow-plot-code (or set "
                   "CELLMCP_ALLOW_PLOT_CODE=1). It runs Python in a subprocess, so it "
                   "is off by default — but it is a narrower gate than --allow-raw-exec "
                   "and does not permit writing to your datasets. The typed plot tools "
                   "need no flag.",
            suggested_tool="cell.plot.umap")
    if not py.exists():
        # Fall back to the interpreter the server itself runs on. The managed
        # venv exists to isolate *dependencies* for arbitrary code that might
        # install things; plotting code does not, and it already has everything
        # it needs here. Crash isolation is unaffected either way, because this
        # is a subprocess regardless -- so demanding a multi-minute venv build
        # before anyone can draw a figure buys nothing.
        py = Path(sys.executable)

    resolved = store.resolve_dataset_ref(ctx.project_id, dataset_id) if dataset_id else ""
    if dataset_id and not resolved:
        raise registry.bad_handle(ctx.project_id, dataset_id)
    h5ad = (store.get_dataset(ctx.project_id, resolved) or {}).get("path", "") if resolved else ""
    ctx.dataset_id = resolved or None

    figdir = ctx.figdir(group)
    # The palette is resolved here rather than left to the code, so two custom
    # figures of the same object agree with each other and with the typed tools.
    palette: dict[str, str] = {}
    if resolved:
        try:
            a = registry.peek(ctx.project_id, resolved)
            for key in a.obs.columns:
                got = PAL.get_from_adata(a, key)
                if got:
                    palette.update(got)
        except Exception:  # noqa: BLE001 - a palette is a nicety, never a failure
            palette = {}

    preamble = (
        "import random, sys\n"
        "from pathlib import Path\n"
        "import matplotlib\n"
        "matplotlib.use('Agg')\n"
        "import matplotlib.pyplot as plt\n"
        "import numpy as np, pandas as pd\n"
        "import scanpy as sc\n"
        "from cellmcp.style.rcparams import style, savefig\n"
        "from cellmcp.style import palettes as PAL, panels\n"
        f"random.seed({seed})\nnp.random.seed({seed})\n"
        f"FIGDIR = Path(r{str(figdir)!r})\n"
        f"PALETTE = {palette!r}\n"
        + (f"import anndata as _ad\nadata = _ad.read_h5ad(r{str(h5ad)!r})\n" if h5ad else "")
    )
    script = CONFIG.exec_dir(ctx.project_id) / f"{store.new_id('plot', 8)}.py"
    script.write_text(preamble + "\n" + code, encoding="utf-8")

    before = {p: p.stat().st_mtime for p in figdir.rglob("*")
              if p.is_file() and p.suffix.lower() in _PLOT_CAPTURED}
    log = CONFIG.ensure_project_dirs(ctx.project_id) / "logs" / f"{script.stem}.log"
    exit_code, tail = bridge._run([str(py), str(script)], log, timeout=timeout_s, cwd=figdir)
    after = {p: p.stat().st_mtime for p in figdir.rglob("*")
             if p.is_file() and p.suffix.lower() in _PLOT_CAPTURED}
    new = [p for p, m in after.items() if before.get(p) != m]

    for p in sorted(new)[:12]:
        ctx.add_artifact(_PLOT_CAPTURED[p.suffix.lower()], p,
                         caption=caption or f"custom figure: {p.name}",
                         params={"group": group, "dataset_id": resolved})

    # Verbatim, and executable: this is the only figure path in the server whose
    # recorded code actually regenerates the figure.
    ctx.code = code
    if resolved:
        ctx.inputs = {"dataset_id": resolved}
    fw = font_warning()
    if fw:
        ctx.warn(fw)
    ctx.summary = {"exit_code": exit_code, "n_figures": len(new),
                   "figures": [p.name for p in sorted(new)[:12]],
                   "figdir": str(figdir), "stdout_tail": tail[-800:]}
    if exit_code != 0:
        ctx.warn(f"exit code {exit_code} — the code failed; see stdout_tail. The server "
                 f"is unaffected because this ran in a separate process.")
    elif not new:
        ctx.warn("The code ran but wrote no figure. Write to FIGDIR / '<name>' via "
                 "savefig(fig, FIGDIR / 'name'); plt.show() does nothing here.")
    ctx.suggest("cell.plot.umap", "cell.export.notebook")

"""`cell.help.*` — tool discovery and state-aware next steps.

`workflow` reads
the project state and tells the caller what to do next; `list_tools` keeps the
catalogue out of the system prompt.
"""

from __future__ import annotations

from typing import Any

from ..config import CONFIG
from ..memory import recall
from ._base import REGISTRY, Ctx, tool

CATEGORY_BLURB = {
    "context": "Find literal passages in one selected local research note.",
    "data": "Read file metadata before loading a matrix or image.",
    "table": "Summaries, independent comparisons and PCA from local quantitative tables.",
    "pathway": "Offline over-representation using the full tested background.",
    "figure": "Publication figures, plotted values and a reusable plotting script.",
    "cite": "Search public PubMed records or export local references and BibTeX.",
    "genome": "Alignment summaries and interval overlaps via samtools and bedtools.",
    "memory": "Project memory: open/resume, brief, annotations, parameters, decisions, notes.",
    "io": "Ingest and handles: load 10x/h5ad/mtx/Seurat, describe, lineage, save.",
    "qc": "Per-sample QC statistics, threshold discovery, filtering, ambient RNA.",
    "meta": "Sample metadata, categorical ordering, colour palettes.",
    "doublet": "Doublet calling (always per sample) and cluster-level enrichment.",
    "integrate": "Normalization, HVG, PCA, Harmony and alternative batch correction.",
    "cluster": "Neighbours, UMAP, Leiden, resolution sweep, marker ranking, cluster QC.",
    "annotate": "Lineage scoring, label proposal, contamination audit, refinement loop.",
    "sub": "Subclustering with proper re-normalization; drop clusters; map labels back.",
    "de": "Differential expression: pseudobulk (default) and cell-wise (exploratory).",
    "enrich": "ORA, GSEA, TF activity, per-cell signature and Hallmark scoring.",
    "abundance": "Differential abundance: Milo, scCODA, per-sample proportions.",
    "traj": "Trajectories: principal graph, PAGA, DPT, CellRank real-time kernel.",
    "ccc": "Cell-cell communication: LIANA and CellChat, with a min-cells floor.",
    "plot": "Single-cell figures include UMAPs, dotplots, volcano grids, enrichment tiles, legends.",
    "atlas": "Reference atlases: CellTypist, Census, label transfer, orthologs.",
    "runtime": "Runtime status, local R library, version manifest, vetted R scripts.",
    "export": "Notebook, project report, methods draft and reproducibility bundle.",
    "help": "Catalog, argument details and workflow guidance.",
}


@tool("cell.help.list_tools", category="help",
      summary="List available tools, optionally filtered by category.")
def list_tools(category: str = "", project_id: str = "", dry_run: bool = False,
               seed: int = 0, *, ctx: Ctx) -> None:
    """Browse the tool catalogue without putting it all in your context.

    Args:
        category: One of context, data, table, pathway, figure, cite, genome, memory, io, qc, meta, doublet, integrate, cluster,
            annotate, sub, de, enrich, abundance, traj, ccc, plot, atlas,
            runtime, export, help. Empty = the category index only.
        project_id: Defaults to the active project.
        dry_run: No effect.
        seed: Unused.
    """
    enabled = {n: s for n, s in REGISTRY.items() if CONFIG.namespace_enabled(n)}
    by_cat: dict[str, list[dict[str, Any]]] = {}
    for name, spec in sorted(enabled.items()):
        by_cat.setdefault(spec.category, []).append({
            "tool": name, "summary": spec.summary[:110],
            **({"destructive": True} if spec.destructive else {}),
            **({"needs_network": True} if spec.needs_network else {}),
            **({"needs_r": True} if spec.needs_r else {}),
        })

    if category:
        if category not in by_cat:
            ctx.summary = {"error": f"unknown category {category!r}",
                           "categories": sorted(by_cat)}
            return
        ctx.summary = {"category": category, "blurb": CATEGORY_BLURB.get(category, ""),
                       "n_tools": len(by_cat[category]), "tools": by_cat[category]}
    else:
        ctx.summary = {
            "profile": CONFIG.profile,
            "n_tools_total": len(enabled),
            "categories": {c: {"n": len(v), "about": CATEGORY_BLURB.get(c, "")}
                           for c, v in sorted(by_cat.items())},
            "hint": "Call cell.help.list_tools(category='table') for one category's tools, "
                    "or cell.help.workflow for state-aware next steps.",
        }
    ctx.suggest("cell.help.workflow", "cell.memory.brief")


@tool("cell.help.workflow", category="help",
      summary="State-aware next steps: reads the project and tells you what to do next.")
def workflow(project_id: str = "", dry_run: bool = False, seed: int = 0, *, ctx: Ctx) -> None:
    """What should I do next? Answered from the actual project state.

    Args:
        project_id: Defaults to the active project.
        dry_run: No effect.
        seed: Unused.
    """
    st = recall.workflow_state(ctx.project_id)
    nxt = st.pop("next_suggested_tools", [])
    done = [k.replace("has_", "") for k, v in st.items() if v]
    todo = [k.replace("has_", "") for k, v in st.items() if not v]
    from pathlib import Path
    sops = sorted(p.stem for p in (Path(__file__).parents[1] / "prompts").glob("*.md")
                  if (CONFIG.profile != "general" or p.stem.startswith("sop_bio_"))
                  and (CONFIG.profile != "core" or p.stem not in {"sop_trajectory", "sop_communication"}))
    ctx.summary = {
        "completed": done, "not_yet_done": todo, "next_steps": nxt,
        "sops": sops,
        "hint": "The SOP prompts are short numbered procedures naming the exact tools. "
                "Load the one that matches what you are about to do.",
    }
    ctx.suggest(*[d["tool"] for d in nxt])


@tool("cell.help.explain_tool", category="help",
      summary="Full docstring and argument list for one tool.")
def explain_tool(tool_name: str, project_id: str = "", dry_run: bool = False,
                 seed: int = 0, *, ctx: Ctx) -> None:
    """Read one tool's full documentation without loading every docstring.

    Args:
        tool_name: Full dotted name, e.g. "cell.de.pseudobulk".
        project_id: Defaults to the active project.
        dry_run: No effect.
        seed: Unused.
    """
    import inspect

    spec = REGISTRY.get(tool_name)
    if spec is None or not CONFIG.namespace_enabled(tool_name):
        near = [n for n in REGISTRY if CONFIG.namespace_enabled(n) and tool_name.split(".")[-1] in n]
        ctx.summary = {"error": f"unknown tool {tool_name!r}", "did_you_mean": near[:8],
                       "hint": "cell.help.list_tools lists everything."}
        return
    sig = inspect.signature(spec.fn)
    ctx.summary = {
        "tool": tool_name, "category": spec.category,
        "destructive": spec.destructive, "needs_network": spec.needs_network,
        "needs_r": spec.needs_r,
        "parameters": {k: {"default": (None if p.default is inspect.Parameter.empty
                                       else repr(p.default)),
                           "required": p.default is inspect.Parameter.empty}
                       for k, p in sig.parameters.items()},
        "doc": (spec.fn.__doc__ or "")[:2500],
    }

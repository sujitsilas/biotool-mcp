"""Over-representation for independent local gene lists."""

from __future__ import annotations

from .. import pathways
from ..memory import store
from ._base import Ctx, tool


@tool("bio.pathway.ora", category="pathway")
def ora(query: str, background: str, library: str = "GO_Biological_Process_2023",
        gene_column: str = "gene", background_column: str = "gene", lab_filter: bool = True,
        project_id: str = "", dry_run: bool = False, seed: int = 0, *, ctx: Ctx) -> None:
    """Test local gene sets against a supplied universe. Never uploads identifiers.

    Matching is case-insensitive and deduplicated. Supply the same identifier
    system and species for all inputs. No ortholog conversion is performed.

    Args:
        query: One symbol per line in TXT, CSV/TSV path or table artifact ID.
        background: All genes eligible for selection, in the same formats.
        library: Local GMT path or library stem under BIOTOOL_GMT_DIR.
        gene_column: Query table field.
        background_column: Background table field.
        lab_filter: Test terms of size 10–500 with at least 3 hits. False tests all with hits.
        project_id: Defaults to the active project.
        dry_run: Validate files and preview set sizes without testing.
        seed: Unused.
    """
    genes, q = pathways.read_symbols(ctx.project_id, query, gene_column)
    universe, bg = pathways.read_symbols(ctx.project_id, background, background_column)
    pathways.validate(genes, universe)
    terms, gmt = pathways.read_gmt(library)
    ctx.inputs = {"query": q, "background": bg, "library": gmt}
    ctx.summary = {
        "n_query": len(genes), "n_background": len(universe), "library": gmt["path"],
        "library_terms": len(terms), "test": "one-sided hypergeometric",
        "bh_family": "10–500 background genes and ≥3 hits" if lab_filter else "all terms with hits",
    }
    if dry_run:
        return
    df = pathways.overrepresentation(genes, universe, terms, lab_filter)
    if df.empty:
        ctx.warn("No terms passed the test filters. Check identifier conventions and species.")
    path = ctx.tabledir() / f"{store.new_id('ora', 16)}.csv"
    df.to_csv(path, mode="x", index=False)
    artifact = ctx.add_artifact("table", path, "Local gene set over-representation",
                                {**ctx.summary, "inputs": ctx.inputs})
    ctx.summary.update(table=artifact, terms_tested=len(df),
                       significant_at_005=int((df.padj < .05).sum()),
                       top_terms=df.drop(columns=["genes"]).head(5).to_dict("records"))
    ctx.code = ("from cellmcp.pathways import reproduce\n"
                f"enrichment = reproduce({ctx.inputs!r}, {gene_column!r}, "
                f"{background_column!r}, {lab_filter!r})\nenrichment.head()\n")
    ctx.suggest("bio.cite.export", "cell.export.methods_paragraph")

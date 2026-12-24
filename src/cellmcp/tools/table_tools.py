"""Sample-by-feature table tools for local measurements and existing artifacts."""

from __future__ import annotations

from typing import Any

import pandas as pd

from .. import tables
from ..memory import store
from ..returns import df_records
from ._base import Ctx, tool


def _read(ctx: Ctx, source: str, operation: str, **params: Any) -> pd.DataFrame:
    frame = tables.load_table(ctx.project_id, source)
    ctx.inputs = {"source": source, **frame.attrs}
    ctx.summary = {"n_rows": len(frame), "n_columns": len(frame.columns)}
    if not ctx.dry_run:
        target = "scores, loadings, variance" if operation == "pca" else "result"
        ctx.code = (
            "from cellmcp import tables\n"
            f"frame = tables.load_table('', {frame.attrs['path']!r})\n"
            f"if frame.attrs['sha256'] != {frame.attrs['sha256']!r}:\n"
            "    raise ValueError('Source table changed since analysis')\n"
            f"{target} = tables.{operation}(frame, **{params!r})\n"
            f"{target}\n"
        )
    return frame


def _save(ctx: Ctx, frame: pd.DataFrame, name: str, caption: str, **params: Any) -> str:
    aid = store.new_id("art", 16)
    path = ctx.tabledir() / f"{name}_{aid}.csv"
    frame.to_csv(path, mode="x", index=False)
    return ctx.add_artifact("table", path, caption, {**ctx.inputs, **params}, artifact_id=aid)


@tool("bio.table.inspect", category="table")
def inspect(
    source: str, project_id: str = "", dry_run: bool = False, seed: int = 0, *, ctx: Ctx,
) -> None:
    """Inspect a local table's dimensions, field types, missing and distinct counts.

    Use one header row and UTF-8 CSV/TSV with optional gzip. Blank, NA, N/A, NaN
    and nan fields count as missing. The first twelve columns are shown inline.

    Args:
        source: Local path or a table artifact ID from this project.
        project_id: Defaults to the active project.
        dry_run: Preview the schema without saving the full column inventory.
        seed: Unused.
    """
    frame = _read(ctx, source, "inspect_columns")
    inventory = tables.inspect_columns(frame)
    ctx.summary["columns"] = df_records(inventory, limit=12)
    if not dry_run:
        ctx.summary["inventory"] = _save(ctx, inventory, "columns", "Column quality and types")
    ctx.suggest("bio.table.summarize", "bio.table.compare", "bio.table.pca", "bio.figure.plot")


@tool("bio.table.summarize", category="table")
def summarize(
    source: str, features: list[str], group_by: str = "", project_id: str = "",
    dry_run: bool = False, seed: int = 0, *, ctx: Ctx,
) -> None:
    """Summarize each numeric feature, optionally by group, ignoring missing values.

    The table includes observed and missing counts, mean, sample SD, minimum,
    quartiles, median and maximum. Groups require complete labels.

    Args:
        source: Local CSV/TSV[.gz] path or project table artifact ID.
        features: Numeric measurement column names.
        group_by: Optional column of group labels.
        project_id: Defaults to the active project.
        dry_run: Validate inputs without writing summaries.
        seed: Unused.
    """
    params = {"features": features, "group_by": group_by}
    frame = _read(ctx, source, "summarize", **params)
    if dry_run:
        tables.numeric_columns(frame, **params)
        return
    stats = tables.summarize(frame, **params)
    ctx.summary.update(
        n_groups=int(stats["group"].nunique()),
        n_features=len(features),
        preview=df_records(stats, limit=3),
        table=_save(ctx, stats, "summary", "Descriptive statistics by group and feature", **params),
    )
    ctx.suggest("bio.table.compare", "bio.table.pca", "bio.figure.plot")


@tool("bio.table.compare", category="table")
def compare(
    source: str, features: list[str], group_by: str, group_a: str, group_b: str,
    sample_id: str, project_id: str = "", dry_run: bool = False, seed: int = 0, *, ctx: Ctx,
) -> None:
    """Compare independent groups by two-sided Welch t-tests on continuous measurements.

    Reports mean(A) minus mean(B), 95% confidence interval and BH-adjusted p over
    tested features. Missing measurements are excluded per feature. Requires two
    observed units per arm and some within-group variation. Unsuitable for paired
    observations, individual cells within samples or untransformed count data.

    Args:
        source: Local CSV/TSV[.gz] path or project table artifact ID.
        features: Numeric measurement columns in one multiple-testing family.
        group_by: Group label column.
        group_a: First group label, as text.
        group_b: Reference group label, as text.
        sample_id: Unique independent biological unit ID column.
        project_id: Defaults to the active project.
        dry_run: Check the design without testing or writing results.
        seed: Unused.
    """
    params = {
        "features": features, "group_by": group_by, "group_a": group_a, "group_b": group_b,
        "sample_id": sample_id,
    }
    frame = _read(ctx, source, "compare", **params)
    ctx.warn("One row must represent an independent biological replicate. Unique IDs alone "
             "cannot establish independence. Use a paired model for repeated measures.")
    if dry_run:
        a, b = tables.comparison_groups(frame, **params)
        ctx.summary.update(n_a=len(a), n_b=len(b))
        return
    result = tables.compare(frame, **params)
    tested = int((result.status == "tested").sum())
    if tested < len(features):
        ctx.warn(f"Excluded {len(features) - tested} untestable features from BH. "
                 "See the status column for reasons.")
    omitted = int((~frame[group_by].isin([group_a, group_b])).sum())
    if omitted:
        ctx.warn(f"Ignored {omitted} rows outside the two selected groups.")
    ctx.summary.update(
        method="Two-sided Welch t-test, BH across tested features",
        effect=f"mean({group_a}) minus mean({group_b})",
        n_tested=tested,
        n_adjusted_p_below_0_05=int((result.padj < 0.05).sum()),
        table=_save(ctx, result, "compare", "Welch tests with 95% CIs and BH adjustment", **params),
    )
    ctx.suggest("bio.figure.plot", "cell.export.notebook")


@tool("bio.table.pca", category="table")
def pca(
    source: str, features: list[str], sample_id: str, group_by: str = "",
    n_components: int = 2, scale: bool = True, project_id: str = "", dry_run: bool = False,
    seed: int = 0, *, ctx: Ctx,
) -> None:
    """Run centered PCA on a complete sample-by-feature matrix.

    Returns sample scores, unit eigenvectors with centers and scales, and variance
    by component. Use the scores artifact in bio.figure.plot with x=PC1 and y=PC2.

    Args:
        source: Local CSV/TSV[.gz] path or project table artifact ID.
        features: Nonconstant numeric measurements, already normalized as needed.
        sample_id: Unique sample identifier column, retained in the scores.
        group_by: Optional group label column carried through to scores.
        n_components: Components to retain, up to min(features, samples minus one).
        scale: Divide each centered feature by its population standard deviation.
        project_id: Defaults to the active project.
        dry_run: Check inputs without fitting or writing results.
        seed: Unused. The full SVD is deterministic.
    """
    params = {"features": features, "sample_id": sample_id, "group_by": group_by,
              "n_components": n_components}
    frame = _read(ctx, source, "pca", **params, scale=scale)
    if dry_run:
        tables.pca_matrix(frame, **params)
        return
    scores, loadings, variance = tables.pca(frame, **params, scale=scale)
    ctx.summary.update(
        explained_variance_ratio=variance.explained_variance_ratio.head(10).tolist(),
        scaled=scale, n_components=n_components,
    )
    for name, table, caption in (
        ("scores", scores, "Sample principal component scores"),
        ("loadings", loadings, "PCA unit eigenvectors, feature centers and scales"),
        ("variance", variance, "Variance and fraction explained by component"),
    ):
        ctx.summary[name] = _save(ctx, table, f"pca_{name}", caption, **params, scale=scale)
    ctx.suggest("bio.figure.plot", "cell.export.notebook")

"""Local table analysis shared by MCP tools and exported Python notebooks."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

from .config import CONFIG
from .errors import BadParam, InsufficientReplicates, InvalidHandle, NotFound
from .memory import store

# These tools hold strings, numeric copies and analysis results in memory together.
_MAX_BYTES = 64 * 1024**2
_MAX_CELLS = 4_000_000
_MISSING = {"", "NA", "N/A", "NaN", "nan"}


def _resolve(project_id: str, source: str) -> Path:
    key = source.removeprefix("cell://artifact/")
    if key.startswith("art_") and not Path(key).suffix:
        row = store.get_artifact(project_id, key)
        if not row or row["kind"] != "table":
            raise InvalidHandle(
                f"No table artifact {key!r} in this project.",
                remedy="Supply a table artifact ID or an absolute local CSV or TSV path.",
            )
        source = row["path"]
    if not source or "://" in source or "\x00" in source:
        raise BadParam("Provide a local CSV or TSV path, or a registered table ID.")
    path = CONFIG.resolve_input(source).resolve()
    if not path.is_file():
        raise NotFound(f"No local file at {path}.", remedy="Check the path and --data-dir.")
    return path


def load_table(project_id: str, source: str) -> pd.DataFrame:
    """Read a UTF-8 CSV/TSV[.gz] or project table artifact, preserving text IDs.

    Empty, NA, N/A, NaN and nan fields are missing. The source path and SHA-256
    of the original file (compressed bytes for gzip) travel in DataFrame.attrs.
    """
    try:
        path = _resolve(project_id, source)
        name = path.name.lower()
        suffix = Path(name.removesuffix(".gz")).suffix
        if suffix not in (".csv", ".tsv"):
            raise BadParam("Supported file types are .csv, .tsv, .csv.gz and .tsv.gz.")
        with path.open("rb") as handle:
            data = handle.read(_MAX_BYTES + 1)
        if len(data) > _MAX_BYTES:
            raise BadParam("File exceeds the 64 MiB in-memory table limit.")
        digest = hashlib.sha256(data).hexdigest()
        if name.endswith(".gz"):
            with gzip.GzipFile(fileobj=io.BytesIO(data)) as handle:
                data = handle.read(_MAX_BYTES + 1)
            if len(data) > _MAX_BYTES:
                raise BadParam("Decompressed table exceeds the 64 MiB limit.")
        if b"\x00" in data:
            raise BadParam("Embedded NUL in table. Export the input as UTF-8 text.")
        lines = io.TextIOWrapper(io.BytesIO(data), encoding="utf-8-sig", newline="")
        rows = csv.reader(lines, delimiter="," if suffix == ".csv" else "\t", strict=True)
        header = next(rows, [])
        # A common pandas export stores the index in an unnamed first column.
        if header and header[0] == "":
            header[0] = "index"
        if not header or any(not s.strip() for s in header) or len(set(header)) != len(header):
            raise BadParam("Provide a header row with unique, nonempty column names.")
        records = []
        for row in rows:
            if not row:
                continue
            if len(row) != len(header):
                raise BadParam(f"Wrong number of fields at line {rows.line_num}.")
            if (len(records) + 1) * len(header) > _MAX_CELLS:
                raise BadParam(f"Table exceeds the {_MAX_CELLS:,} cell limit. Select a subset.")
            records.append([None if item.strip() in _MISSING else item for item in row])
    except (OSError, UnicodeError, ValueError, RuntimeError, EOFError, csv.Error, zlib.error) as exc:
        raise BadParam(
            f"Could not read table: {exc}",
            remedy="Check permissions, UTF-8 encoding, delimiters and gzip compression.",
        ) from exc
    if not records:
        raise BadParam("This table has no data rows.")
    frame = pd.DataFrame(records, columns=header, dtype="string")
    frame.attrs.update(path=str(path), sha256=digest)
    return frame


def inspect_columns(frame: pd.DataFrame) -> pd.DataFrame:
    """Report column quality without exposing individual measurements or names."""
    rows = []
    for name, series in frame.items():
        observed = series.dropna()
        numeric = pd.to_numeric(observed, errors="coerce")
        kind = "numeric" if np.isfinite(numeric.to_numpy(dtype=float, na_value=np.nan)).all() else "text"
        rows.append({
            "column": name,
            "type": kind if len(observed) else "empty",
            "missing": len(frame) - len(observed),
            "distinct": observed.nunique(),
        })
    return pd.DataFrame(rows)


def numeric_columns(frame: pd.DataFrame, features: list[str], group_by: str = "", sample_id: str = "") -> pd.DataFrame:
    """Validate measurement and optional metadata columns before numeric coercion."""
    if not features or len(set(features)) != len(features):
        raise BadParam("Supply a nonempty list of distinct numeric features.")
    names = [*features, *(x for x in (group_by, sample_id) if x)]
    if len(set(names)) != len(names):
        raise BadParam("Sample ID, grouping and measurement columns must be distinct.")
    missing = [key for key in names if key not in frame]
    if missing:
        raise BadParam(f"Unknown columns: {missing[:10]}.", suggested_tool="bio.table.inspect")
    if group_by and frame[group_by].isna().any():
        raise BadParam(f"Missing group labels in {group_by!r}. Resolve them before grouping.")
    if sample_id and (frame[sample_id].isna().any() or frame[sample_id].astype("string").str.strip().duplicated().any()):
        raise BadParam(
            f"Each row needs a unique, nonmissing {sample_id!r}.",
            remedy="Summarize technical replicates per independent unit or use a paired model.",
        )
    values = frame[features].apply(pd.to_numeric, errors="coerce").astype(float)
    invalid = (values.isna() & frame[features].notna()) | np.isinf(values)
    if invalid.any().any():
        bad = list(values.columns[invalid.any()])
        raise BadParam(f"Non-numeric or infinite measurements in {bad[:10]}.")
    return values


def summarize(frame: pd.DataFrame, features: list[str], group_by: str = "") -> pd.DataFrame:
    """Describe observed measurements, retaining group and missing-value counts."""
    values = numeric_columns(frame, features, group_by)
    groups = values.groupby(frame[group_by], sort=False) if group_by else [("all", values)]
    tables = []
    for group, chunk in groups:
        summary = chunk.describe().T.rename(columns={
            "count": "n", "std": "sd", "25%": "q25", "50%": "median", "75%": "q75",
        })
        summary["n"] = summary["n"].astype(int)
        summary.insert(1, "missing", len(chunk) - summary["n"])
        summary.insert(0, "group", group)
        tables.append(summary.rename_axis("feature").reset_index())
    return pd.concat(tables, ignore_index=True)


def comparison_groups(
    frame: pd.DataFrame, features: list[str], group_by: str, group_a: str, group_b: str,
    sample_id: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Resolve independent groups before running the analysis."""
    if not all((sample_id, group_by, group_a, group_b)) or group_a == group_b:
        raise BadParam("Supply the sample and grouping columns and two distinct group labels.")
    values = numeric_columns(frame, features, group_by, sample_id)
    a, b = (values.loc[frame[group_by] == label] for label in (group_a, group_b))
    if min(len(a), len(b)) < 2:
        raise InsufficientReplicates(
            f"Need at least two independent units per group. Found {len(a)} and {len(b)}.",
            remedy="Check the group labels and sample IDs or use descriptive summaries.",
            suggested_tool="bio.table.summarize",
        )
    return a, b


def compare(
    frame: pd.DataFrame, features: list[str], group_by: str, group_a: str, group_b: str,
    sample_id: str,
) -> pd.DataFrame:
    """Independent Welch tests per feature, with BH over the testable features."""
    from scipy.stats import false_discovery_control, ttest_ind

    a, b = comparison_groups(frame, features, group_by, group_a, group_b, sample_id)
    out = pd.DataFrame({
        "group_a": group_a, "group_b": group_b, "n_a": a.count(), "n_b": b.count(),
        "mean_a": a.mean(), "mean_b": b.mean(), "mean_difference": a.mean() - b.mean(),
    })
    enough = (out.n_a >= 2) & (out.n_b >= 2)
    estimable = enough & ((a.var() + b.var()) > 0)
    if not estimable.any():
        if not enough.any():
            raise InsufficientReplicates("No feature has two observed replicates in both groups.")
        raise BadParam("No eligible feature has nonzero within-group variance.")
    out["status"] = np.where(enough, "zero variance", "insufficient replicates")
    keys = out.index[estimable]
    result = ttest_ind(a[keys], b[keys], axis=0, equal_var=False, nan_policy="omit")
    if not np.isfinite(result.pvalue).all():
        raise BadParam("Non-finite Welch test result. Check the scale of the measurements.")
    ci = result.confidence_interval(confidence_level=0.95)
    out.loc[keys, "status"] = "tested"
    out.loc[keys, "t"] = result.statistic
    out.loc[keys, "df"] = result.df
    out.loc[keys, "ci_low"] = ci.low
    out.loc[keys, "ci_high"] = ci.high
    out.loc[keys, "pvalue"] = result.pvalue
    out.loc[keys, "padj"] = false_discovery_control(result.pvalue, method="bh")
    return out.rename_axis("feature").reset_index()


def pca_matrix(
    frame: pd.DataFrame, features: list[str], sample_id: str, group_by: str, n_components: int,
) -> tuple[pd.DataFrame, list[str]]:
    """Validate PCA inputs before running a decomposition."""
    if not sample_id:
        raise BadParam("Supply a sample ID column.")
    values = numeric_columns(frame, features, group_by, sample_id)
    maximum = min(len(frame) - 1, len(features))
    if not 1 <= n_components <= maximum:
        raise BadParam(f"Choose 1 to {maximum} components (limited by features and samples − 1).")
    if values.isna().any().any():
        raise BadParam("PCA requires complete features. Handle missing values explicitly first.")
    if (values.nunique() < 2).any():
        raise BadParam("Remove constant features before PCA.")
    pcs = [f"PC{i + 1}" for i in range(n_components)]
    if group_by in pcs or sample_id in pcs:
        raise BadParam("Rename sample/group columns that conflict with output PC names.")
    return values, pcs


def pca(
    frame: pd.DataFrame, features: list[str], sample_id: str, group_by: str = "",
    n_components: int = 2, scale: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """PCA of samples by quantitative feature. Return scores, axes and variance."""
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler

    values, pcs = pca_matrix(frame, features, sample_id, group_by, n_components)
    scaler = StandardScaler(with_std=scale)
    matrix = scaler.fit_transform(values)
    model = PCA(n_components=n_components, svd_solver="full")
    scores = frame[[sample_id] + ([group_by] if group_by else [])].copy()
    scores[pcs] = model.fit_transform(matrix)
    loadings = pd.DataFrame(model.components_.T, columns=pcs)
    loadings.insert(0, "feature", features)
    loadings["center"] = scaler.mean_ + model.mean_ * (scaler.scale_ if scale else 1)
    loadings["scale"] = scaler.scale_ if scale else 1.0
    variance = pd.DataFrame({
        "component": pcs, "explained_variance": model.explained_variance_,
        "explained_variance_ratio": model.explained_variance_ratio_,
    })
    return scores, loadings, variance

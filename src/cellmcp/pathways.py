"""Local over-representation analysis with a specified tested universe.

Implements the lab's enrichr_local.py background mode. The test family is
explicit, and the full table is kept separately from any display selection.
"""

from __future__ import annotations

import hashlib
import os
from pathlib import Path

import pandas as pd
from scipy.stats import false_discovery_control, hypergeom

from .config import CONFIG
from .errors import BadParam, NotFound
from .tables import load_table


def local_file(source: str, limit_mb: int = 32) -> tuple[Path, str, str]:
    if not source or "://" in source or "\x00" in source:
        raise BadParam("Supply a local path.")
    path = CONFIG.resolve_input(source).resolve()
    if not path.is_file():
        raise NotFound(f"No file at {path}.")
    try:
        with path.open("rb") as stream:
            data = stream.read(limit_mb * 1024**2 + 1)
        if len(data) > limit_mb * 1024**2:
            raise BadParam(f"Expected a file of at most {limit_mb} MiB.")
        return path, data.decode("utf-8-sig"), hashlib.sha256(data).hexdigest()
    except (UnicodeError, OSError) as exc:
        raise BadParam("Cannot read input as UTF-8 text.") from exc


def read_symbols(project_id: str, source: str, column: str) -> tuple[set[str], dict]:
    if source.lower().endswith(".txt"):
        path, text, digest = local_file(source, 16)
        values = text.splitlines()
        meta = {"path": str(path), "sha256": digest}
    else:
        frame = load_table(project_id, source)
        if column not in frame:
            raise BadParam(f"Missing gene column {column!r}.")
        values = frame[column].dropna()
        meta = frame.attrs
    symbols = {s.strip().upper() for s in values if s.strip()}
    if not symbols or len(symbols) > 75000 or any(
        len(s) > 100 or len(s.split()) != 1 or not s.isprintable() for s in symbols
    ):
        raise BadParam("Expected 1–75,000 distinct identifiers, one per row.")
    return symbols, meta


def read_gmt(source: str) -> tuple[dict[str, set[str]], dict]:
    if not source or "://" in source or "\x00" in source:
        raise BadParam("Use a local GMT file.")
    name = source if source.lower().endswith(".gmt") else source + ".gmt"
    path = CONFIG.resolve_input(name)
    if not path.is_file() and Path(name).name == name:
        for root in (os.getenv("BIOTOOL_GMT_DIR"), os.getenv("ENRICHR_LIB_DIR"),
                     Path.home() / ".cache" / "gseapy"):
            if root:
                for candidate in (name, f"Enrichr.{name}"):
                    p = Path(root).expanduser() / candidate
                    if p.is_file():
                        return read_gmt(str(p.resolve()))
    if not path.is_file():
        raise NotFound(f"Missing local library {name!r}.",
                       remedy="Pass a local .gmt file or set BIOTOOL_GMT_DIR. No download is attempted.")
    resolved, text, digest = local_file(str(path.resolve()))
    library = {}
    for number, line in enumerate(text.splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        term = fields[0].strip()
        genes = {v.split(",")[0].strip().upper() for v in fields[2:]} - {""}
        if not term or not genes or term in library:
            raise BadParam(f"Invalid or duplicate GMT term on line {number}.")
        library[term] = genes
    if not library:
        raise BadParam("The GMT file contains no gene sets.")
    return library, {"path": str(resolved), "sha256": digest}


def validate(query: set[str], background: set[str]) -> None:
    if outside := query - background:
        raise BadParam(f"{len(outside)} query genes fall outside the supplied background.",
                       remedy="Provide all tested genes with matching identifiers.")
    if not query or len(query) >= len(background):
        raise BadParam("The query must be a nonempty proper subset of all tested genes.")


def overrepresentation(query: set[str], background: set[str], library: dict[str, set[str]],
                       lab_filter: bool = True) -> pd.DataFrame:
    """One-sided hypergeometric test, BH within this query and library."""
    validate(query, background)
    rows = []
    for term, genes in library.items():
        shared = genes & query
        size = len(genes & background)
        if not shared or (lab_filter and (not 10 <= size <= 500 or len(shared) < 3)):
            continue
        rows.append((term, len(shared), size, ";".join(sorted(shared))))
    df = pd.DataFrame(rows, columns=["term", "hits", "term_size", "genes"])
    n, k = len(background), len(query)
    df["n_query"] = k
    df["n_background"] = n
    df["fold_enrichment"] = (df.hits / k) / (df.term_size / n)
    df["pvalue"] = hypergeom.sf(df.hits.to_numpy(dtype=int) - 1, n,
                                 df.term_size.to_numpy(dtype=int), k)
    df["padj"] = false_discovery_control(df.pvalue.to_numpy(), method="bh") if rows else []
    return df.sort_values(["padj", "pvalue", "term"], ignore_index=True)


def reproduce(inputs: dict, gene_column: str, background_column: str, lab_filter: bool):
    query, q = read_symbols("", inputs["query"]["path"], gene_column)
    background, bg = read_symbols("", inputs["background"]["path"], background_column)
    terms, gmt = read_gmt(inputs["library"]["path"])
    if inputs != {"query": q, "background": bg, "library": gmt}:
        raise ValueError("One or more enrichment inputs changed since analysis.")
    return overrepresentation(query, background, terms, lab_filter)

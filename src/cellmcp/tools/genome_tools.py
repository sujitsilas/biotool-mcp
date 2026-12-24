"""Read-only alignment QC and interval counts with the local HTS command-line tools."""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import shutil
import subprocess
import tempfile
import zlib
from pathlib import Path
from typing import BinaryIO

import pandas as pd

from ..config import CONFIG
from ..errors import BadParam, DependencyMissing, NotFound, RuntimeUnavailable
from ..memory import store
from ._base import Ctx, tool

_MAX_BED_BYTES = 32 * 1024**2
_MAX_INTERVALS = 1_000_000


def _path(source: str, suffix: str) -> Path:
    if not source or "://" in source or "\x00" in source:
        raise BadParam(f"Provide a local {suffix} path.")
    try:
        path = CONFIG.resolve_input(source).resolve()
        if not path.is_file():
            raise NotFound(f"File not found: {path}.", remedy="Check the path and --data-dir.")
    except (OSError, RuntimeError) as exc:
        raise BadParam(f"Cannot resolve {source!r}: {exc}") from exc
    if path.suffix.lower() != suffix:
        raise BadParam(f"Expected an uncompressed {suffix} file." if suffix == ".bed"
                       else "Expected a .bam file. SAM and CRAM are unsupported.")
    return path


def _binary(name: str) -> str:
    executable = shutil.which(name)
    if executable is None:
        raise DependencyMissing(
            f"{name} is unavailable on PATH.",
            remedy=f"Install the official {name} distribution and restart the server.",
        )
    return executable


def _run(executable: str, *args: str, stdin: BinaryIO | None = None) -> bytes:
    name = Path(executable).name
    try:
        run = subprocess.run(
            [executable, *args], check=False, timeout=300,
            stdin=stdin if stdin is not None else subprocess.DEVNULL,
            capture_output=True,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise RuntimeUnavailable(f"{name} failed to start or timed out: {exc}") from exc
    if run.returncode:
        raise BadParam(
            f"{name} exited with status {run.returncode}.",
            remedy="Check the file integrity, format and installed tool version.",
            details={"diagnostic": run.stderr.decode(errors="replace")[:350]},
        )
    if name == "samtools" and b"truncated" in run.stderr.lower():
        raise BadParam("samtools reports a possibly truncated BAM. Check the file before analysis.")
    return run.stdout


def _version(executable: str) -> str:
    lines = _run(executable, "--version").decode(errors="replace").splitlines()
    if not lines:
        raise RuntimeUnavailable(f"No version reported by {Path(executable).name}.")
    return lines[0]


def _check_bam(handle: BinaryIO) -> None:
    # Validate decompressed BAM magic before HTSlib gets to auto-detect input.
    # In particular, never hand it a disguised CRAM that might fetch a reference.
    with gzip.GzipFile(fileobj=handle) as stream:
        if stream.read(4) != b"BAM\x01":
            raise BadParam("File does not contain a BAM header.")
    handle.seek(0)


def flagstat_counts(source: str, *, dry_run: bool = False) -> tuple[pd.DataFrame, dict]:
    """Return all samtools flagstat metrics and source provenance."""
    path = _path(source, ".bam")
    executable = _binary("samtools")
    info = {"source": str(path)}
    try:
        with path.open("rb") as handle:
            _check_bam(handle)
            if dry_run:
                return pd.DataFrame(), info
            info["sha256"] = hashlib.file_digest(handle, "sha256").hexdigest()
            handle.seek(0)
            data = _run(executable, "flagstat", "-O", "json", "-", stdin=handle)
    except (OSError, EOFError, zlib.error) as exc:
        raise BadParam(f"Invalid or unreadable BAM: {exc}") from exc
    try:
        report = json.loads(data)
        counts = pd.DataFrame({
            "qc_passed": report["QC-passed reads"], "qc_failed": report["QC-failed reads"],
        })
        if not {"total", "mapped"}.issubset(counts.index):
            raise ValueError("missing alignment totals")
    except (KeyError, TypeError, ValueError) as exc:
        raise RuntimeUnavailable("Expected samtools flagstat JSON with alignment totals.") from exc
    info["version"] = _version(executable)
    return counts.rename_axis("metric").reset_index(), info


@tool("bio.genome.flagstat", category="genome")
def flagstat(
    source: str, project_id: str = "", dry_run: bool = False, seed: int = 0, *, ctx: Ctx,
) -> None:
    """Summarize a local BAM using samtools flagstat, split by QC pass/fail.

    Counts are alignment records, including secondary and supplementary records.
    Percentages appear in rows ending in %. Requires samtools with JSON support.

    Args:
        source: Local .bam file. SAM and CRAM are unsupported.
        project_id: Defaults to the active project.
        dry_run: Check samtools availability and BAM magic without scanning all reads.
        seed: Unused.
    """
    frame, info = flagstat_counts(source, dry_run=dry_run)
    ctx.inputs = info
    if dry_run:
        ctx.summary = {"format": "BAM", "command": "samtools flagstat -O json -"}
        return
    totals = frame.set_index("metric").loc["total"]
    mapped = frame.set_index("metric").loc["mapped"]
    ctx.summary = {"records": int(totals.sum()), "mapped": int(mapped.sum()),
                   "qc_passed": int(totals.qc_passed), "qc_failed": int(totals.qc_failed)}
    _finish(ctx, frame, "flagstat", "Alignment counts and percentages by QC flag",
            f"flagstat_counts({info['source']!r})")


def _bed(path: Path) -> tuple[bytes, int, str]:
    """Parse strict, zero-based, half-open BED3. Pass only normalized rows onward."""
    try:
        with path.open("rb") as handle:
            data = handle.read(_MAX_BED_BYTES + 1)
        if len(data) > _MAX_BED_BYTES:
            raise BadParam("BED3 file exceeds the 32 MiB limit. Select a subset.")
        normalized = io.BytesIO()
        count = 0
        for line_no, raw in enumerate(io.BytesIO(data), start=1):
            row = raw.decode("utf-8").rstrip("\r\n")
            if not row or row.startswith("#"):
                continue
            fields = row.split("\t")
            if len(fields) != 3:
                raise BadParam(f"Expected three tab-separated BED fields on line {line_no}.")
            chrom, start, end = fields
            if (not chrom or not chrom.isprintable() or any(c.isspace() for c in chrom)
                    or not (start.isascii() and start.isdecimal() and end.isascii() and end.isdecimal())
                    or max(len(start), len(end)) > 19 or not 0 <= int(start) < int(end) < 2**63):
                raise BadParam(f"Invalid BED3 line {line_no}. Require chrom, 0 ≤ start < end.")
            count += 1
            if count > _MAX_INTERVALS:
                raise BadParam("BED3 exceeds one million intervals. Select a subset.")
            normalized.write(f"{chrom}\t{int(start)}\t{int(end)}\n".encode())
    except (UnicodeError, OSError) as exc:
        raise BadParam(f"Unreadable UTF-8 BED3 file: {exc}") from exc
    if not count:
        raise BadParam("BED3 file contains no intervals.")
    return normalized.getvalue(), count, hashlib.sha256(data).hexdigest()


def intersect_counts(a: str, b: str, *, dry_run: bool = False) -> tuple[pd.DataFrame, dict]:
    """Count how many records from B overlap each A interval by at least one base."""
    path_a, path_b = _path(a, ".bed"), _path(b, ".bed")
    executable = _binary("bedtools")
    rows_a, n_a, digest_a = _bed(path_a)
    rows_b, n_b, digest_b = _bed(path_b)
    info = {"a": str(path_a), "b": str(path_b), "sha256_a": digest_a, "sha256_b": digest_b,
            "n_a": n_a, "n_b": n_b}
    if dry_run:
        return pd.DataFrame(), info
    # Fixed paths prevent bedtools' own wildcard processing from expanding a
    # user-supplied filename. Only validated bytes reach the native parser.
    with tempfile.TemporaryDirectory() as tmp:
        left, right = Path(tmp) / "a.bed", Path(tmp) / "b.bed"
        left.write_bytes(rows_a)
        right.write_bytes(rows_b)
        data = _run(executable, "intersect", "-a", str(left), "-b", str(right), "-c")
    counts = pd.read_csv(io.BytesIO(data), sep="\t", header=None, keep_default_na=False,
                         names=["chrom", "start", "end", "overlap_count"], dtype={"chrom": "string"})
    if len(counts) != n_a:
        raise RuntimeUnavailable("bedtools returned a different number of records than input A.")
    info["version"] = _version(executable)
    return counts, info


@tool("bio.genome.intersect", category="genome")
def intersect(
    a: str, b: str, project_id: str = "", dry_run: bool = False, seed: int = 0, *, ctx: Ctx,
) -> None:
    """Count overlapping B intervals per A interval with bedtools intersect -c.

    Use tab-separated, uncompressed BED3 with zero-based, half-open coordinates,
    up to 32 MiB and one million rows per file. Each overlapping B record counts
    once per A, including duplicate records. Matching is unstranded.

    Args:
        a: Local .bed path with query intervals.
        b: Local .bed path with reference intervals in the same coordinate system.
        project_id: Defaults to the active project.
        dry_run: Validate files and bedtools availability without running intersect.
        seed: Unused.
    """
    frame, info = intersect_counts(a, b, dry_run=dry_run)
    ctx.inputs = info
    ctx.summary = {"n_a": info["n_a"], "n_b": info["n_b"]}
    ctx.warn("Verify the assembly and chromosome names match across files. BED3 lacks assembly metadata.")
    if dry_run:
        return
    ctx.summary.update(with_overlap=int((frame.overlap_count > 0).sum()),
                       total_overlaps=int(frame.overlap_count.sum()))
    _finish(ctx, frame, "intersect", "Overlapping B interval count per A interval",
            f"intersect_counts({info['a']!r}, {info['b']!r})")


def _finish(ctx: Ctx, frame: pd.DataFrame, name: str, caption: str, operation: str) -> None:
    aid = store.new_id("art", 16)
    path = ctx.tabledir() / f"{name}_{aid}.csv"
    frame.to_csv(path, mode="x", index=False)
    ctx.summary["table"] = ctx.add_artifact("table", path, caption, ctx.inputs, artifact_id=aid)
    ctx.summary["version"] = ctx.inputs["version"]
    ctx.code = (
        "from cellmcp.tools import genome_tools\n"
        f"result, provenance = genome_tools.{operation}\n"
        f"if provenance != {ctx.inputs!r}:\n"
        "    raise ValueError('Input file or executable version changed since analysis')\n"
        "result\n"
    )
    ctx.suggest("bio.table.inspect", "cell.export.notebook")

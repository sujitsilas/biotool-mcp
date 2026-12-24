"""Tiny synthetic local inputs validate BED coordinates and alignment flag counts."""

from __future__ import annotations

import gzip
import json
import shutil
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from cellmcp.memory import store
from cellmcp.tools import genome_tools as genome

needs_bedtools = pytest.mark.skipif(not shutil.which("bedtools"), reason="bedtools unavailable")
needs_samtools = pytest.mark.skipif(not shutil.which("samtools"), reason="samtools unavailable")


def _result(project, call):
    assert call["ok"], call
    summary = call["summary"]
    row = store.get_artifact(project, summary["table"])
    path = Path(row["path"])
    sidecar = json.loads(path.with_suffix(".json").read_text())
    assert sidecar["params"]["version"] == summary["version"]
    namespace = {}
    exec(call["code"], namespace)
    result = pd.read_csv(path)
    pd.testing.assert_frame_equal(result, namespace["result"], check_dtype=False)
    return result


@needs_bedtools
def test_intersect_counts_respect_half_open_intervals_and_duplicates(project, tmp_path):
    a, b = tmp_path / "a *.bed", tmp_path / "b ; 2.bed"
    a.write_text("# query\nchr1\t0\t10\nchr1\t10\t20\nchr2\t10\t20\n")
    b.write_text("chr1\t10\t11\nchr1\t9\t13\nchr1\t9\t13\n")
    before = (a.read_bytes(), b.read_bytes())
    dry = genome.intersect(str(a), str(b), dry_run=True)
    assert dry["ok"] and not dry["artifacts"] and not dry["code"]
    call = genome.intersect(str(a), str(b))
    result = _result(project, call)
    assert result["overlap_count"].tolist() == [2, 3, 0]
    assert call["summary"]["total_overlaps"] == 5
    assert call["summary"]["with_overlap"] == 2
    assert call["summary"]["version"].startswith("bedtools ")
    assert (a.read_bytes(), b.read_bytes()) == before


@needs_bedtools
@pytest.mark.parametrize("row", [
    "chr1\t-1\t10", "chr2\t10\t10", "chr1\t10\t2", "chr1 1 2", "chr1\t1\t2\tD",
    "chr1\t2.4\t3", "# only comments", "chr1\x00\t1\t2",
])
def test_invalid_intervals_do_not_reach_bedtools(project, tmp_path, row, monkeypatch):
    a = tmp_path / "a.bed"
    a.write_text(row + "\n")
    monkeypatch.setattr(genome, "_run", lambda *_: pytest.fail("unexpected bedtools call"))
    result = genome.intersect(str(a), str(a))
    assert result["error"]["code"] == "BAD_PARAM", result


@needs_samtools
def test_flagstat_counts_all_alignment_records(project, tmp_path):
    bam = tmp_path / "input.bam"
    sam = (
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n"
        "read1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
        "read2\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n"
        "read3\t512\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
    )
    subprocess.run(["samtools", "view", "-b", "-o", str(bam), "-"], input=sam.encode(), check=True)
    before = bam.read_bytes()
    dry = genome.flagstat(str(bam), dry_run=True)
    assert dry["ok"] and not dry["artifacts"] and not dry["code"]
    call = genome.flagstat(str(bam))
    result = _result(project, call).set_index("metric")
    assert result.loc["mapped %", "qc_passed"] == 50
    assert result.loc["mapped", "qc_failed"] == 1
    summary = call["summary"]
    assert (summary["records"], summary["mapped"], summary["qc_failed"]) == (3, 2, 1)
    assert summary["version"].startswith("samtools ")
    assert bam.read_bytes() == before


@needs_samtools
def test_rejects_cram_and_disguised_cram_before_running_samtools(project, tmp_path, monkeypatch):
    monkeypatch.setattr(genome, "_run", lambda *a, **kw: pytest.fail("unexpected samtools call"))
    for name, data in [("input.cram", b"CRAM"), ("fake.bam", b"CRAM"),
                       ("wrapped.bam", gzip.compress(b"CRAM"))]:
        path = tmp_path / name
        path.write_bytes(data)
        call = genome.flagstat(str(path))
        assert call["error"]["code"] == "BAD_PARAM", call
    assert genome.flagstat("https://example.invalid/file.bam")["error"]["code"] == "BAD_PARAM"


def test_missing_dependencies_are_typed_errors(project, tmp_path, monkeypatch):
    monkeypatch.setattr(genome.shutil, "which", lambda _: None)
    a = tmp_path / "a.bed"
    a.write_text("chr1\t0\t1\n")
    bam = tmp_path / "a.bam"
    bam.write_bytes(b"")
    for call in (genome.intersect(str(a), str(a)), genome.flagstat(str(bam))):
        assert call["error"]["code"] == "DEPENDENCY_MISSING"
        assert not call["artifacts"]

"""General profile, local provenance, metadata and offline enrichment regressions."""

from __future__ import annotations

import asyncio
import json
import runpy
import zipfile
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pytest
import tifffile
from scipy.stats import fisher_exact

from cellmcp import registry
from cellmcp.config import CONFIG, Config
from cellmcp.memory import store
from cellmcp.returns import ToolResult, enforce_budget
from cellmcp.server import build_server
from cellmcp.tools import (
    abundance_tools,
    data_tools,
    enrich_tools,
    export_tools,
    help_tools,
    memory_tools,
    pathway_tools,
    table_tools,
)

ROOT = Path(__file__).resolve().parents[1]


def test_stdio_demo_and_notebook(tmp_path):
    run = runpy.run_path(str(ROOT / "examples/demo.py"))["run"]
    r = asyncio.run(run(tmp_path))
    assert r["server"] == "biotool-mcp"
    assert r["samples"] == 12 and r["comparisons"] == 3 and r["references"] == ["32015543"]
    with zipfile.ZipFile(r["bundle"]) as archive:
        assert archive.testzip() is None
        for suffix in (".bib", ".nbib", ".png", ".svg", ".pdf", ".ipynb", ".py"):
            assert any(n.endswith(suffix) for n in archive.namelist())
    ns = {}
    for cell in json.loads(Path(r["notebook"]).read_text())["cells"]:
        if cell["cell_type"] == "code":
            exec("".join(cell["source"]), ns)
    assert ns["scores"].shape == (12, 4)


def test_profiles(monkeypatch, project):
    monkeypatch.setattr(CONFIG, "profile", "general")
    monkeypatch.delenv("BIOTOOL_PROFILE", raising=False)
    monkeypatch.delenv("CELLMCP_PROFILE", raising=False)
    assert Config().profile == "general"
    tools = []
    for profile in ("general", "core", "full"):
        app = build_server(profile)
        live = {t.name for t in asyncio.run(app.list_tools())}
        tools.append(live)
        assert len(live) == help_tools.list_tools()["summary"]["n_tools_total"]
        workflow = help_tools.workflow()["summary"]
        assert {s["tool"] for s in workflow["next_steps"]} <= live
        assert set(workflow["sops"]) == {p.name for p in asyncio.run(app.list_prompts())}
    general, core, full = tools
    assert general < core < full
    assert {"bio.figure.plot", "bio.cite.export", "bio.genome.intersect", "bio.context.search"} <= general
    assert not any("exec_" in n or "custom" in n or n.startswith("cell.io.") for n in general)
    assert len(general) <= 32


def test_project_and_artifact_isolation(project, tmp_path):
    source = ROOT / "examples/measurements.csv"
    artifact = table_tools.inspect(str(source))["summary"]["inventory"]
    assert memory_tools.open_project(name="second", organism="Arabidopsis thaliana")["ok"]
    assert table_tools.inspect(artifact)["error"]["code"] == "INVALID_HANDLE"
    assert not memory_tools.open_project("test", project_id="../outside")["ok"]
    assert not memory_tools.open_project("bad", organism="line\ncode")["ok"]
    target = tmp_path / "existing.ipynb"
    target.write_text("original")
    assert not export_tools.notebook(path=str(target))["ok"]
    assert target.read_text() == "original"
    out = export_tools.notebook(fmt="both", path=str(tmp_path / "review.Rmd"))
    assert {Path(f).suffix for f in out["summary"]["files"]} == {".ipynb", ".Rmd"}


def test_dry_run_not_reported_and_precision(project):
    from cellmcp.tools.figure_tools import plot

    path = str(ROOT / "examples/measurements.csv")
    assert plot(path, "activity", "signal", padj_threshold=0.0499983, dry_run=True)["ok"]
    assert json.loads(store.get_steps(project)[-1]["params_json"])["padj_threshold"] == 0.0499983
    text = export_tools.methods_paragraph()["summary"]["text"]
    assert "scatter" not in text and "scanpy" not in text
    result = enforce_budget({"ok": True, "artifacts": [
        {"kind": "text", "id": str(i), "path": "x" * 500} for i in range(20)
    ]}, project_id=project, step_id=123)
    assert ToolResult.model_validate(result).truncated
    assert len(json.dumps(result).encode()) <= CONFIG.max_return_bytes


def test_metadata(project, tmp_path):
    p = tmp_path / "a.h5ad"
    with h5py.File(p, "w") as h:
        h.create_group("X").attrs["shape"] = [24, 300]
        h.create_group("obs").create_dataset("group", data=[1])
        h["matrix"] = h5py.ExternalLink("outside.h5", "X")
    info = data_tools.inspect(str(p))["summary"]
    assert info["X_shape"] == [24, 300] and info["obs"] == ["group"]
    assert "matrix_shape" not in info
    tif = tmp_path / "pixels.tif"
    tifffile.imwrite(tif, np.zeros((4, 9), dtype=np.uint8))
    assert data_tools.inspect(str(tif))["summary"]["shape"] == [4, 9]
    assert not data_tools.inspect("https://example.org/remote.h5")["ok"]


@pytest.fixture()
def sets(tmp_path):
    selected = tmp_path / "selected.txt"
    background = tmp_path / "all.tsv"
    library = tmp_path / "terms.gmt"
    genes = [f"G{i}" for i in range(40)]
    selected.write_text("g0\nG0\nG1\nG2\nG3\n")
    background.write_text("gene\n" + "\n".join(genes))
    library.write_text("first\tna\t" + "\t".join(genes[:10]) +
                       "\nsecond\tna\t" + "\t".join(genes[1:12]) + "\nsmall\tna\tG2\n")
    return selected, background, library


def test_ora_matches_fisher_and_bh(project, sets):
    selected, background, library = sets
    args = [str(p) for p in sets]
    preview = pathway_tools.ora(*args, dry_run=True)
    assert preview["ok"] and not preview["artifacts"]
    out = pathway_tools.ora(*args)
    assert out["ok"] and out["summary"]["terms_tested"] == 2
    ns = {}
    exec(out["code"], ns)
    df = ns["enrichment"]
    p = fisher_exact([[4, 0], [6, 30]], alternative="greater").pvalue
    assert df.iloc[0].pvalue == pytest.approx(p)
    assert df.iloc[0].padj == pytest.approx(2 * p)
    assert df.iloc[0].fold_enrichment == pytest.approx(4)
    assert pathway_tools.ora(*args, lab_filter=False)["summary"]["terms_tested"] == 3
    selected.write_text("outside")
    assert pathway_tools.ora(*args)["error"]["code"] == "BAD_PARAM"


def test_singlecell_ora_is_local_and_uses_de_background(project, sets):
    _, bg, gmt = sets
    df = pd.read_csv(bg, sep="\t")
    df["padj"] = [0.01] * 4 + [0.6] * 36
    df["lfc"] = 1.0
    path = bg.with_suffix(".csv")
    df.to_csv(path, index=False)
    store.record_run(project, "de_test", "de", "", {"contrast": ["A", "B"]},
                     {"tables": {"population": str(path)}})
    result = enrich_tools.ora("de_test", "population", library=str(gmt), organism="human")
    assert result["ok"] and result["summary"]["background_size"] == 40
    assert result["summary"]["top_terms"][0]["Count"] == 4
    assert len(result["artifacts"]) == 2


def test_cache_and_multigroup_abundance(loaded):
    pid, ds = loaded
    result = abundance_tools.milo_py(ds, "true_celltype", "Timepoint", ["A", "B"], dry_run=True)
    assert result["error"]["code"] == "BAD_PARAM"
    second = store.create_project("new", "mouse")
    obj = registry.load(pid, ds, copy=True)
    obj.obs["only_here"] = 1
    registry.cache_put(second, ds, obj)
    assert "only_here" not in registry.load(pid, ds).obs

"""End-to-end contracts for a small context and an offline, tool-calling client."""

from __future__ import annotations

import asyncio
import json
import re
import runpy
import subprocess
import sys
import zipfile
from pathlib import Path

import pandas as pd
import pytest

from cellmcp.config import CONFIG
from cellmcp.memory import store
from cellmcp.server import build_server
from cellmcp.tools import _base

ROOT = Path(__file__).resolve().parents[1]
EXPECTED = {"open_project", "inspect_data", "summarize_table", "compare_groups", "pca",
            "plot", "volcano_enrichment", "kmeans_heatmap", "split_umap", "enrich",
            "cite", "export_project"}


@pytest.fixture
def app(monkeypatch, tmp_path):
    monkeypatch.setattr(CONFIG, "project_root", tmp_path)
    monkeypatch.setattr(CONFIG, "profile", "compact")
    monkeypatch.setattr(CONFIG, "offline", True)
    monkeypatch.setattr(_base, "_ACTIVE_PROJECT", None)
    yield build_server()
    store.close_all()


def call(app, name, /, **args):
    response = asyncio.run(app.call_tool(name, args))
    assert not response.is_error, response.content[0].text[:500]
    result = json.loads(response.content[0].text)
    assert len(json.dumps(result, ensure_ascii=False).encode()) <= CONFIG.max_return_bytes
    assert set(result.get("next_suggested_tools", [])) <= EXPECTED - {name}
    assert "code" not in result
    return result


def test_compact_context_budget(app):
    tools = asyncio.run(app.list_tools())
    assert {t.name for t in tools} == EXPECTED
    assert len(tools) <= 12
    menu = [{"name": t.name, "description": t.description, "parameters": t.input_schema}
            for t in tools]
    assert len(json.dumps(menu, separators=(",", ":")).encode()) < 9000
    for t in tools:
        assert re.fullmatch(r"[a-z_]+", t.name)
        assert 20 < len(t.description) < 200
        assert "dry_run" in t.input_schema["properties"]
        assert "project_id" not in t.input_schema["properties"]
        if t.name in {"volcano_enrichment", "split_umap", "kmeans_heatmap"}:
            assert len(t.input_schema["required"]) <= 3
        if t.name == "cite":
            assert t.input_schema["required"] == ["source"]
    assert [p.name for p in asyncio.run(app.list_prompts())] == ["figure_guide"]


def test_recovery_resume_and_table_chain(app, tmp_path):
    source = str(ROOT / "examples/measurements.csv")
    error = call(app, "inspect_data", source=source)["error"]
    assert error["suggested_tool"] == "open_project" and "cell." not in str(error)
    assert call(app, "open_project", name="test", dry_run=True)["summary"]["would_create"]
    assert _base.get_active_project() is None
    project = call(app, "open_project", name="test")["summary"]
    assert project["organism"] == "unspecified" and "briefing" not in project
    info = call(app, "inspect_data", source=source, details=True)
    assert info["summary"]["n_rows"] == 12
    fields = dict(source=source, features=["activity", "signal"], group_by="condition")
    assert call(app, "summarize_table", **fields)["summary"]["n_groups"] == 2
    test = call(app, "compare_groups", **fields, sample_id="sample",
                group_a="treated", group_b="control")["summary"]
    assert test["n_tested"] == 2
    preview = call(app, "plot", **test["plot_hint"], dry_run=True)["summary"]
    assert not preview["includes_enrichment"]
    assert "volcano_enrichment" in preview["enrichment_hint"]
    pca = call(app, "pca", **fields, sample_id="sample")["summary"]
    assert Path(pca["files"][pca["scores"]]).is_file()
    assert call(app, "plot", source=pca["scores"], x="PC1", y="PC2", group="condition")["ok"]
    resumed = call(app, "open_project", name="test")["summary"]
    assert resumed["resumed"] and pca["scores"] in resumed["recent_tables"]
    assert call(app, "inspect_data", source=pca["scores"])["summary"]["n_rows"] == 12
    assert call(app, "export_project", kind="bundle", dry_run=True)["ok"]
    assert not list(tmp_path.rglob("*.zip"))
    assert not call(app, "open_project", name="bad\nname")["ok"]


def test_inspection_routes_and_offline_enrichment(app, tmp_path):
    call(app, "open_project", name="demo")
    table = tmp_path / "results.csv"
    table.write_text("gene,avg_log2FC,p_val_adj\nA,1,0.001\n")
    hint = call(app, "inspect_data", source=str(table))
    assert hint["next_suggested_tools"][0] == "volcano_enrichment"
    assert hint["summary"]["column_hint"] == {"gene": "gene", "effect": "avg_log2FC", "padj": "p_val_adj"}
    make = runpy.run_path(str(ROOT / "examples/figure_demo.py"))["inputs"]
    paths = make(tmp_path)
    for key, tool in (("means", "kmeans_heatmap"), ("cells", "split_umap")):
        assert call(app, "inspect_data", source=paths[key])["next_suggested_tools"][0] == tool
    result = call(app, "enrich", query=paths["means"], background=paths["de"], library=paths["sets"])
    assert result["summary"]["terms_tested"] == 8
    assert result["next_suggested_tools"] == ["cite", "export_project"]
    other = call(app, "open_project", name="another")["summary"]
    assert not other["resumed"]
    assert call(app, "inspect_data", source=result["summary"]["table"])["error"]["code"] == "INVALID_HANDLE"


def test_online_compact_still_requires_consent(app, monkeypatch):
    monkeypatch.setattr(CONFIG, "offline", False)
    online = build_server()
    assert {t.name for t in asyncio.run(online.list_tools())} == EXPECTED | {"search_pubmed"}
    call(online, "open_project", name="test")
    assert not call(online, "search_pubmed", query="example")["ok"]
    assert call(online, "search_pubmed", query="example", allow_network=True, dry_run=True)["ok"]
    assert call(online, "cite", source="methods", dry_run=True)["summary"]["titles"]


def test_stdio_panel_replay(tmp_path):
    run = runpy.run_path(str(ROOT / "examples/figure_demo.py"))["run"]
    result = asyncio.run(run(tmp_path))
    assert result["tools"] == len(EXPECTED)
    assert result["volcano"]["n_background"] == 1500 and result["volcano"]["terms_shown"] == 8
    assert result["heatmap"]["k"] == 4 and result["heatmap"]["module_sizes"] == [30] * 4
    assert result["umap"]["plotted"] == 1188
    assert result["references"] == ["32015543"]
    methods = Path(result["methods"]).read_text()
    assert all(key in methods for key in ("4 clusters", "Treated relative to Control", "UMAP"))
    source = pd.read_csv(result["inputs"]["cells"])
    plotted = pd.read_csv(Path(result["umap"]["directory"]) / "points.csv")
    assert (source[["UMAP1", "UMAP2"]].values == plotted[["x", "y"]].values).all()
    namespace = {}
    for cell in json.loads(Path(result["notebook"]).read_text())["cells"]:
        if cell["cell_type"] == "code":
            exec("".join(cell["source"]), namespace)
    with zipfile.ZipFile(result["bundle"]) as archive:
        assert archive.testzip() is None
        assert not json.loads(archive.read("manifest.json"))["missing"]
        # Redraw from the extracted archive, with no BioTool import or project paths.
        for name in archive.namelist():
            if name.startswith("figures/"):
                archive.extract(name, tmp_path / "unpacked")
    scripts = list((tmp_path / "unpacked").rglob("redraw.py"))
    assert len(scripts) == 3
    for script in scripts:
        subprocess.run([sys.executable, "-I", str(script)], check=True, timeout=60)
        for fmt in ("png", "svg", "pdf"):
            original, = script.parent.glob(f"*.{fmt}")
            assert next(script.parent.glob(f"redraw_*/{original.name}")).stat().st_size > 1000


def test_wide_h5ad_details_and_paging(app, tmp_path):
    import h5py

    path = tmp_path / "example.H5AD"
    with h5py.File(path, "w") as f:
        obs = f.create_group("obs")
        for i in range(56):
            obs.create_dataset(f"attr_{i:02}", shape=(3,), dtype="i4")
        f.create_dataset("obsm/X_umap", shape=(3, 2), dtype="f4")
    call(app, "open_project", name="metadata")
    first = call(app, "inspect_data", source=str(path), details=True)
    assert first["next_suggested_tools"] == ["split_umap"]
    assert first["summary"]["obs_count"] == 56 and first["summary"]["has_umap"]
    offset = first["summary"]["next_obs_offset"]
    last = call(app, "inspect_data", source=str(path), obs_offset=offset)["summary"]
    assert first["summary"]["obs"] + last["obs"] == [f"attr_{i:02}" for i in range(56)]
    assert "next_obs_offset" not in last
    bad = call(app, "inspect_data", source=str(ROOT / "examples/measurements.csv"),
               details=True, obs_offset=2)
    assert bad["error"]["code"] == "BAD_PARAM"

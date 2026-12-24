"""Synthetic modules with known membership and optional matched local gene sets."""

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cellmcp.memory import store
from cellmcp.tools.heatmap_tools import _cluster, kmeans_heatmap


@pytest.fixture
def means(project, tmp_path):
    rng = np.random.default_rng(47)
    patterns = np.array([[5, 1, 1, 1], [1, 5, 1, 1], [1, 1, 5, 1]])
    values = np.repeat(patterns, 12, axis=0) + rng.normal(0, 0.07, (36, 4))
    frame = pd.DataFrame(values, columns=["Early", "Middle", "Late", "Baseline"])
    frame.insert(0, "symbol", [f"Gene{i:02d}" for i in range(len(frame))])
    frame.loc[len(frame)] = ["Constant", 1, 1, 1, 1]
    path = tmp_path / "means.tsv"
    frame.to_csv(path, sep="\t", index=False)
    store.set_output_dir(project, str(tmp_path))
    store.record_artifact(project, "art_means", None, "table", str(path), "means", {})
    return frame


def test_automatic_modules_and_portable_redraw(project, means, tmp_path):
    request = dict(source="art_means", gene="symbol", must_label=["Gene11"],
                   project_id=project, seed=10)
    dry = kmeans_heatmap(**request, dry_run=True)
    assert dry["ok"] and not dry["artifacts"]
    assert not (tmp_path / "figures").exists()
    result = kmeans_heatmap(**request)
    assert result["ok"], result
    summary = result["summary"]
    assert summary["genes"] == 36 and summary["excluded"] == 1
    assert summary["k"] == 3 and summary["module_sizes"] == [12, 12, 12]
    assert summary["k_selection"] == "silhouette"
    assert summary["silhouette"] > 0.9
    directory = Path(summary["directory"])
    modules = pd.read_csv(directory / "membership.csv").set_index("gene")
    assert modules.loc["Gene11", "shown"]
    assert modules.sort_index().module.tolist() == np.repeat([1, 2, 3], 12).tolist()
    z = pd.read_csv(directory / "z_scores.csv").set_index("symbol")
    assert z.index.tolist() == modules.index.tolist()
    original = means.set_index("symbol").loc[z.index]
    expected = original.sub(original.mean(axis=1), axis=0).div(original.std(axis=1), axis=0)
    np.testing.assert_allclose(z, expected)
    scores = pd.read_csv(directory / "k_scores.csv")
    assert scores.k.tolist() == list(range(3, 11))
    assert scores.loc[scores.selected, "k"].tolist() == [3]
    rerun, _ = _cluster(expected.sort_index(), 3, 36, 10)
    assert rerun.gene.tolist() == modules.index.tolist()
    assert all(Path(p).is_file() for p in summary["paths"].values())
    subprocess.run([sys.executable, "-I", summary["paths"]["script"]], check=True,
                   timeout=45, cwd=tmp_path)
    assert len(list(directory.glob("redraw_*/kmeans_heatmap.pdf"))) == 1


def test_fixed_modules_and_local_enrichment(project, means, tmp_path):
    library, universe = tmp_path / "sets.gmt", tmp_path / "all.txt"
    genes = means.symbol.iloc[:12].str.upper().tolist()
    library.write_text("Primary\tdesc\t" + "\t".join(genes) + "\n"
                       "Repeated\tdesc\t" + "\t".join(genes[:-1]) + "\n")
    universe.write_text("\n".join([*means.symbol, *(f"other{i}" for i in range(160))]))
    result = kmeans_heatmap(str(tmp_path / "means.tsv"), gene="symbol", k=3,
                            library=str(library), background=str(universe), project_id=project)
    assert result["ok"], result
    summary = result["summary"]
    assert summary["k_selection"] == "fixed" and summary["k"] == 3
    assert summary["shown_terms"] == 1
    table = pd.read_csv(Path(summary["directory"]) / "enrichment.csv")
    assert table.module.tolist() == [1, 1]
    assert table.shown.tolist() == [True, False]
    assert table.n_background.tolist() == [197, 197]
    assert table.padj.max() < 0.05
    assert "Primary" in Path(summary["paths"]["svg"]).read_text()


@pytest.mark.parametrize("options", [
    {"columns": ["Early"]}, {"columns": ["Early", "Early"]}, {"columns": ["Late", "bad"]},
    {"must_label": ["Constant"]}, {"must_label": ["absent"]}, {"k": 1}, {"k": 11},
    {"library": "library.gmt"}, {"background": "all.txt"},
])
def test_invalid_arguments(project, means, options):
    result = kmeans_heatmap("art_means", gene="symbol", project_id=project, **options)
    assert not result["ok"] and result["error"]["code"] == "BAD_PARAM", result
    assert not result["artifacts"]


@pytest.mark.parametrize("rows", [
    "A,1,2\nA,2,1\n", "A,1,2\nB,2,NA\n", "A,1,2\nB,3,4\n", "A,1,1\nB,2,2\n",
])
def test_invalid_data(project, tmp_path, rows):
    path = tmp_path / "bad.csv"
    path.write_text("gene,A,B\n" + rows)
    result = kmeans_heatmap(str(path), k=2, project_id=project)
    assert not result["ok"] and result["error"]["code"] == "BAD_PARAM", result
    assert not result["artifacts"]


def test_two_conditions_with_no_testable_terms(project, tmp_path):
    path, library, universe = tmp_path / "tiny.csv", tmp_path / "sets.gmt", tmp_path / "all.txt"
    path.write_text("gene,C1,C2\n001,1,2\n002,2,1\n003,1,2\n")
    library.write_text("Small set\tdescription\t001\t002\t003\n")
    universe.write_text("001\n002\n003\n004\n")
    result = kmeans_heatmap(str(path), library=str(library), background=str(universe),
                            project_id=project)
    assert result["ok"], result
    summary = result["summary"]
    assert summary["k"] == 2 and summary["shown_terms"] == 0
    assert "No terms passed" in Path(summary["paths"]["svg"]).read_text()
    genes = pd.read_csv(Path(summary["directory"]) / "membership.csv", dtype=str).gene
    assert sorted(genes) == ["001", "002", "003"]

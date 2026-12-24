"""End-to-end synthetic figures, including the portable redraw artifact."""

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from PIL import Image

from cellmcp.memory import store
from cellmcp.tools.figure_tools import plot


@pytest.fixture
def sample_table(project, tmp_path):
    path = tmp_path / "samples.tsv"
    path.write_text(
        "id\tgroup\tPC1\tPC2\n"
        "001\tA\t0.6\t0.5\n002\tA\t0.7\t-0.5\n"
        "003\tB\t0.1\t0.8\n004\tB\t0.2\tNA\n"
    )
    store.set_output_dir(project, str(tmp_path))
    return str(path)


def test_scatter_and_standalone_redraw(project, sample_table, tmp_path):
    # Labels must remain data, including when written to a runnable script.
    result = plot(sample_table, "PC1", "PC2", group="group", id_column="id",
                  group_order=["B", "A"], project_id=project, title="Assay 'A' $x$")
    assert result["ok"], result
    summary = result["summary"]
    assert (summary["plotted"], summary["excluded"]) == (3, 1)
    assert summary["counts"] == {"A": 2, "B": 1}
    assert {a["kind"] for a in result["artifacts"]} == {"figure", "table", "text"}
    paths = {k: Path(v) for k, v in summary["paths"].items()}
    assert set(paths) == {"pdf", "png", "svg", "data", "script"}
    assert all(p.is_file() and p.is_relative_to(tmp_path) for p in paths.values())
    sidecar = json.loads(paths["pdf"].with_suffix(".json").read_text())
    assert sidecar["params"]["x"] == "PC1" and len(sidecar["params"]["sha256"]) == 64
    assert "<text" in paths["svg"].read_text()
    with Image.open(paths["png"]) as image:
        assert image.info["dpi"] == pytest.approx((600, 600), abs=0.1)
        assert image.width == pytest.approx(89 / 25.4 * 600, abs=1)
    points = pd.read_csv(paths["data"], dtype={"identifier": str})
    assert list(points.identifier) == ["001", "002", "003"]
    np.testing.assert_allclose(points.plot_x, [0.6, 0.7, 0.1])
    np.testing.assert_allclose(points.plot_y, [0.5, -0.5, 0.8])

    # The redraw is portable: only the script and points are in this directory.
    dest = tmp_path / "portable"
    dest.mkdir()
    for key in ("data", "script"):
        (dest / paths[key].name).write_bytes(paths[key].read_bytes())
    subprocess.run([sys.executable, "-I", str(dest / paths["script"].name)], check=True,
                   timeout=45, cwd=tmp_path)
    assert len(list(dest.glob("redraw_*/scatter.pdf"))) == 1


def test_dry_run_and_stable_group_slots(project, sample_table, tmp_path):
    args = dict(x="group", y="PC1", kind="box", project_id=project, seed=417)
    dry = plot(sample_table, **args, dry_run=True)
    assert dry["ok"] and not dry["artifacts"]
    assert not (tmp_path / "figures").exists()
    assert store.get_param(project, "figure_order.group") is None
    first = plot(sample_table, **args)
    second = plot(sample_table, **args)
    assert first["ok"] and second["ok"]
    a, b = (Path(r["summary"]["paths"]["data"]) for r in (first, second))
    assert a != b and a.read_bytes() == b.read_bytes()
    data = pd.read_csv(a)
    np.testing.assert_allclose(data.plot_y, [0.6, 0.7, 0.1, 0.2])
    assert np.allclose(data.plot_x, [0, 0, 1, 1], atol=0.15)
    subset = tmp_path / "subset.csv"
    subset.write_text("group,a,b\nB,1,2\n")
    single = plot(str(subset), "a", "b", group="group", project_id=project, dry_run=True)
    assert single["summary"]["marks"]["B"] == first["summary"]["marks"]["B"]
    assert single["summary"]["counts"] == {"B": 1}


def test_volcano_from_artifact(project, tmp_path):
    path = tmp_path / "effects.csv"
    path.write_text(
        "feature,mean_difference,padj\nA,1.2,0.001\nB,-1.2,0\nC,1,0.01\nD,2,0.05\nE,3,\n"
    )
    store.record_artifact(project, "art_effects", None, "table", str(path), "effects", {})
    result = plot("art_effects", "mean_difference", "padj", kind="volcano",
                  id_column="feature", effect_threshold=1, project_id=project)
    assert result["ok"], result
    summary = result["summary"]
    assert summary["counts"] == {"Positive": 1, "Negative": 1, "Other": 2}
    assert summary["excluded"] == 1 and summary["zero_padj"]["count"] == 1
    points = pd.read_csv(summary["paths"]["data"])
    assert points.series.tolist() == ["Positive", "Negative", "Other", "Other"]
    np.testing.assert_allclose(points.plot_y, [3, 4, 2, -np.log10(0.05)])
    assert points.y.tolist()[1] == 0


@pytest.mark.parametrize("options", [
    {"x": "missing"}, {"kind": "scatter", "group": "group", "group_order": ["A"]},
    {"kind": "volcano"}, {"kind": "volcano", "padj_threshold": 0},
    {"kind": "box", "group": "group"}, {"x": "group"}, {"id_column": "unknown"},
    {"title": "line\x01"}, {"group_order": ["unused"]}, {"kind": "../../file"},
])
def test_reject_bad_inputs(project, sample_table, options):
    result = plot(sample_table, project_id=project, **{"x": "PC1", "y": "PC2", **options})
    assert not result["ok"] and result["error"]["code"] == "BAD_PARAM", result
    assert not result["artifacts"]

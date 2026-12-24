"""Synthetic UMAP over local tables and H5AD, without scanpy or anndata."""

import json
import subprocess
import sys
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from cellmcp.memory import store
from cellmcp.tools.umap_tools import _render_umap, split_umap


@pytest.fixture
def coordinates(project, tmp_path):
    store.set_output_dir(project, str(tmp_path))
    path = tmp_path / "cells.tsv"
    path.write_text(
        "UMAP1\tUMAP2\tday\tcluster\tintensity\n"
        "-2\t1\tD10\t001\t3\n"
        "0\t2\tD10\t001\t4\n"
        "4\t-1\tD2\t002\t0.1\n"
        "3\t5\tD2\t003\t12.5\n"
        "NA\t1\tD2\t001\t1\n"
        "0\t1\t\t001\t1\n"
        "0\t1\tD2\t\t\n"
    )
    return str(path)


def _load_export(result):
    assert result["ok"], result
    summary = result["summary"]
    pdf = Path(summary["paths"]["pdf"])
    settings = json.loads(pdf.with_suffix(".json").read_text())["params"]["settings"]
    points = pd.read_csv(pdf.with_name("points.csv"), dtype=str, keep_default_na=False)
    return settings, points


def test_shared_categorical_legend_and_redraw(project, coordinates, tmp_path):
    result = split_umap(coordinates, "day", "cluster", color_mode="categorical",
                        order=["D10", "D2"], project_id=project)
    settings, points = _load_export(result)
    summary = result["summary"]
    assert summary["counts"] == {"D10": 2, "D2": 2}
    assert summary["plotted"] == 4 and summary["excluded"] == 3 and result["warnings"]
    assert points.row_index.tolist() == ["0", "1", "2", "3"]
    assert points.value.tolist() == ["001", "001", "002", "003"]
    np.testing.assert_allclose(points.x.astype(float), [-2, 0, 4, 3])
    fig = _render_umap({"points": points}, settings)
    try:
        assert fig.axes[0].get_title().startswith("D10")
        assert fig.axes[0].get_xlim() == fig.axes[1].get_xlim()
        assert fig.axes[0].get_ylim() == fig.axes[1].get_ylim()
        assert fig.axes[0].get_aspect() == 1
        assert {t.get_text() for t in fig.legends[0].texts} == {
            "001", "002", "003", "Other panels"
        }
    finally:
        plt.close(fig)
    script = Path(summary["paths"]["script"])
    subprocess.run([sys.executable, "-I", str(script)], check=True, timeout=45, cwd=tmp_path)
    assert len(list(script.parent.glob("redraw_*/split_umap.pdf"))) == 1
    subset = tmp_path / "subset.csv"
    subset.write_text("UMAP1,UMAP2,day,cluster\n1,2,D2,003\n")
    dry = split_umap(str(subset), "day", "cluster", color_mode="categorical", dry_run=True)
    assert dry["summary"]["marks"]["003"] == summary["marks"]["003"]


def test_artifact_and_common_numeric_scale_without_background(project, coordinates):
    store.record_artifact(project, "art_umap", None, "table", coordinates, "coordinates", {})
    result = split_umap("art_umap", "day", "intensity", show_context=False, project_id=project)
    settings, points = _load_export(result)
    assert result["summary"]["order"] == ["D2", "D10"]
    assert result["summary"]["range"] == [0.1, 12.5]
    fig = _render_umap({"points": points}, settings)
    try:
        assert len(fig.axes) == 3
        for ax in fig.axes[:2]:
            assert len(ax.collections) == 1
            assert len(ax.collections[0].get_offsets()) == 2
            assert ax.collections[0].get_clim() == (0.1, 12.5)
    finally:
        plt.close(fig)


def test_h5ad_coordinates_only_and_registered_handle(project, tmp_path):
    path = tmp_path / "cells.h5ad"
    with h5py.File(path, "w") as h:
        # An inaccessible expression matrix cannot be required for this workflow.
        h["X"] = h5py.ExternalLink("absent.h5", "/X")
        h["obsm/X_umap"] = np.arange(15).reshape(5, 3)
        h["obs/condition"] = [b"ctrl", b"ctrl", b"test", b"test", b"test"]
        h["obs/cluster/categories"] = [b"001", b"002"]
        h["obs/cluster/codes"] = [0, 1, -1, 1, 0]
        h["obs/score/values"] = [1, 3, 4, 7, 100]
        h["obs/score/mask"] = [False, False, False, False, True]
    store.upsert_dataset(project, "ds_fig", path=str(path), n_obs=5, n_vars=0, parent_id=None,
                         op="test", params={}, x_state="unknown", label="cells")
    for source in (str(path), "ds_fig", "cells"):
        result = split_umap(source, "condition", "cluster", project_id=project, dry_run=True)
        assert result["ok"] and not result["artifacts"], result
        assert result["summary"]["counts"] == {"ctrl": 2, "test": 2}
        assert set(result["summary"]["marks"]) == {"001", "002"}
        assert result["summary"]["excluded"] == 1
    assert store.get_param(project, "figure_order.cluster") is None
    score = split_umap(str(path), "condition", "score", project_id=project)
    settings, points = _load_export(score)
    assert settings["range"] == [1, 7]
    assert points.x.tolist() == ["0", "3", "6", "9"]
    assert points.y.tolist() == ["1", "4", "7", "10"]


@pytest.mark.parametrize("args", [
    {"x": "missing"}, {"x": "UMAP2"}, {"order": ["D2"]}, {"group_order": ["001"]},
    {"order": ["D2", "D2", "D10"]}, {"color_mode": "continuous", "group_order": []},
])
def test_invalid_fields_and_orders(project, coordinates, args):
    result = split_umap(coordinates, "day", "cluster", project_id=project, dry_run=True, **args)
    assert not result["ok"] and result["error"]["code"] == "BAD_PARAM"


def test_reject_missing_embedding_and_external_obs(project, tmp_path):
    path = tmp_path / "bad.h5ad"
    with h5py.File(path, "w") as h:
        h["obs/group"] = h5py.ExternalLink("absent.h5", "/group")
    missing = split_umap(str(path), "group", "group", project_id=project, dry_run=True)
    assert missing["error"]["code"] == "MISSING_EMBEDDING"
    with h5py.File(path, "a") as h:
        h["obsm/X_umap"] = np.arange(10).reshape(5, 2)
    external = split_umap(str(path), "group", "group", project_id=project, dry_run=True)
    assert external["error"]["code"] == "MISSING_OBS_KEY"


@pytest.mark.parametrize("value", ["inf", "oops", ""])
def test_invalid_coordinates(project, tmp_path, value):
    path = tmp_path / "cells.csv"
    path.write_text(f"first,second,type\n{value},0,B\n")
    result = split_umap(str(path), "type", "type", x="first", y="second", dry_run=True)
    assert result["error"]["code"] == "BAD_PARAM"


def test_equal_mark_sizes_and_constant_score(project, tmp_path):
    path = tmp_path / "constant.csv"
    path.write_text("UMAP1,UMAP2,day,score\n" +
                    "".join(f"{i},0,1,0\n" for i in range(900)) + "1,1,2,0\n")
    settings, points = _load_export(split_umap(str(path), "day", "score", show_context=False))
    fig = _render_umap({"points": points}, settings)
    try:
        assert len(fig.axes) == 2
        assert fig.legends[0].texts[0].get_text() == "0.0"
        assert fig.axes[0].collections[0].get_sizes() == fig.axes[1].collections[0].get_sizes()
    finally:
        plt.close(fig)


def test_category_limit_and_explicit_slots(project, tmp_path):
    path = tmp_path / "categories.csv"
    path.write_text("UMAP1,UMAP2,day,type\n" +
                    "".join(f"{i},0,D1,C{i}\n" for i in range(8)))
    args = dict(source=str(path), split_by="day", color="type", dry_run=True)
    result = split_umap(**args)
    assert len({tuple(mark) for mark in result["summary"]["marks"].values()}) == 8
    with path.open("a") as f:
        f.write("9,1,D2,C9\n")
    assert split_umap(**args)["error"]["code"] == "BAD_PARAM"

"""Shared group order for table figures and split UMAPs."""

import json
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from cellmcp.memory import store
from cellmcp.style.palettes import PRINT_GROUPS
from cellmcp.tools.figure_tools import plot
from cellmcp.tools.table_tools import pca
from cellmcp.tools.umap_tools import split_umap


def _samples(project, tmp_path, groups):
    store.set_output_dir(project, str(tmp_path))
    path = tmp_path / f"samples_{len(groups)}.csv"
    path.write_text("id,condition,day,UMAP1,UMAP2,marker1,marker2\n" + "".join(
        f"S{i},{label},D{j},{i},{i ** 2},{i / 2},{i % 3}\n"
        for i, (label, j) in enumerate(product(groups, (1, 2)))
    ))
    return str(path)


def test_plot_five_conditions_from_pca_artifact(project, tmp_path):
    labels = ["D1", "D2", "D3", "D4", "D10"]
    source = _samples(project, tmp_path, labels[::-1])
    result = pca(source, ["marker1", "marker2"], sample_id="id", group_by="condition")
    assert result["ok"], result
    table = result["summary"]["scores"]
    scores = pd.read_csv(next(a["path"] for a in result["artifacts"] if a["id"] == table))
    figure = plot(table, "PC1", "PC2", group="condition", id_column="id")
    assert figure["ok"], figure
    summary = figure["summary"]
    assert summary["group_order"] == labels and summary["width_mm"] == 183
    assert summary["counts"] == dict.fromkeys(labels, 2)
    assert [tuple(summary["marks"][g]) for g in labels[:4]] == list(PRINT_GROUPS)
    assert summary["open_groups"] == ["D10"]
    points = pd.read_csv(summary["paths"]["data"])
    assert points.identifier.tolist() == scores.id.tolist()
    assert points.series.tolist() == scores.condition.tolist()
    np.testing.assert_allclose(points[["plot_x", "plot_y"]], scores[["PC1", "PC2"]])
    umap = split_umap(source, "day", "condition", dry_run=True)
    assert umap["summary"]["marks"]["D10"] == [*summary["marks"]["D10"], False]


def test_eight_slots_shared_across_umap_box_and_subsets(project, tmp_path):
    labels = [f"Condition {i}" for i in range(8)]
    source = _samples(project, tmp_path, labels)
    umap = split_umap(source, "day", "condition", group_order=labels[::-1])
    assert umap["ok"], umap
    box = plot(source, "condition", "marker1", kind="box")
    assert box["ok"], box
    summary = box["summary"]
    assert summary["group_order"] == labels[::-1]
    assert len({m[1] for m in summary["marks"].values()}) == 8
    for label, mark in summary["marks"].items():
        filled = label not in summary["open_groups"]
        assert [*mark, filled] == umap["summary"]["marks"][label]
    settings = json.loads(Path(summary["paths"]["pdf"]).with_suffix(".json").read_text())["params"]
    assert settings["open_groups"] == labels[::-1][4:]
    subset = _samples(project, tmp_path, [labels[0], labels[-1]])
    scatter = plot(subset, "UMAP1", "UMAP2", group="condition", dry_run=True)
    assert scatter["summary"]["marks"] == summary["marks"]
    assert scatter["summary"]["open_groups"] == summary["open_groups"]
    assert scatter["summary"]["counts"] == {labels[0]: 2, labels[-1]: 2}


def test_ninth_slot_requires_an_explicit_subset(project, tmp_path):
    labels = [f"C{i}" for i in range(9)]
    source = _samples(project, tmp_path, labels)
    failed = plot(source, "UMAP1", "UMAP2", group="condition")
    assert failed["error"]["code"] == "BAD_PARAM" and "eight" in failed["error"]["message"]
    assert not failed["artifacts"] and store.get_param(project, "figure_order.condition") is None
    store.set_param(project, "figure_order.condition", labels[:8], "global", "test", "prior")
    subset = _samples(project, tmp_path, labels[-2:])
    failed = plot(subset, "UMAP1", "UMAP2", group="condition")
    assert "group_order" in failed["error"]["remedy"]
    retry = plot(subset, "UMAP1", "UMAP2", group="condition", group_order=labels[-2:], dry_run=True)
    assert retry["ok"] and store.get_param(project, "figure_order.condition")["value"] == labels[:8]

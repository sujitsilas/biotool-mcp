"""Synthetic sample tables exercise the MCP contract and direct notebook replay."""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from cellmcp import tables
from cellmcp.memory import store
from cellmcp.tools import table_tools as api


@pytest.fixture()
def measurements(tmp_path):
    path = tmp_path / "samples.tsv.gz"
    with gzip.open(path, mode="wt", encoding="utf-8-sig") as handle:
        handle.write(
            "id\tarm\tx\ty\tz\tfixed\n"
            "001\tA\t1\t1\tNA\t4\n"
            "002\tA\t2\t3\t4\t4\n"
            "003\tA\t3\t2\t\t4\n"
            "004\tB\t4\t3\t5\t8\n"
            "005\tB\t5\t4\t6\t8\n"
            "006\tB\t6\t2\t7\t8\n"
        )
    return str(path)


def _ok(response):
    assert response["ok"], response["error"]
    json.dumps(response, allow_nan=False)
    return response["summary"]


def _output(project, aid):
    return Path(store.get_artifact(project, aid)["path"])


def test_inspect_preserves_identifiers_and_records_provenance(project, measurements):
    frame = tables.load_table(project, measurements)
    assert frame.id.tolist()[:2] == ["001", "002"]
    assert frame.z.isna().sum() == 2
    digest = hashlib.sha256(Path(measurements).read_bytes()).hexdigest()
    assert frame.attrs == {"path": str(Path(measurements).resolve()), "sha256": digest}
    summary = _ok(api.inspect(measurements))
    assert (summary["n_rows"], summary["n_columns"]) == (6, 6)
    assert summary["columns"][4]["missing"] == 2
    assert summary["columns"][1]["type"] == "text"
    path = _output(project, summary["inventory"])
    assert json.loads(path.with_suffix(".json").read_text())["params"]["sha256"] == digest
    saved = store.get_steps(project, include_code=True)[-1]
    assert json.loads(saved["inputs_json"])["sha256"] == digest
    assert list(tables.load_table(project, summary["inventory"]).column) == list(frame.columns)


def test_summary_missing_values_and_distinct_artifacts(project, measurements):
    first, second = (
        _ok(api.summarize(measurements, ["x", "z"], group_by="arm")) for _ in range(2)
    )
    path = _output(project, first["table"])
    assert path != _output(project, second["table"])
    stats = pd.read_csv(path).set_index(["feature", "group"])
    assert stats.loc[("x", "A"), "sd"] == pytest.approx(1)
    assert stats.loc[("z", "A"), "missing"] == 2
    assert stats.loc[("z", "A"), "n"] == 1
    assert pd.isna(stats.loc[("z", "A"), "sd"])
    overall = _ok(api.summarize(measurements, ["x"]))
    assert overall["preview"][0]["mean"] == pytest.approx(3.5)


def test_compare_uses_welch_and_corrects_only_testable_features(project, measurements):
    from scipy.stats import t

    call = api.compare(measurements, ["x", "y", "z", "fixed"], "arm", "A", "B", "id")
    summary = _ok(call)
    assert summary["n_tested"] == 2
    assert any("independent" in warning for warning in call["warnings"])
    result = pd.read_csv(_output(project, summary["table"])).set_index("feature")
    expected = 2 * t.sf(3 / np.sqrt(2 / 3), df=4)
    assert result.loc["x", "mean_difference"] == pytest.approx(-3)
    assert result.loc["x", "pvalue"] == pytest.approx(expected)
    assert result.loc["x", "padj"] == pytest.approx(2 * expected)
    assert result.loc["x", "ci_low"] == pytest.approx(-3 - t.ppf(0.975, 4) * np.sqrt(2/3))
    assert result.loc["z", "n_a"] == 1
    assert result.loc["z", "status"] == "insufficient replicates"
    assert result.loc["fixed", "status"] == "zero variance"
    assert pd.isna(result.loc["z", "padj"])
    ns = {}
    exec(call["code"], ns)
    pd.testing.assert_frame_equal(result, ns["result"].set_index("feature"))


def test_unequal_variances_and_unequal_missingness(project, tmp_path):
    path = tmp_path / "groups.csv"
    path.write_text("id,arm,x\n1,A,1\n2,A,3\n3,A,NA\n4,B,2\n5,B,5\n6,B,8\n7,C,7\n")
    call = api.compare(str(path), ["x"], "arm", "A", "B", "id")
    result = pd.read_csv(_output(project, _ok(call)["table"])).iloc[0]
    assert (result.n_a, result.n_b) == (2, 3)
    assert result.t == pytest.approx(-1.5)
    assert result.df == pytest.approx(16 / (1 + 9 / 2))
    assert result.padj == pytest.approx(result.pvalue)
    assert any("Ignored 1" in w for w in call["warnings"])


@pytest.mark.parametrize("scale", [True, False])
def test_pca_scores_and_artifact_chain(project, measurements, scale):
    call = api.pca(measurements, ["x", "y"], "id", "arm", scale=scale)
    summary = _ok(call)
    assert len(call["artifacts"]) == 3
    scores = tables.load_table(project, summary["scores"])
    assert scores.id.iloc[0] == "001"
    assert scores.arm.tolist() == ["A"] * 3 + ["B"] * 3
    axes = pd.read_csv(_output(project, summary["loadings"]))
    variance = pd.read_csv(_output(project, summary["variance"]))
    x = tables.load_table(project, measurements)[["x", "y"]].to_numpy(dtype=float)
    projected = ((x - axes.center.to_numpy()) / axes.scale.to_numpy()) @ axes[["PC1", "PC2"]].to_numpy()
    np.testing.assert_allclose(projected, scores[["PC1", "PC2"]].astype(float), atol=1e-12)
    np.testing.assert_allclose(variance.explained_variance_ratio.sum(), 1)
    chained = _ok(api.summarize(summary["scores"], ["PC1"], group_by="arm"))
    assert chained["n_groups"] == 2
    ns = {}
    exec(call["code"], ns)
    np.testing.assert_allclose(ns["scores"][["PC1", "PC2"]], projected, atol=1e-12)


def test_dry_runs_and_typed_errors(project, measurements):
    calls = [
        api.inspect(measurements, dry_run=True),
        api.summarize(measurements, ["x"], dry_run=True),
        api.pca(measurements, ["x", "y"], "id", dry_run=True),
        api.compare(measurements, ["x"], "arm", "A", "B", "id", dry_run=True),
    ]
    for call in calls:
        _ok(call)
        assert not call["artifacts"] and not call["code"]
    assert store.list_artifacts(project) == []
    assert api.inspect("art_absent")["error"]["code"] == "INVALID_HANDLE"
    assert api.compare(measurements, ["z"], "arm", "A", "B", "id")["error"]["code"] == "INSUFFICIENT_REPLICATES"
    for call in [
        api.pca(measurements, ["x", "z"], "id"),
        api.pca(measurements, ["x", "y"], "id", n_components=3),
        api.compare(measurements, ["x"], "arm", "A", "A", "id"),
        api.compare(measurements, ["fixed"], "arm", "A", "B", "id"),
        api.summarize(measurements, ["x", "x"]),
        api.summarize(measurements, ["arm"]),
        api.summarize(measurements, ["absent"]),
        api.inspect("https://example.invalid/data.csv"),
    ]:
        assert call["error"]["code"] == "BAD_PARAM", call


def test_duplicate_sample_ids_and_invalid_values(project, tmp_path):
    path = tmp_path / "bad.csv"
    path.write_text("id,arm,x,y\n1,A,0,1\n1,A,3,2\n3,B,5,3\n4,B,7,inf\n")
    assert api.compare(str(path), ["x"], "arm", "A", "B", "id")["error"]["code"] == "BAD_PARAM"
    assert api.summarize(str(path), ["y"])["error"]["code"] == "BAD_PARAM"


@pytest.mark.parametrize("text", [
    "x,y\n", "x,x\n1,2\n", "x,y\n1,2,3\n", "x,y\n1\n", "x,y\n1,\x00\n", 'x,y\n1,"bad\n',
])
def test_invalid_csv(project, tmp_path, text):
    path = tmp_path / "bad.csv"
    path.write_text(text)
    assert api.inspect(str(path))["error"]["code"] == "BAD_PARAM"


def test_replay_detects_input_changes(project, tmp_path):
    path = tmp_path / "measures.csv"
    path.write_text("x,y\n1,2\n3,4\n")
    call = api.summarize(str(path), ["x"])
    _ok(call)
    path.write_text("x,y\n1,3\n3,4\n")
    with pytest.raises(ValueError, match="Source table changed"):
        exec(call["code"], {})

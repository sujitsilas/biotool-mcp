"""Distinguish sample and gene filtering from PyDESeq2 failures."""

from unittest.mock import Mock

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from cellmcp import registry
from cellmcp.tools import de_tools


@pytest.fixture
def run(project, monkeypatch):
    # Three samples per arm except for "thin". One gene misses the count
    # cutoff in "sparse", leaving 49 of the 50 required for a fit.
    rows = [
        (label, arm, f"{arm}{i}")
        for label in ("thin", "sparse", "broken", "good")
        for arm in ("A", "B")
        for i in range(2 if label == "thin" else 3)
    ]
    obs = pd.DataFrame(rows, columns=["label", "arm", "Sample"])
    obs.index = [f"cell{i}" for i in range(len(obs))]
    counts = np.full((len(obs), 50), 2, dtype=int)
    counts[obs["label"] == "sparse", -1] = 0
    adata = ad.AnnData(X=counts, obs=obs, layers={"counts": counts.copy()})
    ds = registry.mint(project, adata, parent_id=None, op="test.pseudobulk", params={})

    # Only mock the backend. Exercise actual aggregation, filters and reporting.
    def dataset(*, counts, **kwargs):
        if counts.index[0].startswith("broken__"):
            raise ValueError("synthetic fit failure")
        return Mock()

    stats = Mock()
    stats.results_df = pd.DataFrame({"log2FoldChange": [1.0], "pvalue": [0.01], "padj": [0.02]})
    monkeypatch.setattr("pydeseq2.dds.DeseqDataSet", dataset)
    monkeypatch.setattr("pydeseq2.ds.DeseqStats", Mock(return_value=stats))

    def invoke(*groups):
        return de_tools.pseudobulk(
            dataset_id=ds, project_id=project, label_key="label", condition_key="arm",
            contrast=["A", "B"], covariates=[], min_cells=1, groups=list(groups), shrink_lfc=False,
        )

    return invoke


def test_too_few_samples(run):
    result = run("thin")
    assert not result["ok"]
    error = result["error"]
    assert error["code"] == "INSUFFICIENT_REPLICATES"
    assert error["details"]["skipped"][0]["n_A"] == 2


@pytest.mark.parametrize("groups", [("sparse",), ("thin", "sparse")])
def test_too_few_genes(run, groups):
    result = run(*groups)
    assert not result["ok"]
    error = result["error"]
    assert error["code"] == "BAD_PARAM"
    assert "50 genes" in error["message"]
    assert "min_count_sum" in error["remedy"]
    assert error["details"]["skip_counts"]["too_few_genes"] == 1


@pytest.mark.parametrize("groups", [("broken",), ("thin", "sparse", "broken")])
def test_failed_fit_after_replicate_check(run, groups):
    result = run(*groups)
    assert not result["ok"]
    error = result["error"]
    assert error["code"] == "RUNTIME_UNAVAILABLE"
    assert "PyDESeq2" in error["message"]
    assert "min_samples_per_arm" not in error["remedy"]
    details = error["details"]
    assert "synthetic fit failure" in details["skipped"][0]["reason"]
    assert details["skip_counts"]["fit_failed"] == 1
    assert sum(details["skip_counts"].values()) == len(groups)


def test_partial_success_warns_about_failed_fit(run):
    result = run("broken", "good")
    assert result["ok"]
    assert set(result["summary"]["tables"]) == {"good"}
    assert any("PyDESeq2" in w and "broken" in w for w in result["warnings"])
    assert "insufficient replicates" not in str(result["warnings"]).lower()
    assert "synthetic fit failure" in result["summary"]["skipped"][0]["reason"]

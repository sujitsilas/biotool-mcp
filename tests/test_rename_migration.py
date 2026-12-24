"""The rename from skin-mcp to cellmcp, and the one part of it that could lose data.

Every `.h5ad` this server has ever minted carries its bookkeeping in
`uns["skinmcp"]` — x_state, organism, the dataset/parent ids, the h5ad key-rename
map. Renaming the package without reading the old key would not raise: it would
return an empty dict, `get_x_state` would answer "unknown", and the next tool
would re-normalise already-normalised counts. Silent, and wrong.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd

from cellmcp import registry
from cellmcp.server import build_server
from cellmcp.tools._base import TOOL_ROOT, qualify

# Importing the tool modules is what populates the registry; build_server does it.
build_server()


def _adata(n=20, g=5):
    x = np.random.default_rng(0).poisson(1.0, (n, g)).astype("float32")
    a = ad.AnnData(X=x,
                   obs=pd.DataFrame(index=[f"c{i}" for i in range(n)]),
                   var=pd.DataFrame(index=[f"g{i}" for i in range(g)]))
    a.layers["counts"] = x.copy()
    return a


class TestLegacyUnsKeyMigrates:
    def test_state_written_by_the_old_name_is_read(self):
        a = _adata()
        a.uns["skinmcp"] = {"x_state": "lognorm", "organism": "mouse",
                            "dataset_id": "ds_deadbeef"}
        # The whole point: this must NOT come back "unknown".
        assert registry.get_x_state(a) == "lognorm"
        assert registry.get_organism(a) == "mouse"

    def test_migration_moves_the_key_rather_than_copying_it(self):
        a = _adata()
        a.uns["skinmcp"] = {"x_state": "counts"}
        registry.cellmcp_uns(a)
        assert "cellmcp" in a.uns
        assert "skinmcp" not in a.uns, "leaving both keys means two sources of truth"

    def test_a_new_object_is_unaffected(self):
        a = _adata()
        assert registry.get_x_state(a) == "unknown"
        registry.set_x_state(a, "counts")
        assert a.uns["cellmcp"]["x_state"] == "counts"
        assert "skinmcp" not in a.uns

    def test_the_new_key_wins_when_both_somehow_exist(self):
        a = _adata()
        a.uns["skinmcp"] = {"x_state": "counts"}
        a.uns["cellmcp"] = {"x_state": "scaled"}
        assert registry.get_x_state(a) == "scaled"

    def test_survives_a_real_h5ad_round_trip(self, tmp_path):
        a = _adata()
        a.uns["skinmcp"] = {"x_state": "lognorm", "organism": "human"}
        p = tmp_path / "legacy.h5ad"
        a.write_h5ad(p)
        back = ad.read_h5ad(p)
        assert registry.get_x_state(back) == "lognorm"
        assert registry.get_organism(back) == "human"

    def test_a_non_dict_legacy_value_does_not_crash(self):
        # Defensive: uns is user-writable and anndata will round-trip a string.
        a = _adata()
        a.uns["skinmcp"] = "corrupted"
        assert registry.cellmcp_uns(a) == {}
        assert registry.get_x_state(a) == "unknown"

    def test_old_accessor_name_still_resolves(self):
        # An out-of-tree caller written against the old API keeps working.
        assert registry.skinmcp_uns is registry.cellmcp_uns


class TestToolRootIsOneConstant:
    """126 string literals became one constant, so the next rename is one line."""

    def test_bare_names_are_qualified(self):
        assert qualify("qc.filter") == f"{TOOL_ROOT}.qc.filter"

    def test_already_qualified_names_are_left_alone(self):
        assert qualify(f"{TOOL_ROOT}.qc.filter") == f"{TOOL_ROOT}.qc.filter"

    def test_every_registered_tool_uses_the_root(self):
        from cellmcp.tools import _base

        assert _base.REGISTRY, "no tools registered"
        bad = [n for n in _base.REGISTRY if n.partition(".")[0] not in _base.TOOL_ROOTS]
        assert bad == [], f"{bad} escaped the namespace"

    def test_no_tool_name_still_says_skin(self):
        from cellmcp.tools import _base

        assert not any(n.startswith("skin.") for n in _base.REGISTRY)

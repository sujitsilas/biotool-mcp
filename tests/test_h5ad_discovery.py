"""Metadata-only discovery for wide H5AD files and local UMAPs."""

import json

import h5py
import pytest

from cellmcp.tools import data_tools


def test_find_late_obs_and_umap_without_reading_values(project, tmp_path, monkeypatch):
    path = tmp_path / "wide.h5ad"
    with h5py.File(path, "w") as h:
        h.create_dataset("X", shape=(3, 100), dtype="f4")
        obs = h.create_group("obs")
        obsm = h.create_group("obsm")
        for i in range(30):
            obs.create_dataset(f"a{i}", shape=(3,), dtype="i4")
            obsm.create_dataset(f"PC{i}", shape=(3, 2), dtype="f4")
        obs.create_dataset("condition", data=[b"hidden"] * 3)
        obs.create_group("cell_type")
        obsm.create_dataset("X_umap", shape=(3, 2), dtype="f4")

    def no_data(*args, **kwargs):
        pytest.fail("Inspection must not read any cells, coordinates or matrix values.")

    monkeypatch.setattr(h5py.Dataset, "__getitem__", no_data)
    result = data_tools.inspect(str(path))
    assert result["ok"] and not result["truncated"]
    assert result["next_suggested_tools"] == ["bio.figure.split_umap"]
    info = result["summary"]
    assert info["X_shape"] == [3, 100] and info["umap_shape"] == [3, 2]
    assert info["obs_count"] == len(info["obs"]) == 32
    assert {"condition", "cell_type"} <= set(info["obs"])
    assert not info["obs_truncated"] and "next_obs_offset" not in info
    assert info["obsm_count"] == 31 and info["obsm_truncated"]
    assert info["has_umap"] and "X_umap" in info["obsm"]


@pytest.mark.parametrize("suffix", ["", "α" * 18])
def test_obs_pages_keep_whole_names_and_respect_budget(project, tmp_path, suffix):
    path = tmp_path / "pages.h5ad"
    fields = [f"cell_{i:03}_{suffix}" for i in range(65)]
    with h5py.File(path, "w") as h:
        for name in ("obs", "obsm", "var", "layers", "uns", "features"):
            group = h.create_group(name)
            for field in fields:
                group.create_group(field)
        h["obsm"].create_dataset("X_umap", shape=(2, 3), dtype="f4")

    seen = []
    while True:
        result = data_tools.inspect(str(path), obs_offset=len(seen))
        assert result["ok"] and not result["truncated"]
        assert len(json.dumps(result).encode()) <= 4096
        info = result["summary"]
        assert info["obs_offset"] == len(seen) and info["obs_count"] == len(fields)
        assert 0 < len(info["obs"]) <= 50 and "X_umap" in info["obsm"]
        if not seen and not suffix:
            assert info["next_obs_offset"] == 50
        seen.extend(info["obs"])
        if "next_obs_offset" not in info:
            assert not info["obs_truncated"]
            break
        assert info["obs_truncated"] and info["next_obs_offset"] == len(seen)
    assert seen == fields
    for offset in (-1, len(seen)):
        assert data_tools.inspect(str(path), obs_offset=offset)["error"]["code"] == "BAD_PARAM"


@pytest.mark.parametrize("storage", ["link", "soft", "external", "virtual", "narrow", "text"])
def test_do_not_recommend_unsupported_umap(project, tmp_path, storage):
    path = tmp_path / "unsupported.h5ad"
    with h5py.File(path, "w") as h:
        obs = h.create_group("obs")
        obs.create_dataset("group", shape=(3,), dtype="i4")
        obs["outside"] = h5py.ExternalLink("missing.h5", "/other")
        obsm = h.create_group("obsm")
        if storage == "link":
            obsm["X_umap"] = h5py.ExternalLink("missing.h5", "/X_umap")
        elif storage == "soft":
            h.create_dataset("coords", shape=(3, 2), dtype="f4")
            obsm["X_umap"] = h5py.SoftLink("/coords")
        elif storage == "external":
            obsm.create_dataset("X_umap", shape=(3, 2), dtype="f4",
                                external=[("missing.bin", 0, 24)])
        elif storage == "virtual":
            layout = h5py.VirtualLayout(shape=(3, 2), dtype="f4")
            layout[:] = h5py.VirtualSource("missing.h5", "/coords", shape=(3, 2))
            obsm.create_virtual_dataset("X_umap", layout)
        else:
            obsm.create_dataset("X_umap", shape=(3, 1) if storage == "narrow" else (3, 2),
                                dtype="S4" if storage == "text" else "f4")
    result = data_tools.inspect(str(path))
    assert result["ok"] and not result["summary"]["has_umap"]
    assert result["summary"]["obs"] == ["group"]
    assert "bio.figure.split_umap" not in result["next_suggested_tools"]

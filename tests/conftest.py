from __future__ import annotations

import shutil
import tempfile
from pathlib import Path

import pytest

GOLDEN = Path(__file__).parent / "golden" / "golden_mouse_skin.h5ad"


@pytest.fixture(scope="session")
def golden_path(tmp_path_factory) -> Path:
    if not GOLDEN.exists():
        import subprocess
        import sys

        subprocess.run([sys.executable, str(GOLDEN.parent / "make_golden.py")], check=True)
    return Path(shutil.copy2(GOLDEN, tmp_path_factory.mktemp("fixture")))


@pytest.fixture()
def project(tmp_path_factory):
    """A throwaway project root plus an open project, torn down afterwards."""
    from cellmcp.config import CONFIG
    from cellmcp.memory import store
    from cellmcp.registry import cache_clear
    from cellmcp.tools import memory_tools

    root = Path(tempfile.mkdtemp(prefix="cellmcp_test_"))
    from cellmcp.tools import _base

    active = _base.get_active_project()
    old = CONFIG.project_root
    CONFIG.project_root = root
    store.close_all()
    cache_clear()

    r = memory_tools.open_project(name="test_project", organism="mouse",
                                  description="pytest fixture")
    assert r["ok"], r
    pid = r["summary"]["project_id"]
    yield pid

    store.close_all()
    cache_clear()
    _base.set_active_project(active)
    CONFIG.project_root = old
    shutil.rmtree(root, ignore_errors=True)


@pytest.fixture()
def loaded(project, golden_path):
    """The golden dataset loaded into a fresh project."""
    from cellmcp.tools import io_tools

    r = io_tools.load_h5ad(path=str(golden_path), organism="mouse", label="raw",
                           project_id=project)
    assert r["ok"], r
    return project, r["dataset_id"]

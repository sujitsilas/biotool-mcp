"""MCP must reject unknown fields before SDK defaults trigger the wrong action."""

import asyncio
import json
from pathlib import Path

import pytest

from cellmcp.config import CONFIG
from cellmcp.server import build_server


@pytest.mark.parametrize("profile", ["compact", "general", "core", "full"])
def test_unknown_export_argument_prevents_write(monkeypatch, project, profile):
    monkeypatch.setattr(CONFIG, "profile", profile)
    app = build_server()
    compact = profile == "compact"
    tool = "export_project" if compact else "cell.export.report"
    field, value = ("kind", "methods") if compact else ("fmt", "html")
    root = CONFIG.project_dir(project)

    response = asyncio.run(app.call_tool(tool, {"format": value}))
    assert not response.is_error
    payload = json.loads(response.content[0].text)
    assert response.structured_content == payload
    assert not payload["ok"]
    error = payload["error"]
    assert error["code"] == "BAD_PARAM"
    assert "format" in error["message"]
    assert field in error["remedy"]
    assert not (root / "report.md").exists()

    retry = asyncio.run(app.call_tool(tool, {field: value}))
    result = json.loads(retry.content[0].text)
    assert result["ok"]
    path = Path(result["summary"]["path"])
    assert path == root / ("methods_draft.md" if compact else "report.html")
    assert path.is_file()


def test_unknown_preview_flag_prevents_project_creation(monkeypatch, tmp_path):
    monkeypatch.setattr(CONFIG, "project_root", tmp_path)
    monkeypatch.setattr(CONFIG, "profile", "compact")
    app = build_server()
    response = asyncio.run(app.call_tool("open_project", {
        "name": "preview", "dryrun": True, "output": "private-value",
    }))
    error = json.loads(response.content[0].text)["error"]
    assert "dryrun" in error["message"] and "output" in error["message"]
    assert "private-value" not in str(error)
    assert "dry_run" in error["remedy"]
    assert not any(tmp_path.iterdir())

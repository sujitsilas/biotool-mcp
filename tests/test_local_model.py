"""Offline protocol tests. No inference server, network, or executed tool calls."""

import json
from pathlib import Path
from types import SimpleNamespace

import pytest
import requests

from cellmcp.config import CONFIG


@pytest.fixture
def check(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "scripts"))
    import check_local_model

    return check_local_model


def _reply(name, args):
    call = {"type": "function", "function": {"name": name, "arguments": json.dumps(args)}}
    return {"choices": [{"message": {"tool_calls": [call]}}]}


def test_mock_local_endpoint(check, monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(CONFIG, "project_root", tmp_path)
    monkeypatch.setattr(CONFIG, "profile", "full")
    monkeypatch.setattr(CONFIG, "offline", False)
    seen = []

    def post(session, url, *, json, allow_redirects, timeout):
        assert url == "http://127.0.0.1:8080/v1/chat/completions"
        assert not session.trust_env and not session.auth and not session.proxies
        assert not allow_redirects and timeout[0] > 0
        assert str(tmp_path) not in str(json)
        assert json["model"] == "test-model"
        tools = {t["function"]["name"]: t["function"] for t in json["tools"]}
        assert "search_pubmed" not in tools
        assert set(tools["split_umap"]["parameters"]["required"]) == {"source", "split_by", "color"}
        name, prompt, expected = check.CASES[len(seen)]
        assert name in tools and prompt in json["messages"][-1]["content"]
        seen.append(name)
        return SimpleNamespace(status_code=200, json=lambda: _reply(name, expected))

    monkeypatch.setattr(requests.Session, "post", post)
    assert check.main(["--model", "test-model", "--port", "8080"]) == 0
    assert {"volcano_enrichment", "plot", "kmeans_heatmap", "split_umap", "cite"} <= set(seen)
    assert "No tools executed" in capsys.readouterr().out
    assert CONFIG.profile == "full" and not CONFIG.offline
    assert not list(tmp_path.iterdir())


def test_wrong_choices_and_invalid_arguments(check):
    schemas = {t["function"]["name"]: t["function"]["parameters"] for t in check.compact_tools()}
    valid = {"source": "art_cells", "split_by": "condition", "color": "cell_type"}

    def score(reply):
        return check.mismatch(reply, "split_umap", valid, schemas)

    assert not score(_reply("split_umap", valid))
    assert "selected plot" in score(_reply("plot", valid))
    assert "color" in score(_reply("split_umap", {**valid, "color": "sample"}))
    assert "dry_run" in score(_reply("split_umap", {**valid, "dry_run": True}))
    assert score(_reply("split_umap", {**valid, "color_mode": "invalid"}))
    assert score(_reply("split_umap", {**valid, "invented": 1}))
    assert score({"choices": [{"message": {"tool_calls": [{}, {}]}}]})
    assert score({"choices": []})


@pytest.mark.parametrize("response,code", [
    (SimpleNamespace(status_code=307), 2),
    (SimpleNamespace(status_code=200, json=lambda: {"choices": [{"message": {}}]}), 1),
    (None, 2),
])
def test_endpoint_failures(check, monkeypatch, response, code):
    calls = []

    def post(session, url, **kwargs):
        assert kwargs["allow_redirects"] is False
        calls.append(url)
        if response is None:
            raise requests.ConnectionError()
        return response

    monkeypatch.setattr(requests.Session, "post", post)
    assert check.main(["--model", "mock"]) == code
    assert len(calls) == (1 if code == 2 else len(check.CASES))


@pytest.mark.parametrize("args", [[], ["--model", "/local/path"], ["--model", "mock", "--port", "0"],
                                  ["--model", "mock", "--port", "1234@example.test"]])
def test_requires_model_and_numeric_loopback_port(check, args):
    with pytest.raises(SystemExit) as exc:
        check.main(args)
    assert exc.value.code == 2

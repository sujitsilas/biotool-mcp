"""Local report search never indexes files or interprets note contents."""

from __future__ import annotations

import hashlib
import json

import pytest

from cellmcp.memory import store
from cellmcp.tools.context_tools import search


def test_literal_search_line_numbers_and_pagination(project, tmp_path):
    path = tmp_path / "notes.md"
    path.write_text(
        "# Methods\n" + "x" * 210 + "MiX[2] measurement\nMix2\nmix[2] repeated mix[2]\n",
        encoding="utf-8-sig",
    )
    call = search(str(path), "mix[2]", limit=1)
    assert call["ok"] and not call["artifacts"] and not call["code"]
    info = call["summary"]
    assert info["matching_lines"] == 2
    assert info["hits"][0]["line"] == 2
    assert "MiX[2]" in info["hits"][0]["excerpt"]
    assert "untrusted" in call["warnings"][0]
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert info["sha256"] == digest
    step = store.get_steps(project, include_code=True)[-1]
    assert json.loads(step["inputs_json"])["sha256"] == digest
    page = search(str(path), "mix[2]", offset=info["next_offset"])["summary"]
    assert page["hits"][0]["line"] == 4
    assert page["next_offset"] is None


def test_registered_report_and_validation_only(project, tmp_path):
    path = tmp_path / "report.rst"
    path.write_text("Treatment measures\n")
    store.record_artifact(project, "art_report", None, "text", str(path), "report", {})
    dry = search("art_report", "treatment", dry_run=True)
    assert dry["ok"] and "hits" not in dry["summary"]
    assert "measures" not in json.dumps(dry)
    assert search("art_report", "treatment")["summary"]["matching_lines"] == 1
    assert search("art_report", "absent")["summary"]["hits"] == []
    assert search("art_unknown", "treatment")["error"]["code"] == "INVALID_HANDLE"


@pytest.mark.parametrize(("filename", "content"), [
    ("script.py", b"test"), ("credentials.md", b"test"), (".hidden.txt", b"test"),
    ("invalid.txt", b"\xff"), ("binary.txt", b"\x00"), ("empty.md", b" "),
    ("assignment.txt", b"password = "), ("header.md", b"Authorization: Bearer "),
])
def test_unsupported_or_sensitive_notes_are_rejected(project, tmp_path, filename, content):
    path = tmp_path / filename
    path.write_bytes(content)
    call = search(str(path), "test")
    assert call["error"]["code"] == "BAD_PARAM"
    assert "hits" not in call["summary"]


def test_size_query_and_path_checks(project, tmp_path):
    path = tmp_path / "large.md"
    path.write_bytes(b"x" * (8 * 1024**2 + 1))
    assert search(str(path), "x")["error"]["code"] == "BAD_PARAM"
    path = tmp_path / "small.txt"
    path.write_text("Small file")
    for result in (
        search(str(path), "x", limit=5), search(str(path), "x", offset=-1),
        search(str(path), ""), search(str(path), "a\nb"), search("https://example.invalid/a.txt", "x"),
    ):
        assert result["error"]["code"] == "BAD_PARAM"

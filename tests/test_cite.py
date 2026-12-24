"""Network-free PubMed simulations plus real, locally bundled bibliographic metadata."""

from __future__ import annotations

from pathlib import Path

import pytest
import requests

from cellmcp.config import CONFIG
from cellmcp.memory import store
from cellmcp.tools import cite_tools as cite

# Synthetic metadata with repeated tags, a continuation and status warnings.
SAMPLE = r"""PMID- 101
TI  - A & B: effects of 50%
      {exposure} on Z_1.
FAU - Example, First
AU  - Example F
CN  - Study Group
AID - 0001 [pii]
LID - 10.1234/test [doi]
JT  - Example Journal
DP  - 2024 May
RIN - Example Journal. PMID: 102
PT  - Retracted Publication
AB  - This abstract must stay out of the metadata.
      Include neither abstract nor affiliation.
AD  - Unpublished information.

PMID- 102
TI  - Retraction of A and B.
AU  - Editor A
TA  - Example J
DP  - 2025 Feb 2
ROF - Example Journal. PMID: 101
"""


@pytest.fixture(autouse=True)
def block_network(monkeypatch):
    monkeypatch.setattr(CONFIG, "offline", True)
    monkeypatch.setattr(
        cite.requests, "get", lambda *a, **k: pytest.fail("unexpected network call")
    )


def _read(project, result, suffix):
    assert result["ok"], result
    artifact = next(a for a in result["artifacts"] if a["path"].endswith(suffix))
    row = store.get_artifact(project, artifact["id"])
    assert row["step_id"] and row["kind"] == "text"
    return Path(row["path"]).read_text(encoding="utf-8")


def test_example_methods_are_reusable(project):
    result = cite.export(source="methods", project_id=project)
    nbib = _read(project, result, ".nbib")
    assert nbib.count("PMID- ") == result["summary"]["count"] == 12
    assert "Erratum (PMID 32094914)" in _read(project, result, ".bib")
    aid = result["summary"]["metadata_id"]
    chosen = cite.export(pmids=["37669147", "29409532", "37669147"], source=aid)
    assert chosen["summary"]["pmids"] == ["37669147", "29409532"]
    bib = _read(project, chosen, ".bib")
    assert bib.startswith("@article{pmid37669147,")
    assert "pages = {btad547}" in bib
    assert "doi = {10.1093/bioinformatics/btad547}" in bib
    assert "10.1186/s13059-017-1382-0" in bib
    assert "Wolf, F Alexander and Angerer, Philipp and Theis, Fabian J" in bib
    assert "https://pubmed.ncbi.nlm.nih.gov/29409532/" in _read(project, chosen, ".txt")
    assert chosen["summary"]["metadata_id"] != aid
    assert _read(project, result, ".nbib") == nbib


def test_local_nbib_and_flags(project, tmp_path):
    path = tmp_path / "records.nbib"
    path.write_text(SAMPLE, encoding="utf-8-sig")
    result = cite.export(source=str(path), allow_network=True)
    assert any("Retracted (PMID 102)" in w for w in result["warnings"])
    assert any("Retraction notice (PMID 101)" in w for w in result["warnings"])
    bib = _read(project, result, ".bib")
    assert r"A \& B: effects of 50\% \textbraceleft{}exposure\textbraceright{} on Z\_1." in bib
    assert "Example, First and {Study Group}" in bib
    assert "doi = {10.1234/test}" in bib
    assert "note = {Retracted (PMID 102)" in bib
    assert "https://pubmed.ncbi.nlm.nih.gov/102/" in _read(project, result, ".txt")
    nbib = _read(project, result, ".nbib")
    assert "AB  -" not in nbib and "affiliation" not in nbib and "Unpublished" not in nbib
    assert cite.export(pmids=["202"], source=str(path))["error"]["code"] == "NOT_FOUND"


@pytest.mark.parametrize(
    "raw",
    [
        "",
        "Bad text",
        "PMID- 123",
        "PMID- 001\nTI  - A.",
        "PMID- 1\n      x\nTI  - A.",
        SAMPLE + SAMPLE,
    ],
)
def test_invalid_records_rejected(project, tmp_path, raw):
    path = tmp_path / "bad.nbib"
    path.write_text(raw)
    result = cite.export(source=str(path))
    assert result["error"]["code"] == "BAD_PARAM"
    assert not result["artifacts"]


@pytest.mark.parametrize("pmids", [[], ["0"], ["-1"], ["001"], ["123,456"], ["1"] * 51])
def test_invalid_pmids(project, pmids):
    assert cite.export(pmids=pmids)["error"]["code"] == "BAD_PARAM"


def test_explicit_consent_and_offline_gate(project, monkeypatch):
    for fn, args in [(cite.search, {"query": "public"}), (cite.export, {"pmids": ["101"]})]:
        monkeypatch.setattr(CONFIG, "offline", True)
        assert fn(**args, allow_network=True)["error"]["code"] == "NETWORK_UNAVAILABLE"
        monkeypatch.setattr(CONFIG, "offline", False)
        assert fn(**args)["error"]["code"] == "CONFIRMATION_REQUIRED"
        assert fn(**args, allow_network=True, dry_run=True)["ok"]
    dry = cite.export(source="methods", dry_run=True)
    assert dry["summary"]["count"] == 12
    assert len(dry["summary"]["titles"]) == 12
    assert "PyDESeq2" in dry["summary"]["titles"]["37669147"]
    assert store.list_artifacts(project) == []


class _Response:
    status_code = 200

    def __init__(self, body):
        self.body = body.encode()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        pass

    def iter_content(self, size):
        yield self.body


def test_search_reorders_and_reuses_hits(project, monkeypatch):
    calls = []

    def get(url, **kwargs):
        assert url.startswith("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/")
        assert not kwargs["allow_redirects"]
        params = kwargs["params"]
        assert params["db"] == "pubmed"
        assert project not in str(params)
        calls.append(url.rsplit("/", 1)[-1])
        if url.endswith("esearch.fcgi"):
            assert params["term"] == "public" and params["retmax"] == "2"
            return _Response('{"esearchresult":{"count":"25","idlist":["102","101"]}}')
        assert params["id"] == "102,101" and params["rettype"] == "medline"
        return _Response(SAMPLE)

    monkeypatch.setattr(CONFIG, "offline", False)
    monkeypatch.setattr(cite.requests, "get", get)
    result = cite.search(query="public", limit=2, allow_network=True)
    assert result["ok"], result
    assert result["summary"]["total_matches"] == 25
    assert result["summary"]["pmids"] == ["102", "101"]
    assert result["next_suggested_tools"] == ["bio.cite.export"]
    monkeypatch.setattr(CONFIG, "offline", True)
    saved = cite.export(source=result["summary"]["metadata_id"], pmids=["102"])
    assert _read(project, saved, ".bib").count("@article") == 1
    assert calls == ["esearch.fcgi", "efetch.fcgi"]


def test_no_matches_and_network_errors(project, monkeypatch):
    monkeypatch.setattr(CONFIG, "offline", False)
    monkeypatch.setattr(
        cite.requests,
        "get",
        lambda *a, **k: _Response('{"esearchresult":{"count":"0","idlist":[]}}'),
    )
    result = cite.search("public", allow_network=True)
    assert result["summary"]["count"] == 0 and not result["artifacts"]

    def timeout(*args, **kwargs):
        raise requests.Timeout()

    monkeypatch.setattr(cite.requests, "get", timeout)
    assert cite.export(pmids=["101"], allow_network=True)["error"]["code"] == "NETWORK_UNAVAILABLE"
    monkeypatch.setattr(cite.requests, "get", lambda *a, **k: _Response("invalid"))
    assert cite.search("public", allow_network=True)["error"]["code"] == "NETWORK_UNAVAILABLE"

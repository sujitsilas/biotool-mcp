"""PubMed discovery and reproducible references from saved or freshly fetched metadata.

NCBI E-utilities: https://www.ncbi.nlm.nih.gov/sites/books/NBK25499/
PubMed field definitions: https://pubmed.ncbi.nlm.nih.gov/help/#pubmed-format
The bundled methods.nbib is a 2026-12-23 snapshot of selected public PubMed
records, restricted to _KEEP below. A matching title does not establish that
a method was used or that a particular claim is supported.
"""

from __future__ import annotations

import hashlib
import json
import re
import threading
import time
from dataclasses import dataclass
from pathlib import Path

import requests

from ..config import CONFIG
from ..errors import BadParam, ConfirmationRequired, NetworkUnavailable, NotFound
from ..memory import store
from ._base import Ctx, tool

_MAX_BYTES = 16 * 1024 * 1024
_MAX_RECORDS = 50
_PMID = re.compile(r"[1-9][0-9]{0,8}")
_GATE = threading.Lock()
_next_request = 0.0
_LINKS = {
    "RIN": "Retracted",
    "ROF": "Retraction notice",
    "RRI": "Retracted and republished",
    "RRF": "Republished after retraction",
    "ECI": "Expression of concern",
    "ECF": "Expression of concern notice",
    "EIN": "Erratum",
    "EFR": "Erratum notice",
    "CRI": "Corrected and republished",
    "CRF": "Corrected republication",
}
_KEEP = set("PMID TI JT TA DP DEP VI IP PG AID LID FAU AU CN PT PST PMC LR".split()) | set(_LINKS)
_TEX = str.maketrans(
    {
        **{c: "\\" + c for c in "&%$#_"},
        "\\": r"\textbackslash{}",
        "{": r"\textbraceleft{}",
        "}": r"\textbraceright{}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
    }
)


def _request(endpoint: str, allow_network: bool, **params: str) -> str:
    """Throttle per process. No redirects, arbitrary URLs, or project metadata."""
    global _next_request
    if CONFIG.offline:
        raise NetworkUnavailable(
            "Offline mode blocks PubMed.", remedy="Use bio.cite.export with a local .nbib source."
        )
    if allow_network is not True:
        raise ConfirmationRequired(
            "Contacting PubMed requires permission.",
            remedy="Review the exact public query or PMIDs with the user before setting allow_network=True.",
        )
    with _GATE:  # NCBI's unauthenticated ceiling is three requests per second per IP.
        time.sleep(max(0, _next_request - time.monotonic()))
        _next_request = time.monotonic() + 0.36
    try:
        with requests.get(
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}.fcgi",
            params={"db": "pubmed", **params, "tool": "biotool-mcp"},
            timeout=CONFIG.network_timeout_s,
            allow_redirects=False,
            stream=True,
        ) as response:
            if response.status_code != 200:
                raise NetworkUnavailable(f"PubMed returned HTTP {response.status_code}.")
            body = bytearray()
            for chunk in response.iter_content(65536):
                body.extend(chunk)
                if len(body) > _MAX_BYTES:
                    raise NetworkUnavailable(
                        "PubMed response exceeded 16 MiB. Request fewer records."
                    )
            return body.decode("utf-8-sig")
    except (requests.RequestException, UnicodeError) as exc:
        raise NetworkUnavailable(
            "Could not retrieve PubMed metadata. Try a local .nbib file."
        ) from exc


def _local(project_id: str, source: str) -> str:
    if source == "methods":
        path = Path(__file__).resolve().parents[1] / "knowledge" / "methods.nbib"
    else:
        artifact = store.get_artifact(project_id, source)
        path = Path(artifact["path"]) if artifact else CONFIG.resolve_input(source)
    if path.suffix.lower() not in {".nbib", ".txt"}:
        raise BadParam(
            "Provide a PubMed .nbib or .txt export, a metadata artifact ID or 'methods'."
        )
    try:
        if not path.is_file():
            raise NotFound("PubMed metadata file not found.")
        with path.open("rb") as f:
            raw = f.read(_MAX_BYTES + 1)
        if len(raw) > _MAX_BYTES:
            raise BadParam("PubMed file exceeds 16 MiB. Split the file first.")
        return raw.decode("utf-8-sig")
    except (OSError, UnicodeError) as exc:
        raise BadParam("Cannot read the PubMed file as UTF-8.") from exc


@dataclass
class _Article:
    fields: list[tuple[str, str]]

    def first(self, *keys: str) -> str:
        return next((v for key in keys for k, v in self.fields if k == key), "")

    @property
    def pmid(self) -> str:
        return self.first("PMID")

    @property
    def doi(self) -> str:
        return next(
            (
                v.split()[0]
                for k, v in self.fields
                if k in {"AID", "LID"} and re.fullmatch(r"10\.[0-9]{4,9}/\S+\s+\[doi\]", v, re.I)
            ),
            "",
        )

    @property
    def url(self) -> str:
        return f"https://pubmed.ncbi.nlm.nih.gov/{self.pmid}/"

    @property
    def pages(self) -> str:
        # Electronic-only articles can have a location ID in place of pagination.
        return self.first("PG") or next(
            (v for k, v in self.fields if k == "LID" and "[" not in v), ""
        )

    @property
    def flags(self) -> list[str]:
        flags = []
        for key, value in self.fields:
            if key in _LINKS:
                related = re.search(r"PMID:\s*([0-9]+)", value)
                flags.append(_LINKS[key] + (f" (PMID {related[1]})" if related else ""))
            elif key == "PT" and re.search(
                "retract|erratum|expression of concern|preprint", value, re.I
            ):
                flags.append(value)
        return list(dict.fromkeys(flags))

    def authors(self, bib: bool = False) -> str:
        names = []
        # FAU is followed by the abbreviated AU. Some publications have only AU.
        full = False
        for key, value in self.fields:
            if key == "AU" and full:
                full = False
                continue
            if key in {"FAU", "AU", "CN"}:
                full = key == "FAU"
                if bib:
                    value = value.translate(_TEX)
                    if key != "FAU":
                        value = "{" + value + "}"
                names.append(value)
        return (" and " if bib else " / ").join(names)

    def nbib(self) -> str:
        return "\n".join(f"{key:<4}- {value}" for key, value in self.fields)

    def text(self) -> str:
        parts = [
            self.authors(),
            self.first("TI"),
            self.first("JT", "TA"),
            self.first("DP", "DEP"),
            self.first("VI") + (f"({self.first('IP')})" if self.first("IP") else ""),
            self.pages,
            f"doi:{self.doi}" if self.doi else "",
            self.url,
        ]
        flags = f"[{', '.join(self.flags)}] " if self.flags else ""
        return flags + " · ".join(p for p in parts if p)

    def bibtex(self) -> str:
        year = re.search(r"[0-9]{4}", self.first("DP", "DEP"))
        fields = {
            "journal": self.first("JT", "TA"),
            "year": year[0] if year else "",
            "volume": self.first("VI"),
            "number": self.first("IP"),
            "pages": re.sub(r"(?<=\d)-(?=\d)", "--", self.pages),
            "pmid": self.pmid,
            "doi": self.doi,
            "url": self.url,
            "note": ", ".join(self.flags),
        }
        items = {
            "author": self.authors(bib=True),
            "title": "{" + self.first("TI").translate(_TEX) + "}",
        }
        items.update({k: v.translate(_TEX) for k, v in fields.items()})
        entry = ",\n".join(f"  {k} = {{{v}}}" for k, v in items.items() if v)
        return f"@article{{pmid{self.pmid},\n{entry}\n}}"


def _parse(raw: str) -> dict[str, _Article]:
    """Keep bibliographic fields in source order. Drop abstracts and affiliations."""
    articles: dict[str, _Article] = {}
    entry: list[tuple[str, str]] = []
    # PubMed right-pads tags to four characters. Six spaces introduce continuations.
    field = ""
    for line in raw.splitlines():
        if not line.strip():
            field = ""
            continue
        if line.startswith("      ") and field:
            if field == "PMID":
                raise BadParam("A PMID must occupy a single line.")
            if field in _KEEP:
                entry[-1] = (field, entry[-1][1] + " " + line.strip())
            continue
        if line[4:6] != "- ":
            raise BadParam("Expected a PubMed-format export with tagged lines such as 'PMID- 123'.")
        field, value = line[:4].strip(), line[6:].strip()
        if field == "PMID":
            if not _PMID.fullmatch(value) or value in articles:
                raise BadParam("Invalid or duplicate PMID in PubMed metadata.")
            entry = []
            articles[value] = _Article(entry)
        if not articles:
            raise BadParam("Each PubMed record must start with PMID.")
        if field in _KEEP:
            entry.append((field, value))
    if not articles or any(not a.first("TI") for a in articles.values()):
        raise BadParam("Each journal article must have a PMID and title.")
    return articles


def _records(ctx: Ctx, pmids: list[str], source: str, allow_network: bool) -> list[_Article]:
    local = bool(source)
    raw = (
        _local(ctx.project_id, source)
        if local
        else _request(
            "efetch",
            allow_network,
            id=",".join(pmids),
            retmode="text",
            rettype="medline",
        )
    )
    ctx.inputs.update(source=source or "PubMed", sha256=hashlib.sha256(raw.encode()).hexdigest())
    try:
        by_id = _parse(raw)
    except BadParam as exc:
        if local:
            raise
        raise NetworkUnavailable(
            "PubMed did not return usable journal metadata. Check the PMIDs."
        ) from exc
    ids = pmids or list(by_id)
    if len(ids) > _MAX_RECORDS:
        raise BadParam("Select at most 50 PMIDs per bibliography.")
    missing = [pid for pid in ids if pid not in by_id]
    if missing:
        raise NotFound("Missing requested PMIDs: " + ", ".join(missing))
    return [by_id[pid] for pid in ids]


def _save(ctx: Ctx, articles: list[_Article], *, bibliography: bool) -> None:
    ctx.summary.update(
        count=len(articles),
        pmids=[a.pmid for a in articles],
        preview=[
            {
                "pmid": a.pmid,
                "title": a.first("TI")[:180],
                "journal": a.first("TA", "JT"),
                "date": a.first("DP", "DEP"),
                "doi": a.doi,
                "url": a.url,
                "flags": a.flags,
            }
            for a in articles[:5]
        ],
    )
    for article in articles:
        if article.flags:
            ctx.warn(f"PMID {article.pmid} needs review: {', '.join(article.flags)}.")
        if not (article.authors() and article.first("JT", "TA") and article.first("DP", "DEP")):
            ctx.warn(f"PMID {article.pmid} has incomplete author, journal or date metadata.")
    if not articles or ctx.dry_run:
        return
    folder = ctx.outroot() / "references"
    folder.mkdir(exist_ok=True)
    stem = store.new_id("pubmed", 16)
    formats = [("nbib", "PubMed metadata", _Article.nbib)]
    if bibliography:
        formats.extend(
            [
                ("bib", "BibTeX references", _Article.bibtex),
                ("txt", "References with PubMed links", _Article.text),
            ]
        )
    for suffix, caption, render in formats:
        path = folder / f"{stem}.{suffix}"
        with path.open("x", encoding="utf-8") as f:
            f.write("\n\n".join(render(a) for a in articles) + "\n")
        aid = ctx.add_artifact("text", path, caption)
        if suffix == "nbib":
            ctx.summary["metadata_id"] = aid


@tool("bio.cite.search", category="cite", needs_network=True)
def search(
    query: str,
    limit: int = 5,
    allow_network: bool = False,
    project_id: str = "",
    dry_run: bool = False,
    seed: int = 0,
    *,
    ctx: Ctx,
) -> None:
    """Search PubMed by relevance and preserve a metadata snapshot for offline citation.

    Args:
        query: Public search terms only. Never include unpublished data or identifiers.
        limit: Number of results to save (1–50). Preview shows up to five.
        allow_network: Set true only with user permission to send these terms and retrieve hits.
        project_id: Defaults to the active project.
        dry_run: Preview the request without contacting PubMed or writing files.
        seed: Unused.
    """
    query = query.strip()
    if not 1 <= len(query) <= 1000 or not 1 <= limit <= _MAX_RECORDS:
        raise BadParam("Use 1–1000 public query characters and limit=1–50.")
    ctx.summary = {"provider": "PubMed", "limit": limit, "sort": "relevance"}
    if dry_run:
        ctx.summary.update(query=query, offline=CONFIG.offline)
        return
    body = _request(
        "esearch", allow_network, term=query, retmode="json", retmax=str(limit), sort="relevance"
    )
    try:
        result = json.loads(body)["esearchresult"]
        ids = result["idlist"]
        total = int(result["count"])
        if (
            not isinstance(ids, list)
            or len(ids) > limit
            or total < len(ids)
            or any(not _PMID.fullmatch(pid) for pid in ids)
        ):
            raise ValueError("invalid search results")
    except (ValueError, KeyError, TypeError) as exc:
        raise NetworkUnavailable("Invalid PubMed search response. Check the query.") from exc
    ctx.summary["total_matches"] = total
    if result.get("errorlist") or result.get("warninglist"):
        ctx.warn("PubMed reported query warnings. Check the search terms and returned titles.")
    articles = _records(ctx, ids, "", allow_network) if ids else []
    _save(ctx, articles, bibliography=False)
    if articles:
        ctx.suggest("bio.cite.export")


@tool("bio.cite.export", category="cite")
def export(
    pmids: list[str] | None = None,
    source: str = "",
    allow_network: bool = False,
    project_id: str = "",
    dry_run: bool = False,
    seed: int = 0,
    *,
    ctx: Ctx,
) -> None:
    """Export up to 50 PubMed articles as BibTeX, a linked text bibliography and .nbib.

    Args:
        pmids: PMID strings in citation order. Omit to export all records in a local source.
        source: Local PubMed .nbib or .txt path, search metadata_id, or 'methods' for
            the bundled examples. Use 'methods' and dry_run=True to browse their titles.
            Omit source to fetch PMIDs from PubMed.
        allow_network: Set true only with user permission to send these PMIDs when source is empty.
        project_id: Defaults to the active project.
        dry_run: Validate local metadata or preview the request. No network or output files.
        seed: Unused.
    """
    if pmids is not None and (
        not isinstance(pmids, list)
        or not 1 <= len(pmids) <= _MAX_RECORDS
        or any(not isinstance(p, str) or not _PMID.fullmatch(p) for p in pmids)
    ):
        raise BadParam("Supply 1–50 positive PMID strings, e.g. ['29409532'].")
    ids = list(dict.fromkeys(pmids or []))
    if not ids and not source:
        raise BadParam("Provide PMIDs or a local source.")
    if not source and dry_run:
        ctx.summary = {"provider": "PubMed", "pmids": ids, "offline": CONFIG.offline}
        return
    articles = _records(ctx, ids, source, allow_network)
    if source:
        ctx.warn("Local snapshot only. Check current PubMed records for corrections before citing.")
    _save(ctx, articles, bibliography=True)
    if source == "methods" and dry_run:
        ctx.summary["titles"] = {a.pmid: a.first("TI") for a in articles}

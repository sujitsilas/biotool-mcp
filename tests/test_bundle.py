"""Check that reports and result archives travel with their registered outputs."""

from __future__ import annotations

import hashlib
import json
import posixpath
import re
import sqlite3
import zipfile
from contextlib import closing
from pathlib import Path
from urllib.parse import unquote

from cellmcp.config import CONFIG
from cellmcp.memory import store
from cellmcp.tools import cite_tools, export_tools, figure_tools, table_tools


def _ok(result):
    assert result["ok"], result.get("error")
    return result["summary"]


def test_external_outputs_and_wal_snapshot(project, tmp_path):
    output = tmp_path / "review files (#1)"
    output.mkdir()
    store.set_output_dir(project, str(output))
    source = output / "source.csv"
    source.write_text("x,y,private\n2,1,sensitive1\n3,5,sensitive2\n2,2,sensitive3\n")
    _ok(table_tools.summarize(source=str(source), features=["x", "y"]))
    plot = _ok(figure_tools.plot(source=str(source), x="x", y="y"))
    panel = Path(plot["paths"]["pdf"]).parent
    (panel / "unrelated.csv").write_text("private")
    (panel / "scatter.txt").write_text("private")
    (panel / "stale.zip").write_text("earlier bundle")
    (panel / "notes.json").write_text("private")
    _ok(cite_tools.export(source="methods", pmids=["29409532"]))
    (output / "references" / "unrelated.bib").write_text("private")
    root = CONFIG.project_dir(project)
    (root / "tables" / "unregistered.tsv").write_text("private")
    (root / "runtimes" / "unrelated.txt").write_text("private")
    _ok(export_tools.notebook(path=str(output / "analysis.ipynb")))

    for fmt in ("md", "html"):
        summary = _ok(export_tools.report(fmt=fmt))
        assert summary["n_reference_files"] == 3
        original = Path(summary["path"]).read_text()
        assert "## References" in original and "BibTeX references" in original
        assert ".nbib" in original and "review%20files%20%28%231%29" in original
        if fmt == "html":
            assert '<a href="' in original and '<img alt="' in original

    conn = store.connect(project)
    conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")
    conn.execute("UPDATE project SET description='committed in WAL'")
    conn.commit()
    assert (root / "memory.db-wal").stat().st_size > 0
    planned = _ok(export_tools.bundle(dry_run=True))
    assert not Path(planned["would_write"]).exists()
    summary = _ok(export_tools.bundle())
    assert summary["n_missing"] == 0
    with zipfile.ZipFile(summary["path"]) as z:
        names = set(z.namelist())
        assert len(names) == planned["n_files"] == summary["n_files"]
        assert not any("unrelated" in n or "unregistered" in n for n in names)
        assert not any(n.endswith((".zip", ".h5ad", ".db-wal", ".db-shm")) for n in names)
        assert not {"scatter.txt", "notes.json", "source.csv"} & {Path(n).name for n in names}
        assert any(n.startswith("notebooks/") and n.endswith(".ipynb") for n in names)
        assert any(n.startswith("tables/") and n.endswith(".csv") for n in names)
        assert {Path(n).suffix for n in names if n.startswith("references/")} == {
            ".txt",
            ".bib",
            ".nbib",
        }
        manifest = json.loads(z.read("manifest.json"))
        assert manifest["project"]["project_id"] == project
        assert manifest["project"]["description"] == "committed in WAL"
        assert set(manifest["files"]) == names - {"manifest.json"}
        for name, metadata in manifest["files"].items():
            data = z.read(name)
            assert hashlib.sha256(data).hexdigest() == metadata["sha256"]
            assert len(data) == metadata["bytes"]
        folder = Path(manifest["artifacts"][plot["artifact_id"]]).parent
        for name in (
            "scatter.pdf",
            "scatter.svg",
            "scatter.png",
            "points.csv",
            "redraw.py",
            "points.json",
            "scatter.json",
        ):
            archive = (folder / name).as_posix()
            assert z.read(archive) == (panel / name).read_bytes()
        for file in (n for n in names if n.endswith(("report.md", "report.html"))):
            report = z.read(file).decode()
            links = re.findall(r'(?:href="|src="|\]\()([^")]+)', report)
            assert len(links) >= 7
            for target in links:
                path = posixpath.normpath(posixpath.join(posixpath.dirname(file), unquote(target)))
                assert path in names, target
        snapshot = tmp_path / "snapshot.db"
        snapshot.write_bytes(z.read("memory.db"))
        with closing(sqlite3.connect(snapshot)) as archived:
            assert archived.execute("PRAGMA integrity_check").fetchone()[0] == "ok"
            assert (
                archived.execute("SELECT count(*) FROM step").fetchone()[0] == manifest["n_steps"]
            )
            assert (
                archived.execute("SELECT description FROM project").fetchone()[0]
                == "committed in WAL"
            )


def test_bundles_do_not_collect_unrelated_files_or_clobber(project, tmp_path):
    root = CONFIG.project_dir(project)
    known = root / "objects" / "ds_test.h5ad"
    known.write_text("test object")
    store.upsert_dataset(
        project,
        "ds_test",
        parent_id=None,
        op="example",
        params={},
        path=str(known),
        n_obs=1,
        n_vars=1,
        x_state="counts",
    )
    (root / "objects" / "unrelated.h5ad").write_text("exclude")
    extra = tmp_path / "extra.txt"
    extra.write_text("separate")
    link = root / "tables" / "symlink.txt"
    link.symlink_to(extra)
    store.record_artifact(project, "art_link", None, "text", str(link), "skip link", {})
    store.record_artifact(project, "art_missing", None, "table", str(root / "missing.csv"), "", {})
    reused = root / "tables" / "reused.csv"
    reused.write_text("other project data")
    reused.with_suffix(".json").write_text('{"project_id":"other_project"}')
    store.record_artifact(project, "art_old", None, "table", str(reused), "", {})
    first = _ok(export_tools.bundle())
    with zipfile.ZipFile(first["path"]) as z:
        assert not any(name.endswith(".h5ad") for name in z.namelist())
        assert not any(name.endswith("symlink.txt") for name in z.namelist())
        assert not any(name.endswith("reused.csv") for name in z.namelist())
        assert set(json.loads(z.read("manifest.json"))["missing"]) == {
            "art_link",
            "art_missing",
            "art_old",
        }
    second = _ok(export_tools.bundle(include_objects=True))
    assert first["path"] != second["path"]
    with zipfile.ZipFile(second["path"]) as z:
        assert [n for n in z.namelist() if n.endswith(".h5ad")] == ["objects/ds_test.h5ad"]
        assert not any(n.endswith(".zip") for n in z.namelist())
    out = tmp_path / "existing.zip"
    out.write_bytes(b"preserve")
    assert export_tools.bundle(path=str(out))["error"]["code"] == "BAD_PARAM"
    assert out.read_bytes() == b"preserve"
    assert export_tools.report(path=str(known))["error"]["code"] == "BAD_PARAM"
    assert known.read_text() == "test object"


def test_unreadable_optional_environment_is_reported(project, monkeypatch, tmp_path):
    lock = tmp_path / "renv.lock"
    lock.write_text("unavailable")
    monkeypatch.setattr(export_tools.bridge, "R_DIR", tmp_path)
    original = Path.open

    def restricted(path, *args, **kwargs):
        if path == lock:
            raise PermissionError("sandbox")
        return original(path, *args, **kwargs)

    monkeypatch.setattr(Path, "open", restricted)
    planned = _ok(export_tools.bundle(dry_run=True))
    result = export_tools.bundle()
    summary = _ok(result)
    assert planned["n_missing"] == summary["n_missing"] == 1
    assert any("unreadable" in w for w in result["warnings"])
    with zipfile.ZipFile(summary["path"]) as z:
        assert "env/renv.lock" not in z.namelist()
        assert "env/renv.lock" in json.loads(z.read("manifest.json"))["missing"]

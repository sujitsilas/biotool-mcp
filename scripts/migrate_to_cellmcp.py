#!/usr/bin/env python
"""Move an existing skin-mcp installation over to cellmcp.

Three things carry the old name outside the source tree, and none of them are
touched by renaming the package:

  1. the project root, ~/.skinmcp -> ~/.cellmcp
  2. SKINMCP_* environment variables in an MCP host's launch config
  3. the server entry point, skin-mcp -> cell-mcp

The fourth -- `uns["skinmcp"]` inside every minted .h5ad -- needs nothing:
`registry.cellmcp_uns` reads the old key and migrates it the first time an
object is touched. That is deliberate. Rewriting thousands of .h5ad files to
change one dictionary key would be slow, would rewrite every byte, and would
fail halfway on a full disk.

Run with --apply to make changes; the default is a dry run.

    .venv/bin/python scripts/migrate_to_cellmcp.py
    .venv/bin/python scripts/migrate_to_cellmcp.py --apply
"""

from __future__ import annotations

import argparse
import json
import shutil
import time
from pathlib import Path

OLD_ROOT = Path.home() / ".skinmcp"
NEW_ROOT = Path.home() / ".cellmcp"
LMSTUDIO = Path.home() / ".lmstudio/apps/bionic/.internal/ng-mcp.json"

ENV_RENAMES = {
    "SKINMCP_PROJECT_ROOT": "CELLMCP_PROJECT_ROOT",
    "SKINMCP_PROFILE": "CELLMCP_PROFILE",
    "SKINMCP_OFFLINE": "CELLMCP_OFFLINE",
    "SKINMCP_DISABLE_R": "CELLMCP_DISABLE_R",
    "SKINMCP_RSCRIPT": "CELLMCP_RSCRIPT",
    "SKINMCP_DATA_DIR": "CELLMCP_DATA_DIR",
    "SKINMCP_MEMORY_BACKEND": "CELLMCP_MEMORY_BACKEND",
    "SKINMCP_ALLOW_ARROW_STRINGS": "CELLMCP_ALLOW_ARROW_STRINGS",
    "SKINMCP_TISSUE_PACK": "CELLMCP_TISSUE_PACK",
}


def migrate_project_root(apply: bool) -> list[str]:
    if not OLD_ROOT.exists():
        return [f"no {OLD_ROOT} — nothing to move"]
    if NEW_ROOT.exists():
        # Never merge two roots: the sqlite files would collide and the loser
        # would be a project registry pointing at objects it no longer owns.
        return [f"REFUSING: both {OLD_ROOT} and {NEW_ROOT} exist. "
                f"Merge or remove one by hand."]
    n = sum(1 for _ in OLD_ROOT.glob("proj_*"))
    if apply:
        OLD_ROOT.rename(NEW_ROOT)
    return [f"{'moved' if apply else 'would move'} {OLD_ROOT} -> {NEW_ROOT} ({n} projects)"]


def migrate_db_paths(apply: bool) -> list[str]:
    """Rewrite absolute paths stored inside each project's SQLite.

    Moving the project root is not enough: `dataset.path` and `artifact.path`
    hold absolute paths recorded at write time. Loading a handle still works —
    `registry.object_path()` recomputes it from the current root — but anything
    reading the stored path breaks, and the exported notebook's HANDLES dict
    points every entry at a file that is no longer there.
    """
    import sqlite3

    if not NEW_ROOT.exists():
        return ["no project root to fix"]
    out: list[str] = []
    for db in sorted(NEW_ROOT.glob("*/memory.db")):
        try:
            conn = sqlite3.connect(db)
        except sqlite3.Error as e:
            out.append(f"  {db.parent.name}: SKIPPED ({e})")
            continue
        n, skipped = 0, []
        # Every text column of every table, discovered rather than listed.
        # Enumerating them missed `run.result_json`, which carries the DE result
        # table paths -- so handles loaded fine and plotting a DE run died on a
        # FileNotFoundError pointing at the old root. Paths hide inside JSON
        # blobs (result_json, outputs_json, evidence_json) and inside recorded
        # `code`, and a schema that grows will hide more.
        try:
            tables = [r[0] for r in conn.execute(
                "SELECT name FROM sqlite_master WHERE type='table'")]
        except sqlite3.Error as e:
            out.append(f"  {db.parent.name}: SKIPPED ({e})")
            conn.close()
            continue
        for table in tables:
            try:
                cols = [r[1] for r in conn.execute(f"PRAGMA table_info({table})")  # noqa: S608
                        if (r[2] or "").upper().startswith(("TEXT", "VARCHAR", "CHAR"))
                        or not (r[2] or "")]
            except sqlite3.Error:
                skipped.append(table)
                continue
            for col in cols:
                try:
                    hits = conn.execute(
                        f'SELECT COUNT(*) FROM "{table}" WHERE "{col}" LIKE ?',  # noqa: S608
                        (f"%{OLD_ROOT}%",)).fetchone()[0]
                    if hits and apply:
                        conn.execute(
                            f'UPDATE "{table}" SET "{col}" = replace("{col}", ?, ?)',  # noqa: S608
                            (str(OLD_ROOT), str(NEW_ROOT)))
                    n += hits
                except sqlite3.Error:
                    skipped.append(f"{table}.{col}")
        if apply:
            conn.commit()
        conn.close()
        if n or skipped:
            note = f"  {db.parent.name}: {'rewrote' if apply else 'would rewrite'} {n} paths"
            if skipped:
                note += f"  (absent in this schema: {', '.join(skipped)})"
            out.append(note)
    return ["stored paths:", *out] if out else ["stored paths: nothing to fix"]


def migrate_lmstudio(apply: bool) -> list[str]:
    if not LMSTUDIO.is_file():
        return [f"no LM Studio config at {LMSTUDIO}"]
    try:
        data = json.loads(LMSTUDIO.read_text(encoding="utf-8"))
    except (OSError, ValueError) as e:
        return [f"could not read {LMSTUDIO}: {e}"]

    out: list[str] = []
    changed = False
    for s in data.get("servers", []):
        conn = s.get("connection") or {}
        if "skin-mcp" not in str(conn.get("command", "")) and s.get("name") != "skin-mcp":
            continue
        if s.get("name") == "skin-mcp":
            s["name"] = "cell-mcp"
            out.append("  name: skin-mcp -> cell-mcp")
            changed = True
        cmd = str(conn.get("command", ""))
        if cmd.endswith("/skin-mcp"):
            conn["command"] = cmd[: -len("skin-mcp")] + "cell-mcp"
            out.append(f"  command -> {conn['command']}")
            changed = True
        env = conn.get("env") or {}
        for old, new in ENV_RENAMES.items():
            if old in env:
                env[new] = env.pop(old)
                out.append(f"  env: {old} -> {new}")
                changed = True
        if env:
            conn["env"] = env

    if not changed:
        return ["LM Studio config: no skin-mcp entry to update"]
    if apply:
        backup = LMSTUDIO.with_suffix(f".json.bak-{time.strftime('%Y%m%d-%H%M%S')}")
        shutil.copy2(LMSTUDIO, backup)
        LMSTUDIO.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
        out.append(f"  written (backup: {backup.name})")
    return ["LM Studio config:", *out]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--apply", action="store_true", help="make changes (default: dry run)")
    args = ap.parse_args()

    print("APPLYING" if args.apply else "DRY RUN — nothing will be changed\n")
    for line in migrate_project_root(args.apply):
        print(line)
    print()
    for line in migrate_db_paths(args.apply):
        print(line)
    print()
    for line in migrate_lmstudio(args.apply):
        print(line)

    print("\n.h5ad objects need no migration: uns['skinmcp'] is read and converted "
          "on first touch (registry.cellmcp_uns).")
    if not args.apply:
        print("\nRe-run with --apply to make these changes.")
    print("\nAfter applying: reinstall (`uv pip install -e .`) and restart LM Studio.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

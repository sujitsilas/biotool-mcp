"""Build the public tool index from the same registrations used over MCP."""

from __future__ import annotations

import argparse
import inspect
from pathlib import Path

from cellmcp import compact
from cellmcp.config import Config
from cellmcp.server import build_server
from cellmcp.tools._base import REGISTRY
from cellmcp.tools.help_tools import CATEGORY_BLURB

ROOT = Path(__file__).resolve().parents[1]
TARGET = ROOT / "docs" / "tools.md"


def catalog() -> str:
    build_server("full")
    profiles = [Config(profile=p) for p in ("general", "core", "full")]
    counts = [sum(cfg.namespace_enabled(n) for n in REGISTRY) for cfg in profiles]
    categories = sorted({s.category for s in REGISTRY.values()})
    lines = [
        "# Tool catalog", "",
        "## Compact menu", "",
        f"The default exposes **{len(compact.TOOLS) + 1}** tasks offline. "
        "Online mode adds `search_pubmed` with a separate per-call permission check. "
        "Use [these short names](../src/cellmcp/compact.py) with the default profile. "
        "The implementation names appear in project history.", "",
        "| Compact tool | Purpose | Implementation |", "| --- | --- | --- |",
    ]
    for name, (target, _, description) in compact.TOOLS.items():
        suffix = " (online)" if name == "search_pubmed" else ""
        lines.append(f"| `{name}`{suffix} | {description} | `{target}` |")
    lines += [
        f"| `inspect_data` | {compact.inspect_data.__doc__} | `bio.data.inspect`, `bio.table.inspect` |",
        f"| `export_project` | {compact.export_project.__doc__} | `cell.export.*` |",
        "", "## Expanded profiles", "",
        f"BioTool MCP provides **{counts[0]}** tools in `general`, **{counts[1]}** in "
        f"`core` and **{counts[2]}** in `full`. These three profiles are cumulative.", "",
        "Follow a name to its implementation and argument documentation. "
        "In a project use `cell.help.explain_tool(tool_name=...)` for the live signature. "
        "The table shows the first profile that exposes each tool. "
        "Runtime availability also depends on installed packages and permissions.", "",
        " · ".join(f"[{c}](#{c})" for c in categories), "",
    ]
    for category in categories:
        lines += [f"## {category}", "", CATEGORY_BLURB[category], "",
                  "| Tool | First profile | Purpose |", "| --- | --- | --- |"]
        for name, spec in sorted(REGISTRY.items()):
            if spec.category != category:
                continue
            profile = next(c.profile for c in profiles if c.namespace_enabled(name))
            fn = inspect.unwrap(spec.fn)
            path = Path(inspect.getfile(fn)).relative_to(ROOT).as_posix()
            description = spec.summary.replace("|", r"\|").replace("\n", " ")
            lines.append(f"| [`{name}`](../{path}#L{fn.__code__.co_firstlineno}) "
                         f"| {profile} | {description} |")
        lines.append("")
    lines += ["Regenerate with `python scripts/tool_catalog.py` from the development environment.", ""]
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    rendered = catalog()
    if args.check:
        if TARGET.read_text(encoding="utf-8") != rendered:
            raise SystemExit("Run python scripts/tool_catalog.py and commit the updated catalog.")
    else:
        TARGET.parent.mkdir(exist_ok=True)
        TARGET.write_text(rendered, encoding="utf-8")

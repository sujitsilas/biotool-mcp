"""Every tool this server points at must exist.

`next_suggested_tools` is not documentation — it is the graph a small model
follows to decide what to do next, and `suggested_tool` on an error is the
recovery path. A name that no longer resolves sends the model to call something
that is not there, which it cannot diagnose and will usually retry.

This is a consolidation guard. Merging 126 tools down to ~40 rewrites these
strings constantly, and the ordinary test suite does not notice a stale one:
the tools still run, they just advertise somewhere that no longer exists. The
first plot merge left twelve dangling references and every test still passed.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from cellmcp.server import build_server
from cellmcp.tools._base import REGISTRY, TOOL_ROOTS

build_server()

SRC = Path(__file__).resolve().parents[1] / "src" / "cellmcp"
#: Any "cell.<ns>.<verb>" appearing in a string literal in the package.
REF = re.compile(rf'"((?:{"|".join(map(re.escape, TOOL_ROOTS))})\.[a-z_]+\.[a-z_]+)"')


def _refs() -> dict[str, list[str]]:
    found: dict[str, list[str]] = {}
    for p in sorted(SRC.rglob("*.py")):
        for name in REF.findall(p.read_text(encoding="utf-8")):
            found.setdefault(name, []).append(str(p.relative_to(SRC)))
    return found


def test_every_referenced_tool_exists():
    missing = {n: sorted(set(f)) for n, f in _refs().items() if n not in REGISTRY}
    assert not missing, (
        "these tool names are referenced but not registered — a model following "
        f"them calls something that does not exist:\n{missing}")


@pytest.mark.parametrize("name", sorted(REGISTRY))
def test_suggested_next_tools_resolve(name):
    spec = REGISTRY[name]
    src = Path(spec.fn.__wrapped__.__code__.co_filename).read_text(encoding="utf-8")
    # Only the suggestions inside this tool's own function body.
    start = src.find(f'@tool("{name.split(".", 1)[1]}"')
    if start < 0:
        start = src.find(f'@tool("{name}"')
    if start < 0:
        pytest.skip(f"cannot locate {name} in source")
    nxt = src.find("\n@tool(", start + 1)
    body = src[start: nxt if nxt > 0 else len(src)]
    for target in REF.findall(body):
        assert target in REGISTRY, f"{name} points at {target}, which is not registered"


def test_no_tool_suggests_itself():
    # A self-suggestion is how a small model gets stuck in a loop.
    for name, spec in REGISTRY.items():
        src = Path(spec.fn.__wrapped__.__code__.co_filename).read_text(encoding="utf-8")
        start = src.find(f'@tool("{name.split(".", 1)[1]}"')
        if start < 0:
            start = src.find(f'@tool("{name}"')
        if start < 0:
            continue
        nxt = src.find("\n@tool(", start + 1)
        body = src[start: nxt if nxt > 0 else len(src)]
        for m in re.finditer(r'ctx\.suggest\(([^()]*)\)', body):
            assert f'"{name}"' not in m.group(1), f"{name} suggests itself"

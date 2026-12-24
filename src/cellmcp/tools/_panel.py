"""Common output contract for standalone scientific figure workflows."""

from __future__ import annotations

import inspect
import json
import tempfile
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pandas as pd

from ..errors import BadParam
from ..returns import jsonable
from ..style.rcparams import PUB_PRINT, font_warning, style
from ._base import Ctx


def _draw(render, tables, settings, destination, kind):
    """This function also runs inside the exported standalone redraw script."""
    import matplotlib.pyplot as plt

    figure = render(tables, settings)
    try:
        figure.canvas.draw()
        paths = {}
        for fmt in ("pdf", "svg", "png"):
            path = destination / f"{kind}.{fmt}"
            figure.savefig(path, dpi=600, facecolor="white")
            paths[fmt] = str(path)
        return paths
    finally:
        plt.close(figure)


def _script(render: Callable, kind: str, tables: list[str], settings: dict) -> str:
    """Only server-owned renderer source is inserted. User inputs are JSON data."""
    preset = {**PUB_PRINT, "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"]}
    return f'''"""Run with Python, NumPy, pandas and matplotlib. Input CSVs stay unchanged."""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import pandas as pd

STYLE = json.loads({json.dumps(preset)!r})
SETTINGS = json.loads({json.dumps(settings, allow_nan=False)!r})
TABLES = {tables!r}


{inspect.getsource(render)}
{inspect.getsource(_draw)}
if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    frames = {{k: pd.read_csv(root / (k + ".csv"), dtype=str, keep_default_na=False) for k in TABLES}}
    out = Path(tempfile.mkdtemp(prefix="redraw_", dir=root))
    with matplotlib.rc_context(STYLE):
        _draw({render.__name__}, frames, SETTINGS, out, {kind!r})
'''


def save_panel(ctx: Ctx, kind: str, render: Callable, tables: dict[str, pd.DataFrame],
               settings: dict[str, Any], caption: str) -> None:
    """Render once, then register the figure, data and independent redraw together."""
    if ctx.dry_run:
        return
    if not kind.isidentifier() or any(not k.isidentifier() or k == kind for k in tables):
        raise ValueError("Use distinct internal identifiers for figure and tables.")
    settings = jsonable(settings, float_digits=None)
    if warning := font_warning():
        ctx.warn(warning)
    script = _script(render, kind, list(tables), settings)
    directory = Path(tempfile.mkdtemp(prefix=f"{kind}_", dir=ctx.figdir("panels")))
    try:
        with style("publication"):
            paths = _draw(render, tables, settings, directory, kind)
    except ValueError as exc:
        raise BadParam(f"Cannot render {kind} with these settings. {exc}") from exc
    redraw = directory / "redraw.py"
    redraw.write_text(script, encoding="utf-8")
    for name, frame in tables.items():
        frame.to_csv(directory / f"{name}.csv", index=False, mode="x")
    meta = {"inputs": ctx.inputs, "settings": settings, "seed": ctx.seed,
            "tables": list(tables), "warnings": ctx.warnings}
    aid = ctx.add_artifact("figure", paths["pdf"], caption, meta)
    ids = {name: ctx.add_artifact("table", directory / f"{name}.csv", name.replace("_", " "),
                                  {"figure": aid}) for name in tables}
    ctx.add_artifact("text", redraw, "Standalone redraw script")
    ctx.outputs["panel"] = ctx.summary.copy()
    ctx.summary.update(artifact_id=aid, paths={**paths, "script": str(redraw)},
                       tables=ids, directory=str(directory))
    # Notebook uses the installed renderer and the recorded data, never an editable script.
    ctx.code = (
        "from pathlib import Path\n"
        "from cellmcp.tools._panel import redraw_panel\n"
        f"from {render.__module__} import {render.__name__}\n"
        f"redraw_panel({render.__name__}, Path({str(directory)!r}), "
        f"{kind!r}, {list(tables)!r}, {settings!r})\n"
    )
    ctx.suggest("cell.export.report", "cell.export.bundle")


def redraw_panel(render: Callable, root: Path, kind: str, names: list[str], settings: dict):
    """Replay a panel into a fresh directory, leaving its original files intact."""
    frames = {k: pd.read_csv(root / (k + ".csv"), dtype=str, keep_default_na=False)
              for k in names}
    out = Path(tempfile.mkdtemp(prefix="redraw_", dir=root))
    with style("publication"):
        return _draw(render, frames, settings, out, kind)

"""Exercise the default tool menu over stdio with three synthetic figure inputs."""

from __future__ import annotations

import asyncio
import json
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from mcp import ClientSession, StdioServerParameters, stdio_client


def inputs(root: Path) -> dict[str, str]:
    """Write synthetic data to a fresh folder. No reference files or downloads needed."""
    data = Path(tempfile.mkdtemp(prefix="inputs_", dir=root))
    rng = np.random.default_rng(17)
    genes = [f"G{i:04}" for i in range(1, 1501)]
    effect = rng.normal(0, 0.28, len(genes))
    effect[:120] += np.repeat([1.25, 1.7, -1.25, -1.7], 30)
    strength = np.maximum(0, np.abs(effect) - 0.4)
    adjusted = 10.0 ** -(strength ** 1.7 * rng.uniform(1.1, 3.8, len(genes)) + rng.uniform(0, 1, len(genes)))
    pd.DataFrame({"gene": genes, "lfc": effect, "padj": adjusted}).to_csv(data / "de.csv", index=False)
    with (data / "sets.gmt").open("w", encoding="utf-8") as stream:
        for i, label in enumerate(("Matrix assembly", "Cell adhesion", "Vesicle transport",
                                   "Lipid metabolism", "RNA processing", "Cell division",
                                   "Protein folding", "Chromatin organization")):
            start = 15 * i
            members = genes[start:start + 15] + genes[200 + start:210 + start]
            stream.write("\t".join([label, "Synthetic gene set", *members]) + "\n")
    profiles = [[2, 5, 8, 6, 4], [2, 2, 3, 6, 9], [7, 5, 3, 2, 4], [4, 8, 5, 3, 3]]
    values = np.repeat(profiles, 30, axis=0) + rng.normal(0, 0.5, (120, 5))
    means = pd.DataFrame(values, columns=["Day 0", "Day 1", "Day 3", "Day 7", "Day 14"])
    means.insert(0, "gene", genes[:120])
    means.to_csv(data / "means.csv", index=False)
    # Simulated coordinates only. No UMAP fit or biological inference.
    cells = []
    for group in ("Control", "Treated"):
        for i, (x, y) in enumerate([(-3, 2), (1, 3), (-1, -1.5), (3.5, -1)]):
            n = 140 + (group == "Treated") * (i - 1) * 34
            u, v = rng.normal(size=(2, n))
            cells.append(pd.DataFrame({"UMAP1": x + 0.75 * u,
                                       "UMAP2": y + 0.48 * v + 0.24 * u ** 2,
                                       "condition": group, "type": "Type " + "ABCD"[i]}))
    pd.concat(cells).to_csv(data / "cells.csv", index=False)
    return {p.stem: str(p) for p in data.iterdir()}


async def run(root: Path) -> dict:
    root = root.resolve()
    paths = inputs(root)
    server = StdioServerParameters(
        command=sys.executable,
        args=["-m", "cellmcp.server", "--offline", "--project-root", str(root),
              "--log-level", "WARNING"],
    )
    async with stdio_client(server) as streams, ClientSession(*streams) as session:
        info = await session.initialize()
        tools = (await session.list_tools()).tools
        menu = [{"name": t.name, "description": t.description, "parameters": t.input_schema}
                for t in tools]
        names = {t.name for t in tools}

        async def call(name, /, **arguments):
            response = await session.call_tool(name, arguments)
            if response.is_error:
                raise RuntimeError(response.content[0].text)
            result = json.loads(response.content[0].text)
            if not result["ok"]:
                raise RuntimeError(f"{name} failed: {result['error']}")
            if set(result.get("next_suggested_tools", [])) - names:
                raise RuntimeError("Response refers to unavailable tools")
            return result["summary"]

        project = await call("open_project", name="Synthetic figures")
        await call("inspect_data", source=paths["de"])
        volcano = await call("volcano_enrichment", source=paths["de"], test="Treated",
                             reference="Control", library=paths["sets"])
        heatmap = await call("kmeans_heatmap", source=paths["means"], library=paths["sets"],
                             background=paths["de"])
        umap = await call("split_umap", source=paths["cells"], split_by="condition", color="type")
        draft = await call("export_project", kind="methods")
        # Select the SciPy methods record used by the enrichment tests.
        refs = await call("cite", source="methods", pmids=["32015543"])
        notebook = await call("export_project", kind="notebook")
        report = await call("export_project", kind="report")
        bundle = await call("export_project", kind="bundle")
        return {
            "server": info.server_info.name, "tools": len(names),
            "menu_bytes": len(json.dumps(menu, separators=(",", ":")).encode()),
            "project": project["root"], "inputs": paths,
            "volcano": volcano, "heatmap": heatmap, "umap": umap,
            "methods": draft["path"], "references": refs["pmids"],
            "notebook": notebook["files"][0], "report": report["path"],
            "bundle": bundle["path"],
        }


if __name__ == "__main__":
    folder = Path(tempfile.mkdtemp(prefix="biotool-figures-"))
    sys.stdout.write(json.dumps(asyncio.run(run(folder)), indent=2) + "\n")

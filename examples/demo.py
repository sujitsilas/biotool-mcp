"""Run a synthetic project through a real offline MCP subprocess, with no lab input."""

from __future__ import annotations

import asyncio
import json
import sys
import tempfile
from pathlib import Path

from mcp import ClientSession, StdioServerParameters, stdio_client


async def run(root: Path) -> dict:
    server = StdioServerParameters(
        command=sys.executable,
        args=["-m", "cellmcp.server", "--offline", "--profile", "general",
              "--project-root", str(root), "--no-r", "--log-level", "WARNING"],
    )
    async with stdio_client(server) as streams, ClientSession(*streams) as session:
        info = await session.initialize()
        tools = {t.name for t in (await session.list_tools()).tools}

        async def call(tool, **params):
            response = await session.call_tool(tool, params)
            result = json.loads(response.content[0].text)
            if not result["ok"]:
                raise RuntimeError(f"{tool} failed: {result['error']}")
            return result["summary"]

        project = await call("cell.memory.open_project", name="Synthetic assay")
        source = str(Path(__file__).resolve().with_name("measurements.csv"))
        await call("bio.data.inspect", path=source)
        inventory = await call("bio.table.inspect", source=source)
        fields = dict(source=source, features=["activity", "concentration", "signal"],
                      group_by="condition")
        await call("bio.table.summarize", **fields)
        comparison = await call("bio.table.compare", **fields, sample_id="sample",
                                group_a="treated", group_b="control")
        pca = await call("bio.table.pca", **fields, sample_id="sample")
        pc1, pc2 = pca["explained_variance_ratio"]
        figure = await call("bio.figure.plot", source=pca["scores"], x="PC1", y="PC2",
                            group="condition", group_order=["control", "treated"],
                            id_column="sample", x_label=f"PC1 ({pc1:.1%})", y_label=f"PC2 ({pc2:.1%})")
        draft = await call("cell.export.methods_paragraph")
        # This synthetic example uses SciPy. Check the linked correction before citing.
        refs = await call("bio.cite.export", source="methods", pmids=draft["candidate_pmids"])
        notebook = await call("cell.export.notebook")
        report = await call("cell.export.report")
        archive = await call("cell.export.bundle")
        return {
            "server": info.server_info.name, "tools": len(tools),
            "project": project["root"], "samples": inventory["n_rows"],
            "comparisons": comparison["n_tested"], "figure": figure["paths"]["pdf"],
            "references": refs["pmids"], "notebook": notebook["files"][0],
            "report": report["path"], "bundle": archive["path"],
        }


if __name__ == "__main__":
    root = Path(tempfile.mkdtemp(prefix="biotool-demo-"))
    sys.stdout.write(json.dumps(asyncio.run(run(root)), indent=2) + "\n")

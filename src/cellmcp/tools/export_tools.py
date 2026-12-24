"""`cell.export.*` — notebook, report, bundle, methods draft.

Reproducibility is the product. `notebook` assembles every logged `step.code`
into a linear, executable document with handles resolved to real file paths, so
the exported notebook regenerates the results without the MCP server in the
loop. If a result cannot be regenerated from that notebook, it is a bug.
"""

from __future__ import annotations

import hashlib
import html
import json
import os
import sqlite3
import tempfile
import zipfile
from contextlib import closing
from pathlib import Path
from typing import Any
from urllib.parse import quote

from ..config import CONFIG
from ..errors import BadParam
from ..memory import recall, store
from ..runtimes import bridge, python_manifest
from ._base import Ctx, tool

R_TOOLS = ("deseq2_r", "milo_r", "cellchat", "scdblfinder", "estimate_ambient",
           "exec_r", "seurat_rds")


def _is_r_step(tool_name: str) -> bool:
    return any(t in tool_name for t in R_TOOLS)


def _comment_out(code: str, why: str) -> str:
    return why + "\n" + "\n".join(f"# {ln}" for ln in code.splitlines())


def _step_code(step: dict[str, Any]) -> str:
    """Build one runnable cell: bind `adata` from the step's input, run, rebind.

    Without this the cells are orphans — each tool's code operates on `adata`,
    but nothing in the notebook ever binds it. The step rows record which handle
    went in and which came out, so the exporter can stitch the chain together.
    """
    ins = json.loads(step.get("inputs_json") or "{}") or {}
    outs = json.loads(step.get("outputs_json") or "{}") or {}
    params = json.loads(step.get("params_json") or "{}") or {}
    code = step["code"]

    if _is_r_step(step["tool"]):
        return _comment_out(
            code,
            "# This step ran in the local R runtime. Reproduce it with\n"
            "#   cell.runtime.exec_r(script_id=..., params=...)\n"
            "# or use the .Rmd export, which records the R commands as comments.")
    if outs.get("code_executable") is False:
        return _comment_out(code, "# Reference only — see the note below.")

    in_id = ins.get("dataset_id") or params.get("dataset_id")
    out_id = outs.get("dataset_id")
    head, tail = [], []
    if in_id and isinstance(in_id, str) and in_id.startswith("ds_"):
        head.append(f"adata = load({in_id!r})")
    if out_id and out_id != in_id:
        tail.append(f"# -> {out_id}"
                    + (f"   (server handle; reload with load({out_id!r}))" if out_id else ""))
    return "\n".join([*head, code.rstrip(), *tail]) + "\n"


def _params_cell(project_id: str) -> str:
    """A params cell with every handle resolved to a real path — no MCP calls."""
    proj = store.get_project(project_id) or {}
    ds = store.list_datasets(project_id)
    params = store.list_params(project_id)
    lines = [
        "# ─── Resolved parameters ───────────────────────────────────────────────",
        "# Every dataset handle below is a real file path. This notebook does not",
        "# call the MCP server; it re-runs the analysis directly.",
        "from pathlib import Path",
        "import numpy as np, pandas as pd",
        *(["import anndata as ad, scanpy as sc"] if ds else []),
        "import matplotlib.pyplot as plt",
        "",
        "# The figure style layer. Ad-hoc plotting recorded by cell.plot.custom",
        "# calls style()/savefig()/PAL, so the notebook has to bind them or those",
        "# cells raise NameError on the first figure.",
        "from cellmcp.style.rcparams import style, savefig",
        "from cellmcp.style import palettes as PAL",
        "",
        f"PROJECT_ID = {project_id!r}",
        f"PROJECT_ROOT = Path({str(CONFIG.project_dir(project_id))!r})",
        f"ORGANISM = {proj.get('organism')!r}",
        # OUTDIR is where figures actually go -- beside the data, not under the
        # project dir -- and it is what exec'd plot code writes to. Omitting it
        # was why every recorded custom figure died on NameError.
        f"OUTDIR = Path({str(store.get_output_dir(project_id) or CONFIG.project_dir(project_id))!r})",
        "FIGDIR = OUTDIR / 'figures'",
        "TABLEDIR = OUTDIR / 'tables'",
        "",
        "HANDLES = {",
    ]
    for d in ds:
        alias = f"  # {d['label']!r}" if d.get("label") else ""
        lines.append(f"    {d['dataset_id']!r}: {d['path']!r},{alias}")
    lines.append("}")
    if params:
        lines += ["", "PARAMS = {"]
        for p in params:
            lines.append(f"    {p['name']!r}: {p['value']!r},  # {p['scope']!r}: "
                         f"{(p.get('rationale') or '')[:60]!r}")
        lines.append("}")
    lines += ["", "def load(handle):",
              '    """Resolve a biotool-mcp handle to an AnnData."""',
              "    return ad.read_h5ad(HANDLES[handle])", ""]
    return "\n".join(lines)


def _header_md(project_id: str) -> str:
    proj = store.get_project(project_id) or {}
    m = python_manifest.full_manifest()
    pkgs = m["python"]["packages"]
    keep = ("scanpy", "anndata", "numpy", "scipy", "pandas", "pydeseq2", "harmonypy",
            "gseapy", "leidenalg", "matplotlib", "biotool-mcp")
    ver = "\n".join(f"| `{k}` | {pkgs[k]} |" for k in keep if k in pkgs)
    r = bridge.runtime_status()
    return (
        f"# {proj.get('name', project_id)}\n\n"
        f"Exported from **biotool-mcp** on {store.now()}.\n\n"
        f"- **project_id**: `{project_id}`\n"
        f"- **organism**: {proj.get('organism')}\n"
        f"- **created**: {proj.get('created_at')}\n\n"
        f"{proj.get('description') or ''}\n\n"
        + (f"## Experimental design\n\n{proj['design_notes']}\n\n"
           if proj.get("design_notes") else "")
        + f"## Session info\n\n| package | version |\n|---|---|\n"
          f"| python | {m['python']['version']} |\n{ver}\n\n"
          f"R runtime: `{r['backend']}` (available={r['available']}); "
          f"Python: uv.\n\n"
          f"Pins: {m['pinned']}\n"
    )


@tool("cell.export.notebook", category="export",
      summary="Assemble every logged step into a runnable .ipynb / .Rmd.")
def notebook(fmt: str = "ipynb", include_steps: list[int] | None = None, path: str = "",
             skip_failed: bool = True, project_id: str = "", dry_run: bool = False,
             seed: int = 0, *, ctx: Ctx) -> None:
    """Export recorded code and reference steps as a notebook.

    Each step becomes a markdown cell (tool, timestamp, recorded rationale)
    followed by its recorded code where available. Check local paths and review
    all generated code before execution. Some steps are reference comments.

    Args:
        fmt: "ipynb", "rmd", or "both".
        include_steps: Specific step_ids. Empty = every successful step.
        path: Output path. Empty = {project}/notebooks/analysis.{ext}.
        skip_failed: Omit steps that failed.
        project_id: Defaults to the active project.
        dry_run: Report the step count and target path.
        seed: Unused.
    """
    if fmt not in ("ipynb", "rmd", "both"):
        raise BadParam("fmt must be ipynb|rmd|both")
    steps = store.all_steps_for_export(ctx.project_id) if skip_failed else \
        store.get_steps(ctx.project_id, limit=10000, include_code=True)
    if include_steps:
        want = set(int(x) for x in include_steps)
        steps = [s for s in steps if int(s["step_id"]) in want]
    steps = [s for s in steps if (s.get("code") or "").strip()
             and not json.loads(s["params_json"]).get("dry_run")]

    nb_dir = CONFIG.ensure_project_dirs(ctx.project_id) / "notebooks"
    targets = {}
    for kind, suffix in (("ipynb", ".ipynb"), ("rmd", ".Rmd")):
        if fmt not in {kind, "both"}:
            continue
        dest = path
        if path and fmt == "both":
            if Path(path).suffix.lower() not in {".ipynb", ".rmd"}:
                raise BadParam("For both formats, provide an .ipynb or .Rmd file name.")
            dest = str(Path(path).with_suffix(suffix))
        targets[kind] = _export_path(dest, nb_dir / f"analysis{suffix}")
    ann = {a["dataset_id"]: a for a in store.get_annotations(ctx.project_id)}
    if dry_run:
        ctx.summary = {"n_steps": len(steps), "formats": fmt,
                       "target_dir": str(nb_dir)}
        return
    if not steps:
        ctx.warn("No steps carry reproducing code yet. Run some analysis first.")

    made = []
    if fmt in ("ipynb", "both"):
        made.append(_write_ipynb(ctx, steps, targets["ipynb"], ann))
    if fmt in ("rmd", "both"):
        made.append(_write_rmd(ctx, steps, targets["rmd"]))

    n_r = sum(1 for s in steps if _is_r_step(s["tool"]))
    if n_r:
        ctx.warn(f"{n_r} steps ran through the R bridge. In the .ipynb they appear as "
                 f"documented placeholders naming the vetted script and its params — rerun "
                 f"them with cell.runtime.exec_r, or use the .Rmd export, which includes "
                 f"the recorded R commands as comments.")
    ctx.summary = {"files": made, "n_steps": len(steps), "n_r_steps": n_r}
    ctx.suggest("cell.export.report", "cell.export.bundle")


def _write_ipynb(ctx: Ctx, steps: list[dict[str, Any]], p: Path,
                 ann: dict[str, Any]) -> str:
    import nbformat as nbf

    nb = nbf.v4.new_notebook()
    cells = [nbf.v4.new_markdown_cell(_header_md(ctx.project_id)),
             nbf.v4.new_code_cell(_params_cell(ctx.project_id))]
    for s in steps:
        params = json.loads(s.get("params_json") or "{}")
        keep = {k: v for k, v in params.items()
                if k not in ("project_id", "dry_run") and v not in (None, "", [], {})}
        md = [f"## step {s['step_id']} — `{s['tool']}`", "",
              f"*{s['started_at']}  ·  {s['duration_s']:.2f}s*", ""]
        if keep:
            md += ["```json", json.dumps(keep, indent=2, default=str)[:900], "```", ""]
        out = json.loads(s.get("outputs_json") or "{}")
        if out.get("dataset_id"):
            a = ann.get(out["dataset_id"])
            if a and a.get("rationale"):
                md += [f"> **Recorded rationale:** {a['rationale']}", ""]
        cells.append(nbf.v4.new_markdown_cell("\n".join(md)))
        cells.append(nbf.v4.new_code_cell(_step_code(s)))

    nb["cells"] = cells
    nb["metadata"] = {"kernelspec": {"name": "python3", "display_name": "Python 3",
                                     "language": "python"},
                      "language_info": {"name": "python"},
                      "cellmcp": {"project_id": ctx.project_id, "exported_at": store.now()}}
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("x", encoding="utf-8") as f:
        nbf.write(nb, f)
    ctx.add_artifact("notebook", p, caption="executable analysis notebook")
    return str(p)


def _write_rmd(ctx: Ctx, steps: list[dict[str, Any]], p: Path) -> str:
    proj = store.get_project(ctx.project_id) or {}
    out = [
        "---",
        f'title: {json.dumps(proj.get("name", ctx.project_id))}',
        f'date: "{store.now()}"',
        "output: html_document",
        "---",
        "",
        "```{r setup, include=FALSE}",
        "library(reticulate)",
        "knitr::opts_chunk$set(echo = TRUE, warning = FALSE, message = FALSE)",
        "```",
        "",
        _header_md(ctx.project_id),
        "",
        "```{python params}",
        _params_cell(ctx.project_id),
        "```",
        "",
    ]
    for s in steps:
        out += [f"## step {s['step_id']} — `{s['tool']}`", "",
                f"*{s['started_at']} · {s['duration_s']:.2f}s*", ""]
        if _is_r_step(s["tool"]):
            out += ["```{r}", "# R-bridge step; see runtimes/r/scripts/",
                    *[f"# {ln}" for ln in s["code"].splitlines()], "```", ""]
        else:
            out += ["```{python}", _step_code(s), "```", ""]
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("x", encoding="utf-8") as f:
        f.write("\n".join(out))
    ctx.add_artifact("notebook", p, caption="R Markdown analysis document")
    return str(p)


def _export_path(path: str, default: Path) -> Path:
    """Preserve earlier reports and bundles, including unrelated user files."""
    if path:
        p = Path(path).expanduser()
        if p.suffix.lower() != default.suffix.lower():
            raise BadParam(f"Use a {default.suffix} filename.")
        if p.exists() or p.is_symlink():
            raise BadParam("The export path is in use. Choose a new filename.")
        return p.absolute()
    if default.exists() or default.is_symlink():
        default = default.with_stem(store.new_id(default.stem))
    return default.absolute()


def _link(target: Path, report: Path) -> str:
    """Link locally and in extracted archives, including spaces in filenames."""
    try:
        return quote(Path(os.path.relpath(target, report.parent)).as_posix())
    except ValueError:  # a different Windows volume
        return target.absolute().as_uri()


@tool("cell.export.report", category="export",
      summary="Project narrative with figures, tables, citations, decisions and failed steps.")
def report(fmt: str = "md", path: str = "", include_figures: bool = True,
           project_id: str = "", dry_run: bool = False, seed: int = 0, *, ctx: Ctx) -> None:
    """Write the human-readable project narrative.

    Args:
        fmt: "md" or "html".
        path: Output path. Empty = {project}/report.{ext}.
        include_figures: Embed figure links inline.
        project_id: Defaults to the active project.
        dry_run: Report the target path only.
        seed: Unused.
    """
    if fmt not in ("md", "html"):
        raise BadParam("fmt must be md|html")
    root = CONFIG.ensure_project_dirs(ctx.project_id)
    p = _export_path(path, root / f"report.{fmt}")
    if dry_run:
        ctx.summary = {"would_write": str(p)}
        return

    anns = store.get_annotations(ctx.project_id, include_superseded=True)
    decs = store.get_decisions(ctx.project_id, limit=500)
    notes = store.get_notes(ctx.project_id, limit=500)
    steps = store.get_steps(ctx.project_id, limit=5000)
    figs = store.list_artifacts(ctx.project_id, kind="figure", limit=-1)
    tables = store.list_artifacts(ctx.project_id, kind="table", limit=-1)
    references = store.connect(ctx.project_id).execute(
        "SELECT a.* FROM artifact a JOIN step s ON s.step_id = a.step_id "
        "WHERE a.project_id = ? AND s.tool LIKE 'bio.cite.%' AND s.ok = 1 "
        "ORDER BY a.step_id DESC, a.path", (ctx.project_id,),
    ).fetchall()
    html_links: dict[str, str] = {}

    def link(row: sqlite3.Row | dict[str, Any], image: bool = False) -> str:
        target = Path(row["path"])
        if image and target.with_suffix(".png").is_file():
            target = target.with_suffix(".png")
        url = _link(target, p)
        key = row["artifact_id"]
        md_link = f"{'!' if image else ''}[{key}]({url})"
        label, href = html.escape(key), html.escape(url)
        html_links[html.escape(md_link)] = (
            f'<img alt="{label}" src="{href}">' if image and target.suffix == ".png"
            else f'<a href="{href}">{label}</a>'
        )
        return md_link

    warn_steps = [s for s in steps if not s["ok"]]
    md = [_header_md(ctx.project_id), "",
          "## What was done", "",
          f"{len(steps)} recorded steps, {len(store.list_datasets(ctx.project_id))} dataset "
          f"handles, {len(figs)} figures, {len(tables)} tables and "
          f"{len(references)} reference files.", ""]

    if anns:
        md += ["## Cell type annotations", ""]
        by_key: dict[str, list[dict[str, Any]]] = {}
        for a in anns:
            by_key.setdefault(f"{a['obs_key']} ({a['dataset_id']})", []).append(a)
        for key, rows in by_key.items():
            md += [f"### `{key}`", "", "| cluster | label | confidence | author | status |",
                   "|---|---|---|---|---|"]
            for a in rows:
                st = "superseded" if a.get("superseded_by") else "current"
                md.append(f"| {a['cluster']} | **{a['label']}** | {a.get('confidence')} | "
                          f"{a.get('author')} | {st} |")
            md += [""]
            seen = set()
            for a in rows:
                r = (a.get("rationale") or "").strip()
                if r and r not in seen:
                    seen.add(r)
                    md += [f"> {r}", ""]

    if decs:
        md += ["## Decisions", ""]
        for d in decs:
            md += [f"### {d['question']}", "",
                   f"- **Chose:** {d['choice']}",
                   f"- **Alternatives considered:** {d.get('alternatives_json')}",
                   f"- **Rationale:** {d.get('rationale')}",
                   f"- **Author:** {d.get('author')}  ·  {d.get('created_at')}", ""]

    if include_figures and figs:
        md += ["## Figures", ""]
        for f in figs:
            md += [f"### {f.get('caption') or Path(f['path']).stem}", "",
                   link(f, image=True), "", f"Original {link(f)} · step {f.get('step_id')}", ""]

    if tables:
        md += ["## Tables", ""]
        for t in tables:
            md += [f"- {link(t)} — {t.get('caption') or ''}"]
        md += [""]

    if references:
        md += ["## References", "",
               "Check each paper against the claim and review linked corrections before citing.", ""]
        for ref in references:
            md.append(f"- {link(ref)} — {ref['caption']} ({Path(ref['path']).suffix}, "
                      f"step {ref['step_id']})")
        md += [""]

    if notes:
        md += ["## Notes", ""]
        for n in reversed(notes):
            md += [f"- **[{n['tag']}]** ({n['created_at']}) {n['body']}"]
        md += [""]

    if warn_steps:
        md += ["## Failed steps", "", "| step | tool | error |", "|---|---|---|"]
        for s in warn_steps:
            md.append(f"| {s['step_id']} | `{s['tool']}` | {(s.get('error') or '')[:150]} |")
        md += [""]

    md += ["## Provenance", "",
           f"Full step log: `cell://project/{ctx.project_id}/provenance`", "",
           "```", recall.as_markdown(ctx.project_id)[-4000:], "```"]

    text = "\n".join(md)
    if fmt == "html":
        text = html.escape(text)
        for token, replacement in html_links.items():
            text = text.replace(token, replacement)
        text = ("<!doctype html><meta charset='utf-8'>"
                "<style>body{font-family:system-ui,sans-serif;max-width:56rem;margin:2rem auto;"
                "padding:0 1rem;line-height:1.6}img{max-width:100%}table{border-collapse:collapse}"
                "td,th{border:1px solid #ddd;padding:4px 8px}pre{white-space:pre-wrap;background:#f6f8fa;"
                "padding:1rem}blockquote{border-left:3px solid #ccc;margin-left:0;padding-left:1rem;"
                "color:#444}</style>\n<pre>" + text + "</pre>")
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("x", encoding="utf-8") as f:
        f.write(text)
    ctx.add_artifact("text", p, caption="Project report")
    ctx.summary = {"path": str(p), "format": fmt, "n_annotations": len(anns),
                   "n_decisions": len(decs), "n_figures": len(figs),
                   "n_reference_files": len(references),
                   "n_failed_steps": len(warn_steps)}
    ctx.suggest("cell.export.bundle", "cell.export.methods_paragraph")


@tool("cell.export.methods_paragraph", category="export",
      summary="Draft a methods section from the provenance log. DRAFT ONLY.")
def methods_paragraph(project_id: str = "", dry_run: bool = False, seed: int = 0,
                      *, ctx: Ctx) -> None:
    """Draft methods text with the real versions and parameters filled in.

    This is a DRAFT. It reports what the provenance log says happened; it cannot
    know what you meant, and it will not caveat your biology for you.

    Args:
        project_id: Defaults to the active project.
        dry_run: No effect.
        seed: Unused.
    """
    proj = store.get_project(ctx.project_id) or {}
    steps = store.all_steps_for_export(ctx.project_id)
    # Describe only completed work and quote settings from that invocation.
    # Re-running an analysis may change its design. Keep each distinct choice.
    analyses = []
    for step in steps:
        params = json.loads(step["params_json"])
        if not params.get("dry_run"):
            analyses.append((step["tool"], params, json.loads(step["versions_json"]),
                             json.loads(step["outputs_json"] or "{}").get("panel", {})))
    parts = ["Analysis steps were recorded with BioTool MCP. "
             "The description below summarizes successful calls, including alternative analyses. "
             "Select the runs used for the final results before publication."]
    if store.list_datasets(ctx.project_id):
        parts.append("Single-cell data were represented as AnnData objects. "
                     f"The project organism was recorded as {proj.get('organism')}.")
    references = set()
    for name, p, versions, panel in analyses:
        def package(key, versions=versions):
            return f"{key} {versions[key]}" if key in versions else key

        sentence = ""
        if name == "bio.table.summarize":
            sentence = (f"Descriptive statistics were calculated with {package('pandas')} "
                        f"for {len(p['features'])} measurements"
                        + (f" grouped by {p['group_by']}." if p['group_by'] else "."))
        elif name == "bio.table.compare":
            sentence = (f"Independent units ({p['sample_id']}) were compared by two-sided "
                        f"Welch t-tests in {package('scipy')} for {p['group_by']} "
                        f"({p['group_a']} minus {p['group_b']}). Missing values were omitted "
                        "per feature. Benjamini–Hochberg adjustment covered the testable "
                        "features in each comparison. Intervals are 95% confidence intervals.")
            references.add("32015543")
        elif name == "bio.table.pca":
            scaling = "centered and scaled to unit variance" if p["scale"] else "centered"
            sentence = (f"Principal component analysis used {len(p['features'])} features "
                        f"{scaling} in {package('scikit-learn')}. "
                        f"{p['n_components']} components were retained.")
        elif name in {"bio.pathway.ora", "cell.enrich.ora"}:
            family = ("sets with 10–500 eligible genes and at least three hits"
                      if p.get("lab_filter", True) else "sets with at least one hit")
            universe = ("the supplied tested background" if name.startswith("bio.") else
                        "genes with adjusted p-values and fold changes in each differential expression table")
            sentence = (f"Local over-representation analysis used {Path(p['library']).name} "
                        f"and {universe}. One-sided hypergeometric probabilities from "
                        f"{package('scipy')} were adjusted by Benjamini–Hochberg over "
                        f"{family} for each query.")
            references.add("32015543")
        elif name == "bio.figure.plot":
            sentence = (f"Figures ({p['kind']}) were drawn with {package('matplotlib')} "
                        "and saved as PDF, SVG and 600 dpi PNG.")
        elif name == "bio.figure.volcano_enrichment":
            sentence = (
                f"Volcano plots showed {p['test']} relative to {p['reference']}. "
                f"Directional lists required absolute log2 fold change > {p['effect_threshold']:g} "
                f"and adjusted P < {p['padj_threshold']:g}. The universe contained "
                f"{panel.get('n_background', 'all eligible')} tested genes with both values. "
                f"{panel.get('n_excluded', 0)} predicted genes were kept only in the universe. "
                f"Enrichment used {Path(p['library']).name} and one-sided hypergeometric tests "
                f"in {package('scipy')}. Benjamini–Hochberg adjustment was applied separately "
                "per direction across terms with 10–500 eligible genes and at least three hits. "
                "Redundancy filtering affected displayed terms only.")
            references.add("32015543")
        elif name == "bio.figure.kmeans_heatmap":
            selection = "fixed in advance" if p["k"] else "selected by mean silhouette"
            sentence = (
                "Normalized condition means were standardized within gene using the sample SD. "
                f"K-means clustering in {package('scikit-learn')} used "
                f"{panel.get('k', p['k'])} clusters ({selection}), 50 final restarts and "
                f"seed {p['seed']}. The heatmap color scale was limited to ±2.")
            if p["library"]:
                sentence += (
                    f" Module enrichment against the supplied tested genes used "
                    f"{Path(p['library']).name} and one-sided hypergeometric tests in "
                    f"{package('scipy')}. Benjamini–Hochberg adjustment was applied per module "
                    "across terms with 10–500 eligible genes and at least three hits.")
                references.add("32015543")
        elif name == "bio.figure.split_umap":
            sentence = (f"Existing UMAP coordinates were displayed using {package('matplotlib')} "
                        f"with common axes across {p['split_by']} panels. The {p['color']} "
                        f"field used a shared {panel.get('color_mode', 'color')} scale.")
        elif name == "bio.genome.flagstat":
            sentence = "Alignment records were summarized with samtools flagstat."
        elif name == "bio.genome.intersect":
            sentence = "Overlaps were counted per zero-based half-open BED interval with bedtools intersect."
        elif name.startswith(("cell.qc.", "cell.integrate.", "cell.cluster.")):
            settings = {k: v for k, v in p.items() if k not in {
                "dataset_id", "project_id", "dry_run", "label", "confirm", "return_image"
            }}
            sentence = (f"Single-cell step {name} in the {package('scanpy')} environment "
                        f"used these recorded settings {json.dumps(settings, ensure_ascii=False)}.")
            references.add("29409532")
            if name == "cell.cluster.leiden":
                references.add("30914743")
            if name == "cell.integrate.harmony":
                references.add("31740819")
        elif name == "cell.de.pseudobulk":
            sentence = (f"Pseudobulk counts were aggregated by {p['sample_key']} and "
                        f"{p['label_key']} for {package('pydeseq2')}. The requested contrast "
                        f"for {p['condition_key']} was {p['contrast']}, with covariates "
                        f"{p['covariates'] or []}, at least {p['min_cells']} cells per unit "
                        f"and {p['min_samples_per_arm']} samples per arm. Check per-label exclusions.")
            references.update(["37669147", "25516281"])
        elif name == "cell.de.wilcoxon":
            sentence = ("Cell-wise Wilcoxon testing was exploratory. Cells within a sample "
                        "are not independent biological replicates.")
        elif name.startswith(("cell.doublet.", "cell.annotate.", "cell.abundance.", "cell.traj.",
                              "cell.enrich.", "cell.atlas.", "cell.ccc.", "cell.de.", "cell.sub.")):
            sentence = f"Additional step {name} was recorded. Review its parameters and outputs in the step log."
        if sentence and sentence not in parts:
            parts.append(sentence)

    if references:
        parts.append("Candidate methods references for review (PubMed IDs) " +
                     ", ".join(sorted(references)) + ". Check article status and relevance.")
    ctx.summary["candidate_pmids"] = sorted(references)

    text = "\n\n".join(parts)
    if not dry_run:
        p = _export_path("", CONFIG.ensure_project_dirs(ctx.project_id) / "methods_draft.md")
        with p.open("x", encoding="utf-8") as f:
            f.write("# Methods (DRAFT — generated from the provenance log)\n\n" + text)
        ctx.add_artifact("text", p, caption="methods section draft")
        ctx.summary.update(path=str(p), n_paragraphs=len(parts), text=text[:2500])
    else:
        ctx.summary.update(n_paragraphs=len(parts))
    ctx.warn("DRAFT ONLY. This reports what the provenance log recorded; it does not know "
             "what you intended, and it will not caveat your biology. Read every sentence "
             "before it goes near a manuscript.")
    ctx.suggest("bio.cite.export", "cell.runtime.manifest", "cell.export.bundle")


def _sidecar(path: Path) -> dict[str, Any]:
    """Same-stem files in a shared output directory may belong to another project."""
    if path.is_symlink() or not path.is_file():
        return {}
    try:
        metadata = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return metadata if isinstance(metadata, dict) else {}


def _bundle_members(db: sqlite3.Connection, project_id: str, include_objects: bool,
                    database: Path) -> tuple[dict[Path, str], set[Path], dict[str, Any]]:
    """Plan from the same snapshot that readers will get. Never walk a user's data dir."""
    db.row_factory = sqlite3.Row
    project = dict(db.execute("SELECT * FROM project WHERE project_id=?", (project_id,)).fetchone())
    datasets = [dict(r) for r in db.execute(
        "SELECT * FROM dataset WHERE project_id=? ORDER BY created_at", (project_id,))]
    files = {database: "memory.db"}
    reports: set[Path] = set()
    missing: list[str] = []
    artifacts: dict[str, str] = {}
    groups = {"notebook": "notebooks", "figure": "figures", "table": "tables",
              "text": "documents"}
    rows = db.execute(
        "SELECT a.*, s.tool FROM artifact a LEFT JOIN step s ON a.step_id=s.step_id "
        "WHERE a.project_id=? AND (s.ok=1 OR a.step_id IS NULL) ORDER BY a.rowid DESC",
        (project_id,),
    )
    for row in rows:
        path = Path(row["path"]).absolute()
        kind, tool_name = row["kind"], row["tool"] or ""
        # Only registered outputs. Logs, model downloads, archives and raw input
        # objects are separate from the portable analysis results.
        if kind not in groups or path.suffix.lower() in {".h5ad", ".zip"}:
            continue
        key = row["artifact_id"]
        if path in files:
            continue  # an older registration for a reused path
        if not path.is_file() or path.is_symlink() or "\\" in path.name:
            missing.append(key)
            continue
        side = path.with_suffix(".json")
        info = _sidecar(side) if kind in {"figure", "table"} else {}
        if info.get("project_id", project_id) != project_id:
            missing.append(key)
            continue  # another project has reused this output location

        folder = groups[kind]
        if tool_name.startswith("bio.figure."):
            folder = "figures"  # redraw.py looks for its sibling CSVs
        elif tool_name.startswith("bio.cite."):
            folder = "references"
        elif tool_name == "cell.export.report":
            reports.add(path)
        arc = Path(folder) / f"step_{row['step_id'] or 0}" / path.name
        if arc.as_posix() in files.values():
            arc = arc.with_stem(store.new_id(path.stem))
        files[path] = artifacts[key] = arc.as_posix()

        if info.get("artifact_id") == key and info.get("project_id") == project_id:
            files[side] = arc.with_suffix(".json").as_posix()
            if kind == "figure" and path.suffix == ".pdf":
                # Library plots register the PDF. Table plots also emit SVG.
                formats = (".png", ".svg") if tool_name.startswith("bio.figure.") else (".png",)
                for ext in formats:
                    partner = path.with_suffix(ext)
                    if partner.is_file() and not partner.is_symlink():
                        files[partner] = arc.with_suffix(ext).as_posix()
                    else:
                        missing.append(key + ext)
        elif tool_name.startswith("bio.figure.") and kind in {"figure", "table"}:
            missing.append(key + ".json")
    if include_objects:
        objects = (CONFIG.project_dir(project_id) / "objects").absolute()
        for data in datasets:
            path = Path(data["path"]).absolute()
            if (path.parent == objects and path.suffix == ".h5ad" and path.is_file()
                    and not path.is_symlink() and not objects.is_symlink()
                    and "\\" not in path.name):
                files[path] = f"objects/{path.name}"
            else:
                missing.append(data["dataset_id"])

    def optional_environment(path: Path) -> None:
        # Sandboxes can allow stat() while denying access to file contents.
        # This is optional provenance, unlike a registered analysis output.
        archive = f"env/{path.name}"
        try:
            if path.is_file() and not path.is_symlink():
                with path.open("rb"):
                    files[path] = archive
        except PermissionError:
            missing.append(archive)

    # In a wheel, parents[3] is an environment directory, not this repository.
    repo = Path(__file__).resolve().parents[3]
    if (repo / "src" / "cellmcp" / "tools" / "export_tools.py") == Path(__file__).resolve():
        for name in ("uv.lock", "pyproject.toml", "README.md", "NOTICE"):
            optional_environment(repo / name)
    optional_environment(Path(bridge.R_DIR) / "renv.lock")
    return files, reports, {
        "project": project, "datasets": datasets, "artifacts": artifacts,
        "missing": missing, "includes_objects": include_objects,
        "n_steps": db.execute("SELECT count(*) FROM step WHERE project_id=?", (project_id,)).fetchone()[0],
    }


def _report_in_bundle(source: Path, files: dict[Path, str]) -> bytes:
    """Make generated Markdown and HTML report links usable after extraction."""
    content = source.read_text(encoding="utf-8")
    for path, archive in files.items():
        old, new = _link(path, source), _link(Path(archive), Path(files[source]))
        content = content.replace(f"]({old})", f"]({new})")
        for attr in ("src", "href"):
            content = content.replace(f'{attr}="{old}"', f'{attr}="{new}"')
    return content.encode("utf-8")


@tool("cell.export.bundle", category="export",
      summary="Package registered results, references, project history and checksums.")
def bundle(path: str = "", include_objects: bool = False, project_id: str = "",
           dry_run: bool = False, seed: int = 0, *, ctx: Ctx) -> None:
    """Archive project results. Review plotted data, notes and paths before sharing.

    Args:
        path: New .zip file. Empty selects an unused name inside the project.
        include_objects: Also include registered project H5AD objects. Original input
            files are not collected. Review notebooks for local paths before replay.
        project_id: Defaults to the active project.
        dry_run: Estimate files and size without creating an archive.
        seed: Unused.
    """
    root = CONFIG.project_dir(ctx.project_id).absolute()
    out = _export_path(path, root / f"{ctx.project_id}_bundle.zip")
    db_path = root / "memory.db"
    ctx.warn("Review this local archive before sharing. Tables, plotted values, project notes, "
             "paths, code and execution history can contain confidential information.")
    if not include_objects:
        ctx.warn("Input data and H5AD objects are excluded. Supply inputs and adjust local "
                 "paths separately to replay notebooks.")
    if dry_run:
        files, _, plan = _bundle_members(store.connect(ctx.project_id), ctx.project_id,
                                        include_objects, db_path)
        ctx.summary = {"would_write": str(out), "n_files": len(files) + 1,
                       "n_missing": len(plan["missing"]),
                       "approx_mb": round(sum(f.stat().st_size for f in files) / 1e6, 1)}
        return

    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as scratch:
        # Reading memory.db directly loses committed rows still in memory.db-wal.
        snapshot = Path(scratch) / "memory.db"
        with closing(sqlite3.connect(snapshot)) as db:
            store.connect(ctx.project_id).backup(db)
            db.execute("PRAGMA journal_mode=DELETE")
            files, reports, manifest = _bundle_members(db, ctx.project_id, include_objects, snapshot)
        manifest.update(runtime=python_manifest.full_manifest(), r_runtime=bridge.runtime_status(),
                        exported_at=store.now(), files={})
        if manifest["missing"]:
            ctx.warn("Some outputs or environment files were missing, unreadable or unsafe to archive. "
                     "See the missing entries in manifest.json.")
        pending = Path(scratch) / "bundle.zip"
        with zipfile.ZipFile(pending, "x", zipfile.ZIP_DEFLATED) as z:
            for file, arc in files.items():
                digest = hashlib.sha256()
                with z.open(arc, "w", force_zip64=True) as dest:
                    if file in reports:
                        body = _report_in_bundle(file, files)
                        dest.write(body)
                        digest.update(body)
                    else:
                        with file.open("rb") as source:
                            while block := source.read(1024 * 1024):
                                dest.write(block)
                                digest.update(block)
                manifest["files"][arc] = {"sha256": digest.hexdigest(), "bytes": z.getinfo(arc).file_size}
            z.writestr("manifest.json", json.dumps(manifest, indent=2, default=str))
        os.link(pending, out)  # Publish only the finished ZIP and never replace a file.

    ctx.add_artifact("bundle", out, caption="Project results and provenance")
    ctx.summary = {"path": str(out), "n_files": len(files) + 1,
                   "n_missing": len(manifest["missing"]), "size_mb": round(out.stat().st_size / 1e6, 2),
                   "includes_objects": include_objects}
    ctx.suggest("cell.export.report", "cell.runtime.manifest")

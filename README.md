# BioTool MCP

Analyze biological measurements, make figures and collect references in one local project. BioTool MCP is a [Model Context Protocol](https://modelcontextprotocol.io/) server for computational biologists. It runs over standard input and output and starts offline.

Start with an assay table, gene list, alignment or set of intervals. For single-cell RNA-seq, enable the additional Scanpy and PyDESeq2 tools. Every project keeps a SQLite history of parameters, versions, decisions and outputs.

[Tool catalog](docs/tools.md) · [Workflow guide](docs/workflows.md) · [Example client](examples/demo.py) · [Migration](#moving-from-an-older-installation) · [Citing](#citing-the-software-and-methods)

## Run the example

Use Python 3.11–3.13 and [uv](https://docs.astral.sh/uv/). The example opens a real MCP session, analyzes [12 synthetic samples](examples/measurements.csv) and prints the paths to a figure, notebook, report and ZIP archive. Package installation requires access to the package registry. The example itself runs offline.

```sh
git clone https://github.com/sujitsilas/biotool-mcp.git
cd biotool-mcp
uv sync --frozen --python 3.12
uv run --no-sync python examples/demo.py
```

<img src="docs/images/assay-pca.png" width="360" alt="PCA of synthetic measurements. Blue circles show the six controls and orange squares show the six treated samples.">

*Example output.* PCA of three centered, scaled measurements. Each point represents one synthetic sample. The first two components explain 60.7% and 32.9% of variance. The example also estimates treated minus control differences and saves confidence intervals and adjusted P values.

## Connect an MCP client

Point a trusted desktop client at the installed executable. Replace both example paths with absolute paths. Use `.venv/Scripts/biotool-mcp.exe` on Windows.

```json
{
  "mcpServers": {
    "biotool": {
      "command": "/absolute/path/to/biotool-mcp/.venv/bin/biotool-mcp",
      "args": ["--offline", "--profile", "general", "--project-root", "/absolute/path/to/projects"]
    }
  }
}
```

Try asking the client to do the following.

> Open an assay project. Inspect measurements.csv, check missing values and summarize activity, concentration and signal by condition. Treat each sample as an independent unit. Compare treated against control, show the individual observations, and save a methods draft. Show me which papers the methods need before adding references.

Use an absolute input path or pass `--data-dir /path/to/inputs` at startup. Open a project with `cell.memory.open_project`, then use `cell.help.list_tools` to browse categories and `cell.help.explain_tool` to inspect an individual signature. Most calls accept a project ID or use the active project.

## Choose a profile

| Profile | Tools | Install from the clone | What it adds |
| --- | ---: | --- | --- |
| `general` | 28 | `uv sync --frozen` | Tables, figures, genomics, enrichment, literature, memory and exports |
| `core` | 108 | `uv sync --frozen --extra singlecell` | Single-cell ingestion, QC, integration, clustering, annotation, differential expression and abundance |
| `full` | 129 | `uv sync --frozen --extra full` | Atlas queries, communication and trajectory tools |

Select the profile separately from installation, for example `uv run --no-sync biotool-mcp --profile core`. For a smaller specialist environment, install `--extra atlas`, `--extra ccc` or `--extra traj` and select `full`. Available tool names describe the interface. Some calls require a separate backend.

* **Tables and figures** accept UTF-8 CSV or TSV, optionally gzipped, or an existing project table ID. Make scatter, box or volcano figures. Each table figure includes PDF, SVG, 600 dpi PNG, the plotted rows and a standalone Python redraw script.
* **Sequencing and microscopy** include metadata previews of H5AD, HDF5, TIFF and SVS. Local [samtools](https://www.htslib.org/) and [bedtools](https://bedtools.readthedocs.io/) on PATH enable BAM flag summaries and BED3 overlap counts.
* **Pathways** use an explicit tested background and local GMT file. Supply a path or set `BIOTOOL_GMT_DIR`. The server ships no third-party GMT collections. Over-representation analysis keeps gene lists on the machine.
* **Single-cell workflows** operate on AnnData handles. Species-specific resources support human and mouse. Review the built-in skin-derived marker sets before applying them elsewhere. Optional R tools use Rscript and the [renv lockfile](src/cellmcp/runtimes/r/renv.lock).
* **Literature** includes local PubMed NBIB imports, 12 example methods records, public PubMed search and export to BibTeX, linked text and NBIB. Use approved public queries only.

## Data handling

Use a separate server process for each trusted client. The active project, file system and caches are process-local. The optional HTTP transports are loopback-only and lack user authentication. The project root and data directories organize files. They do not restrict the process to those paths. Use OS isolation when needed.

The default root is `~/.cellmcp` for continuity. Set `BIOTOOL_PROJECT_ROOT` or `--project-root` to change it. Specify `output_dir` when opening a project to choose where figures, tables and references go. Single-cell loaders can otherwise place results beside the source file.

* Offline mode blocks built-in remote backends. For PubMed, start with `--online` and pass `allow_network=true` for each authorized lookup. Review any online atlas queries, model downloads and runtime provisioning first.
* Tool responses go to your client and may reach its model provider. Inputs, local paths, parameters and notes can appear in project history, including previews. Keep secrets and sensitive subject details out of calls. Review outputs and ZIP contents before sharing.
* Custom Python plotting and raw Python/R execution are disabled by default. Both run real code with the server user's privileges if enabled. Offline mode cannot sandbox user code. Review notebooks, models and scripts before opening or running them.

## Citing the software and methods

Use [CITATION.cff](CITATION.cff) and record the commit or version. The methods draft describes completed calls and suggests candidate PubMed IDs for some methods. Verify that each paper supports the stated method. Check article status and linked corrections against current records. The [bundled methods metadata](src/cellmcp/knowledge/methods.nbib) is a dated snapshot. See [reference workflows](docs/workflows.md#references-and-exports) for an example.

## Moving from an older installation

The distribution and primary executable are now `biotool-mcp`. The Python import remains `cellmcp`. The `cell-mcp` command defaults to the single-cell `core` profile and requires the single-cell extra. Existing `cell.*` calls, `cell://` resources and `CELLMCP_*` configuration are retained. For original `skin.*` clients, consult the [catalog](docs/tools.md) when updating calls. Several plot operations now share a `kind` argument.

Original H5AD bookkeeping under `uns["skinmcp"]` is recognized on read. Use the existing storage directory explicitly if needed. [Migration helper](scripts/migrate_to_cellmcp.py) defaults to a preview. Back up old projects and review its proposed path and client changes before applying them. Installation never runs it. The [original design document](SKIN_SCRNASEQ_MCP_SPEC.md) is historical.

**Changed analysis defaults.** Network access now requires opt-in. Gene-group exclusions and sample blocking factors are explicit choices. Census calls require a tissue, and CellTypist requires a model. Single-cell ORA uses local GMTs and the eligible DE table as its background. Recheck earlier analysis assumptions when comparing versions.

## Development

```sh
uv sync --frozen --extra dev
uv run --no-sync pytest -q
uv run --no-sync ruff check src tests scripts examples
uv run --no-sync python scripts/tool_catalog.py --check
uv build
```

The suite generates a synthetic single-cell fixture when absent. It exercises MCP, table statistics, figure redraws, citations, archives, project isolation and notebook replay. See [the contributor guide](docs/workflows.md#extending-the-server) for adding tools.

[MIT license](LICENSE) · [Attributions and data provenance](NOTICE)

# BioTool MCP

Analyze biological measurements, make figures and collect references in one local project. BioTool MCP is a [Model Context Protocol](https://modelcontextprotocol.io/) server for computational biologists. It runs over standard input and output and starts offline.

The default **compact** profile gives a tool-calling model 12 choices. Start with a measurement table, differential expression results or an existing embedding. The same inputs and artifact IDs work in the expanded profiles. Every project keeps a SQLite history of parameters, versions and outputs.

[Tool catalog](docs/tools.md) · [Workflow guide](docs/workflows.md) · [Figure demo](examples/figure_demo.py) · [Assay demo](examples/demo.py) · [Migration](#moving-from-an-older-installation) · [Citing](#citing-the-software-and-methods)

## Make three figures offline

Use Python 3.11–3.13 and [uv](https://docs.astral.sh/uv/). The first sync downloads dependencies. The [demo client](examples/figure_demo.py) starts the MCP server, generates synthetic inputs and prints output paths. It needs no model, third-party gene sets or network access.

```sh
git clone https://github.com/sujitsilas/biotool-mcp.git
cd biotool-mcp
uv sync --frozen --python 3.12
uv run --no-sync python examples/figure_demo.py
```

**Volcano + directional enrichment** · `volcano_enrichment` takes a complete DE table and local GMT. The two gene lists share a tested background. The CSVs preserve every tested term and the subset shown.

<img src="docs/images/volcano-enrichment.png" width="720" alt="Synthetic volcano for 1500 tested genes and over-representation of four gene sets in each direction.">

**Clustered heatmap** · `kmeans_heatmap` takes normalized gene-by-condition means. Choose k or let the server compare silhouette scores. The example recovers four planted modules and displays enriched terms for each.

<img src="docs/images/kmeans-heatmap.png" width="720" alt="Four synthetic gene modules with different profiles across five time points and their enriched terms.">

**Split UMAP** · `split_umap` uses one existing embedding with shared axes and a common legend or continuous scale. It reads H5AD coordinates and metadata without loading the expression matrix. These example coordinates are simulated.

<img src="docs/images/split-umap.png" width="720" alt="Two panels show synthetic coordinates for 560 control and 628 treated observations with matching symbols.">

Every figure saves a PDF, SVG, 600 dpi PNG, plotted CSVs and a standalone redraw script. Inspect the [input contracts and caveats](docs/workflows.md#compact-figure-workflows) before using real data. These previews illustrate software behavior on synthetic data.

For an independent-sample comparison and PCA, run `uv run --no-sync python examples/demo.py`. It uses the expanded `general` profile and [12 synthetic samples](examples/measurements.csv). See the [PCA output](docs/images/assay-pca.png).

## Connect an MCP client

Point a trusted desktop client at the installed executable. Replace both example paths with absolute paths. Use `.venv/Scripts/biotool-mcp.exe` on Windows.

```json
{
  "mcpServers": {
    "biotool": {
      "command": "/absolute/path/to/biotool-mcp/.venv/bin/biotool-mcp",
      "args": ["--offline", "--profile", "compact", "--project-root", "/absolute/path/to/projects"]
    }
  }
}
```

For Codex, run this in the clone after syncing. Omit the data directory if you always provide absolute file paths.

```sh
codex mcp add biotool -- "$PWD/.venv/bin/biotool-mcp" --offline --profile compact --data-dir /absolute/path/to/inputs
```

For a local model with tool calling, use the same stdio server in your MCP client. Enable only the profile needed for this session. Start a fresh conversation after changing profiles. A model can use the tools directly even if its client has no support for MCP prompts or resources.

> Open a project called pilot. Inspect the full de.csv table. Positive log2 fold changes mean treated over control. Use pathways.gmt for a combined volcano and enrichment figure. Show the number of genes in each direction and the PDF path.

For small models, give the tool name and contrast explicitly when you need a combined figure.

> Use volcano_enrichment with source=de.csv, test=Treated, reference=Control, library=pathways.gmt. Preview the inputs first, then save the combined figure if the groups and background match.

A plain volcano returns `includes_enrichment=false`. If enrichment was requested, confirm the combined output has `terms_tested` and `terms_shown`. Zero eligible terms is a valid result.

For a fixed number of clusters, specify `k` and check both `summary.k` and `summary.k_selection`. A value of `"fixed"` confirms the requested cluster count was used. With `k=0` the server selects a count by silhouette score.

> In the open project, use kmeans_heatmap on means.csv with k=4. Keep columns in file order. Save the figure and report the number of genes in each module.

For H5AD files, `inspect_data` lists observation fields and checks for a stored UMAP. Follow `next_obs_offset` only if a required field is missing. The [workflow guide](docs/workflows.md#compact-figure-workflows) covers pagination and error recovery.

Short names, typed arguments and a maximum of two suggested next calls keep the conversation small. `open_project` remembers the active project for the process. Use absolute paths, `--data-dir`, or returned table IDs. Keep separate projects in separate client processes when working concurrently.

### Check a local model

With an already running OpenAI-compatible chat endpoint on loopback, run the optional [tool-selection check](scripts/check_local_model.py) from the clone.

```sh
uv run --no-sync python scripts/check_local_model.py --model MODEL_ID --port 1234
```

It asks eight synthetic questions using the actual compact schemas, scores the selected tool and key arguments, and never executes the model’s choices. It connects only to `127.0.0.1`. Use an endpoint serving a local model. This strict first-call score counts a preliminary inspection as a miss. To evaluate a workflow, also verify the saved output, parameters and any warnings after the model receives tool results. The [offline tests](tests/test_local_model.py) use simulated replies.

## Choose a profile

| Profile | Tools | Install from the clone | What it adds |
| --- | ---: | --- | --- |
| `compact` (default) | 12 | `uv sync --frozen` | Short names for tables, PCA, figures, enrichment, references and exports |
| `general` | 31 | `uv sync --frozen` | Tables, figures, genomics, enrichment, literature, memory and exports |
| `core` | 111 | `uv sync --frozen --extra singlecell` | Single-cell ingestion, QC, integration, clustering, annotation, differential expression and abundance |
| `full` | 132 | `uv sync --frozen --extra full` | Atlas queries, communication and trajectory tools |

Compact adds `search_pubmed` only with `--online`. The other three profiles use namespaced calls and include `cell.help.list_tools` and `cell.help.explain_tool`. Select the profile separately from installation, for example `uv run --no-sync biotool-mcp --profile core`. For a smaller specialist environment, install `--extra atlas`, `--extra ccc` or `--extra traj` and select `full`. Available tool names describe the interface. Some calls require a separate backend.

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

Clients using the previous default `bio.*` and `cell.*` tools can keep those names by explicitly setting `--profile general`. The [catalog](docs/tools.md#compact-menu) maps compact names to their implementations. Reuse the same project root and name to resume prior work.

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

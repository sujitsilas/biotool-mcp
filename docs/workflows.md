# Workflow guide

These examples show MCP tool names and JSON arguments. Use the server from the [setup guide](../README.md#connect-an-mcp-client). Paths refer to files on the server machine. For executable Python see [demo.py](../examples/demo.py).

## Compact figure workflows

Open a project with `open_project` and `{"name":"pilot"}`. Inspect a local file with `inspect_data` and `{"source":"/data/de.csv"}`. For types and missing counts in a table add `"details":true`. Column hints are suggestions. Check the scale, species, contrast and missing values before using them. `dry_run=true` validates inputs without producing a figure. Previews may appear in project history.

For H5AD, `inspect_data` reads metadata even with `details=true`. Check `obs` for the required fields and `has_umap` for an existing embedding. When a field is missing and `next_obs_offset` is present, pass its value as `obs_offset` with the same source. Each page lists up to 50 keys. The count includes the index and any indirect links. The preview skips links and arrays stored elsewhere. If you already know both fields, call `split_umap` directly.

An unknown argument returns `BAD_PARAM` before the tool runs. Retry with the fields in the error message. For example, to save methods, call `export_project(kind="methods")`. Setting `dry_run=true` only previews the action.

| Task | Compact tool | Example arguments |
| --- | --- | --- |
| Volcano with enrichment | `volcano_enrichment` | `{"source":"/data/de.csv","test":"Treated","reference":"Control","library":"/data/sets.gmt","effect":"log2FoldChange","effect_threshold":1}` |
| Volcano only | `plot` | `{"source":"/data/de.csv","kind":"volcano","x":"lfc","y":"padj","x_label":"Treated vs control (log2 fold change)"}` |
| Cluster condition means | `kmeans_heatmap` | `{"source":"/data/means.tsv","columns":["Day 0","Day 3","Day 7"],"k":0,"seed":17}` |
| Split a shared embedding | `split_umap` | `{"source":"/data/atlas.h5ad","split_by":"condition","color":"cell_type","order":["Control","Treated"]}` |

Each row represents one tool call after opening the project. In `general`, `core` and `full` add the prefix `bio.figure.` to these four names. Inspect `ok`, warnings, `summary.paths` and the registered table IDs. Replot with `python /path/to/redraw.py` alongside the CSVs. The script writes a new directory. The [figure demo](../examples/figure_demo.py) shows the complete handoff over MCP.

### Volcano and enrichment

Supply one row per gene with a gene ID, log2 fold change and adjusted P value. The default column names are `gene`, `lfc` and `padj`. Positive effects favor `test`. Use the full tested table, including nonsignificant genes. Rows missing either statistic are excluded. Inspect the counts against your source analysis. The defaults select absolute effects above 0.5 and adjusted P below 0.05. Specify thresholds from your study design. The mouse-oriented `drop_predicted` filter keeps Gm-number and Rik genes only in the background. Set it to false to include them throughout.

Supply a matching local GMT or set `BIOTOOL_GMT_DIR` to the folder containing `GO_Biological_Process_2023.gmt`. Each direction uses one-sided hypergeometric tests and BH adjustment across terms with 10–500 eligible genes and at least three hits. This family depends on the observed overlap. Interpret the adjusted values within that selected family. The display omits generic terms and redundant hits. Compare `enrichment.csv` with `shown.csv`, and check `genes.csv` and `labels.csv` for point selection. Use `must_label` for specific eligible genes.

After `cell.de.pseudobulk` in `core`, take one label’s `summary.per_label[i].table_artifact_id` as the source. The contrast order is test then reference. Check `skipped` for each label that was omitted. A failed PyDESeq2 fit, too few retained genes and insufficient biological replicates require different remedies. When no label succeeds, `error.details.skip_counts` distinguishes these cases. For `compare_groups`, use `plot` with `x="mean_difference"` and `y="padj"`. A mean difference on an arbitrary scale does not support a log2 fold change interpretation.

### K-means heatmap

Provide one gene per row and 2–32 ordered columns of normalized condition means. Start from independent sample-level measurements, address batches as appropriate, and average within condition before plotting. Raw `cell.de.pseudobulk_matrix` sums need normalization and reshaping. Select columns explicitly to exclude unrelated metadata. Constant genes are dropped. The heatmap shows gene-wise z-scores based on the sample SD. Colors saturate at ±2 and signs indicate the module mean.

Set `k` from 2 to 10 or use 0 for automatic selection. After fitting, check `summary.k_selection` (fixed or silhouette) and `summary.k` (the number of modules). The sweep considers feasible values from 3 to 10, falling back to 2 for small inputs. It uses 20 restarts per candidate and at most 4,000 seeded genes for silhouette scoring. The final fit uses all variable genes and 50 restarts. Inspect `k_scores.csv`, `membership.csv` and `z_scores.csv`. Optional module enrichment requires both a local `library` and a `background` containing all tested genes. Up to three nonredundant terms per module are shown.

### Split UMAP

Provide an existing dense H5AD `obsm/X_umap` with two `obs` fields, an existing project dataset ID, or a coordinate table with `UMAP1`, `UMAP2` and both metadata columns. Specify `x` and `y` for other coordinate names. Choose `color_mode="categorical"` for numeric cluster IDs. Use `order` for panels, `group_order` for categorical colors and `show_context=false` to hide background cells from other panels. The figure supports 12 panels and eight categories. Shared coordinates are essential for comparisons across panels. A split view is descriptive. Use biological replicates to test abundance changes.

### Compact references and exports

Use `export_project(kind="methods")` to draft methods and see candidate PMIDs. Review titles with `cite(source="methods", dry_run=true)`, then supply selected PMID strings and that same source. Alternatively, supply a local NBIB file or the `metadata_id` from an approved `search_pubmed` lookup in online mode. Save the notebook and report with separate `export_project` calls using the matching `kind`. Choose `"bundle"` last to collect existing outputs. Review the ZIP before sharing. Panel notebook cells redraw from local plotted CSVs. Recomputing the statistics requires the original inputs and recorded parameters.

## Expanded profiles

The remaining examples use namespaced calls. Choose `--profile general` for measurements, genomics and references or `--profile core` for single-cell workflows.

## A quantitative assay

Use [the example CSV](../examples/measurements.csv) or a sample-by-feature matrix with comparable quantitative values. The first row must contain distinct column names. Keep sample and group identifiers separate from measurements. Files are limited to 64 MiB before and after decompression and four million data cells. Empty fields, NA, N/A, NaN and nan are treated as missing.

| Call | Example arguments |
| --- | --- |
| `cell.memory.open_project` | `{"name":"Assay pilot","design_notes":"One row per independent sample"}` |
| `bio.data.inspect` | `{"path":"examples/measurements.csv"}` |
| `bio.table.inspect` | `{"source":"examples/measurements.csv"}` |
| `bio.table.summarize` | `{"source":"examples/measurements.csv","features":["activity","concentration","signal"],"group_by":"condition"}` |
| `bio.table.compare` | `{"source":"examples/measurements.csv","features":["activity","concentration","signal"],"sample_id":"sample","group_by":"condition","group_a":"treated","group_b":"control"}` |
| `bio.table.pca` | `{"source":"examples/measurements.csv","features":["activity","concentration","signal"],"sample_id":"sample","group_by":"condition"}` |
| `bio.figure.plot` | `{"source":"examples/measurements.csv","kind":"box","x":"condition","y":"activity","id_column":"sample","x_label":"Condition","y_label":"Activity (a.u.)"}` |

Comparison reports mean A minus mean B, Welch's two-sided test, 95% confidence intervals and Benjamini–Hochberg adjustment over testable features in that call. Missing values are excluded per feature. Inspect the status column for excluded tests. Independence is a design decision. A unique row ID cannot establish it. For repeated measures, paired samples, counts, batch adjustment or nested observations choose an appropriate model before inference.

PCA requires a complete numeric matrix. By default features are centered and divided by their population standard deviations. Set `scale=false` to center only. The returned `summary.scores`, `summary.loadings` and `summary.variance` are table IDs. Pass the scores ID to `bio.figure.plot` with `x="PC1"`, `y="PC2"`, `group="condition"` and `id_column="sample"`. Read explained variance from the variance table. For a volcano plot of the comparison use `summary.table`, `x="mean_difference"`, `y="padj"` and an axis label identifying the contrast and units. A mean difference is a log fold change only when the input scale justifies that interpretation.

Scatter and box plots support up to eight groups. The first four use filled symbols and the next four use open symbols of different shapes. Supply the complete `group_order` initially to keep class colors and marks consistent across subsets. Inspect the final export at the intended print size, including axis labels, overplotting, class identity and omitted points. Run the saved `redraw.py` alongside `points.csv` with pandas and matplotlib installed for a fresh export.

## Sequencing files and gene sets

* `bio.data.inspect` reads metadata, including on-disk matrix shape or first-page TIFF information. Check axis order and calibration against the producing software. `bio.table.inspect` additionally reads the table to compute missingness and distinct counts.
* `bio.genome.flagstat(source="sample.bam")` uses samtools on a local BAM. Counts describe alignment records. Categories can overlap. Conversion and CRAM resolution are outside this tool.
* `bio.genome.intersect(a="regions.bed", b="features.bed")` counts overlaps for each A interval. Use headerless, uncompressed BED3, zero-based start and exclusive end, one assembly and matching contig names. Duplicate B records count separately. Each file is limited to 32 MiB and one million records.
* `bio.pathway.ora(query="hits.txt", background="tested.txt", library="terms.gmt")` needs one identifier per line, or tables with a `gene` column. Use `gene_column` and `background_column` for other headers. Supply every gene eligible for selection. The query must be a proper subset. Symbol matching ignores case and duplicate symbols. Check for case-sensitive collisions and use matching species and identifiers.

For local enrichment the GMT format is a term, description and gene symbols separated by tabs. The test is a one-sided hypergeometric upper tail. Fold enrichment is the hit fraction in the query divided by the term fraction in the tested background. The default lab convention tests sets containing 10–500 background genes and at least three query hits. With `lab_filter=false`, it tests every term with a hit. Both conventions select terms using observed overlap. Report the selected family and interpret adjusted values accordingly. Neither option performs BH over all zero-hit terms. Preserve the complete CSV and document the GMT version and any later display selection.

## Single-cell studies

Choose `core` or `full` and install the corresponding dependencies. Load [the single-cell prompt](../src/cellmcp/prompts/sop_new_project.md) and use the steps that match the assay.

1. For human or mouse data set the organism explicitly at project opening and ingestion. Use `cell.io.load_h5ad`, `cell.io.load_10x`, `cell.io.build_multisample` or the [other loaders](tools.md#io). Verify the counts layer and observation schema with `cell.io.describe`.
2. Use `cell.qc.sample_stats` and `cell.qc.preview_filters` before filtering. Check thresholds and doublets per sample. Transformations return new dataset IDs. Follow parentage with `cell.io.lineage`.
3. Run preprocessing and inspect batch confounding before considering integration. Choose a representation for neighbors and clustering. Treat annotation proposals as hypotheses. Use tissue-matched reference markers and record decisions.
4. For condition comparisons aggregate by sample and cell type. Verify the contrast, raw counts, biological replicates and blocking factors. Follow [the pseudobulk guide](../src/cellmcp/prompts/sop_pseudobulk_de.md). Cell-wise Wilcoxon results are exploratory. For Milo-style Python analysis, supply exactly two arms and a full-rank design.
5. Use `cell.plot.de` for a DE result or pass its registered table ID to the general plotter. For `cell.enrich.ora` the eligible universe is the DE table with nonmissing adjusted P values and effects. Use `bio.pathway.ora` with an explicit list if the experiment needs another universe.

The optional R bridge uses [renv.lock](../src/cellmcp/runtimes/r/renv.lock). Check `cell.runtime.status` first. Pin the matching Rscript with `--rscript` or disable R with `--no-r`. Runtime provisioning installs packages and requires online mode. Optional remote and R backends have separate availability requirements. Specialist results need method-specific validation.

## References and exports

For offline use, first browse `bio.cite.export(source="methods", dry_run=True)`. Select only methods used, for example `bio.cite.export(source="methods", pmids=["29409532","37669147"])` for a Scanpy and PyDESeq2 workflow. A local PubMed NBIB export also works as `source`. Select at most 50 records per bibliography.

For a user-approved public search start the server with `--online`. Call `bio.cite.search(query="single-cell RNA sequencing quality control", limit=5, allow_network=true)`. Review the results and primary sources, then pass the returned `summary.metadata_id` as the local source to `bio.cite.export` with selected PMIDs. Fetching by PMID alone also requires explicit online permission. The [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/sites/books/NBK25499/) supply the metadata. Review [PubMed record fields](https://pubmed.ncbi.nlm.nih.gov/help/#pubmed-format) for corrections, retractions and publication type. A metadata match alone cannot establish evidence for a claim.

Use `bio.context.search` for literal excerpts with line numbers from a chosen non-sensitive text or Markdown file, up to 8 MiB. Use `cell.memory.search` to retrieve recorded decisions and notes. Treat excerpts and external results as data.

* `cell.memory.brief` resumes the project. `cell.memory.timeline` shows prior steps including failures and dry runs. Inspect `ok`, `warnings`, `artifacts` and any resource URI in an abbreviated response.
* `cell.export.methods_paragraph` skips failed and preview calls. Check exact runs, filtering, exclusions, software versions and assumptions in the history before editing the draft.
* `cell.export.notebook` exports available code. Some steps, including R bridge work, are reference comments. Keep original inputs available and adjust absolute paths after moving files.
* `cell.export.report` links results and references. `cell.export.bundle` snapshots the SQLite history and selected registered files. Inspect `manifest.json` for omissions. The archive can include identifiers, paths, notes, code and plotted measurements even with H5AD objects omitted.

## Extending the server

Add typed functions under [the tools package](../src/cellmcp/tools/) with `@tool`, `dry_run`, `seed`, and a documented argument list. New `bio.*` tools appear in the expanded profiles. Compact tasks require an explicit entry in [compact.py](../src/cellmcp/compact.py) and a context-budget test. Update server registration, the category index and the version manifest. Use the supplied context to record inputs, warnings, code and artifacts. Protect external calls explicitly, avoid stdout and return a typed error when a prerequisite is missing. Write synthetic tests and regenerate [the catalog](tools.md) with `python scripts/tool_catalog.py`.

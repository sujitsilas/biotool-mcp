# Tool catalog

## Compact menu

The default exposes **12** tasks offline. Online mode adds `search_pubmed` with a separate per-call permission check. Use [these short names](../src/cellmcp/compact.py) with the default profile. The implementation names appear in project history.

| Compact tool | Purpose | Implementation |
| --- | --- | --- |
| `open_project` | Create or resume by name. Skip if open. Optional output_dir for figures and tables. | `cell.memory.open_project` |
| `summarize_table` | Summarize numeric measurement columns, optionally by group. Returns a table ID. | `bio.table.summarize` |
| `compare_groups` | Welch tests with BH adjustment, A minus B. Independent samples only. Avoid raw counts and paired data. | `bio.table.compare` |
| `pca` | PCA of complete normalized samples by features. Plot the scores ID with x=PC1 and y=PC2. | `bio.table.pca` |
| `plot` | Scatter, box or standalone volcano without gene sets. Pass x and y exactly as named in the table. Example for a plain volcano uses kind=volcano, x=logFC, y=FDR. | `bio.figure.plot` |
| `volcano_enrichment` | Volcano and pathway enrichment together. Example for positive log2 changes in A vs B uses source=de.csv, test=A, reference=B, library=genes.gmt. Supply all tested genes. | `bio.figure.volcano_enrichment` |
| `kmeans_heatmap` | K-means heatmap of normalized means. Set k to the requested cluster count. columns controls condition order. Enrichment requires library and background. | `bio.figure.kmeans_heatmap` |
| `split_umap` | Facet an existing H5AD X_umap or coordinate table by split_by. color is an obs or table field. Shared axes and scale. Use categorical for cluster IDs. | `bio.figure.split_umap` |
| `enrich` | Test a gene list against all tested genes using local GMT. Supply TXT or table paths for query and background. | `bio.pathway.ora` |
| `cite` | Cite papers. To preview the bundled references call cite(source="methods", dry_run=true). Supply local NBIB or metadata ID with PMIDs for BibTeX. | `bio.cite.export` |
| `search_pubmed` (online) | Search public terms only with explicit permission and allow_network=true. Pass metadata_id to cite. | `bio.cite.search` |
| `inspect_data` | Inspect table headers, H5AD/HDF5 or TIFF metadata. details adds table types and missing counts. For more H5AD fields pass next_obs_offset as obs_offset. | `bio.data.inspect`, `bio.table.inspect` |
| `export_project` | Write a methods section, notebook, report or ZIP bundle for completed analyses. Bundle last. | `cell.export.*` |

## Expanded profiles

BioTool MCP provides **31** tools in `general`, **111** in `core` and **132** in `full`. These three profiles are cumulative.

Follow a name to its implementation and argument documentation. In a project use `cell.help.explain_tool(tool_name=...)` for the live signature. The table shows the first profile that exposes each tool. Runtime availability also depends on installed packages and permissions.

[abundance](#abundance) · [annotate](#annotate) · [atlas](#atlas) · [ccc](#ccc) · [cite](#cite) · [cluster](#cluster) · [context](#context) · [data](#data) · [de](#de) · [doublet](#doublet) · [enrich](#enrich) · [export](#export) · [figure](#figure) · [genome](#genome) · [help](#help) · [integrate](#integrate) · [io](#io) · [memory](#memory) · [meta](#meta) · [pathway](#pathway) · [plot](#plot) · [qc](#qc) · [runtime](#runtime) · [sub](#sub) · [table](#table) · [traj](#traj)

## abundance

Differential abundance: Milo, scCODA, per-sample proportions.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.abundance.milo_py`](../src/cellmcp/tools/abundance_tools.py#L23) | core | Milo-style neighbourhood differential abundance, pure Python. |
| [`cell.abundance.milo_r`](../src/cellmcp/tools/abundance_tools.py#L702) | core | The real miloR with spatial FDR, via the R bridge. |
| [`cell.abundance.proportions`](../src/cellmcp/tools/abundance_tools.py#L350) | core | Per-sample proportions with stacked bars, line plots, SEM and significance stars. |
| [`cell.abundance.sccoda`](../src/cellmcp/tools/abundance_tools.py#L635) | core | Bayesian compositional DA that respects the sum-to-one constraint. |

## annotate

Lineage scoring, label proposal, contamination audit, refinement loop.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.annotate.apply_labels`](../src/cellmcp/tools/annotate_tools.py#L282) | core | Write a cluster->label mapping to a new obs column. |
| [`cell.annotate.contamination_audit`](../src/cellmcp/tools/annotate_tools.py#L402) | core | Per-label cross-lineage contamination, with a likely cause and a remedy. |
| [`cell.annotate.marker_report`](../src/cellmcp/tools/annotate_tools.py#L146) | core | Per-cluster: top DE genes, lineage hits, a proposed label, and confidence. Proposal only. |
| [`cell.annotate.refine_loop`](../src/cellmcp/tools/annotate_tools.py#L772) | core | Orchestrated audit -> subcluster -> re-label loop. Returns a PLAN by default. |
| [`cell.annotate.regress_markers`](../src/cellmcp/tools/annotate_tools.py#L681) | core | Exclude (default) or regress out non-specific gene groups. |
| [`cell.annotate.score_lineages`](../src/cellmcp/tools/annotate_tools.py#L47) | core | Score every lineage marker set per cell; return a per-cluster score matrix. |

## atlas

Reference atlases: CellTypist, Census, label transfer, orthologs.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.atlas.celltypist`](../src/cellmcp/tools/atlas_tools.py#L136) | full | CellTypist label transfer. Choose a tissue-matched model. |
| [`cell.atlas.census_celltypes`](../src/cellmcp/tools/atlas_tools.py#L329) | full | Inventory annotated cell types for a selected tissue in CELLxGENE Census. |
| [`cell.atlas.census_expression`](../src/cellmcp/tools/atlas_tools.py#L389) | full | Mean expression and detection fractions across cell types in Census. |
| [`cell.atlas.census_reference`](../src/cellmcp/tools/atlas_tools.py#L461) | full | Download a downsampled Census reference for label transfer. |
| [`cell.atlas.list_models`](../src/cellmcp/tools/atlas_tools.py#L86) | full | List CellTypist models, optionally filtering for skin and immune references. |
| [`cell.atlas.marker_lookup`](../src/cellmcp/tools/atlas_tools.py#L713) | full | Look up canonical markers for a cell type. Offline-safe. |
| [`cell.atlas.ortholog_map`](../src/cellmcp/tools/atlas_tools.py#L680) | full | Map gene symbols across mouse and human using the shipped MGI table. Offline. |
| [`cell.atlas.search_datasets`](../src/cellmcp/tools/atlas_tools.py#L755) | full | Discover public datasets in CELLxGENE. Metadata only. |
| [`cell.atlas.train_model`](../src/cellmcp/tools/atlas_tools.py#L257) | full | Train a CellTypist model on your own annotated object. The high-value path. |
| [`cell.atlas.transfer_labels`](../src/cellmcp/tools/atlas_tools.py#L529) | full | kNN / ingest label transfer from a reference handle, with a confusion table. |

## ccc

Cell-cell communication: LIANA and CellChat, with a min-cells floor.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.ccc.cellchat_compare`](../src/cellmcp/tools/ccc_tools.py#L398) | full | mergeCellChat: information-flow scatter and pathway x split heatmap. |
| [`cell.ccc.cellchat_r`](../src/cellmcp/tools/ccc_tools.py#L354) | full | CellChat via the R bridge, per split group. |
| [`cell.ccc.liana`](../src/cellmcp/tools/ccc_tools.py#L42) | full | LIANA rank_aggregate ligand-receptor scoring, run per context group. |
| [`cell.ccc.liana_differential`](../src/cellmcp/tools/ccc_tools.py#L174) | full | Differential ligand-receptor table between two LIANA contexts. |
| [`cell.ccc.plot_chord`](../src/cellmcp/tools/ccc_tools.py#L436) | full | Chord diagram for chosen sources, targets and pathways. |
| [`cell.ccc.plot_lr_dotplot`](../src/cellmcp/tools/ccc_tools.py#L281) | full | Dotplot of top ligand-receptor pairs for chosen source/target populations. |

## cite

Search public PubMed records or export local references and BibTeX.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`bio.cite.export`](../src/cellmcp/tools/cite_tools.py#L381) | general | Export up to 50 PubMed articles as BibTeX, a linked text bibliography and .nbib. |
| [`bio.cite.search`](../src/cellmcp/tools/cite_tools.py#L328) | general | Search PubMed by relevance and preserve a metadata snapshot for offline citation. |

## cluster

Neighbours, UMAP, Leiden, resolution sweep, marker ranking, cluster QC.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.cluster.cluster_qc`](../src/cellmcp/tools/cluster_tools.py#L370) | core | Per-cluster QC: size, depth, %mt, doublet fraction, sample composition entropy. |
| [`cell.cluster.leiden`](../src/cellmcp/tools/cluster_tools.py#L104) | core | Leiden clustering. |
| [`cell.cluster.leiden_sweep`](../src/cellmcp/tools/cluster_tools.py#L190) | core | Sweep resolutions; report n_clusters, silhouette, stability, and a recommendation. |
| [`cell.cluster.marker_genes`](../src/cellmcp/tools/cluster_tools.py#L289) | core | Rank genes per cluster; full table exposed as a resource. |
| [`cell.cluster.neighbors`](../src/cellmcp/tools/cluster_tools.py#L16) | core | Build the kNN graph. |
| [`cell.cluster.umap`](../src/cellmcp/tools/cluster_tools.py#L63) | core | Compute the UMAP embedding. |

## context

Find literal passages in one selected local research note.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`bio.context.search`](../src/cellmcp/tools/context_tools.py#L58) | general | Search one local note or report, returning short excerpts with one-based line numbers. |

## data

Read file metadata before loading a matrix or image.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`bio.data.inspect`](../src/cellmcp/tools/data_tools.py#L128) | general | Inspect local file metadata without reading observations, expression values or pixels. |

## de

Differential expression: pseudobulk (default) and cell-wise (exploratory).

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.de.compare_methods`](../src/cellmcp/tools/de_tools.py#L796) | core | Concordance between two DE runs: Spearman rho and top-N Jaccard. |
| [`cell.de.deseq2_r`](../src/cellmcp/tools/de_tools.py#L863) | core | DESeq2 (R) cross-check on the same pseudobulk matrix. |
| [`cell.de.pseudobulk`](../src/cellmcp/tools/de_tools.py#L114) | core | Pseudobulk DE with PyDESeq2. The default and the recommendation. |
| [`cell.de.pseudobulk_matrix`](../src/cellmcp/tools/de_tools.py#L743) | core | Export the aggregated pseudobulk count matrix and sample metadata. |
| [`cell.de.timepoint_interaction`](../src/cellmcp/tools/de_tools.py#L614) | core | Test whether the condition effect changes over time (~ Type * Timepoint). |
| [`cell.de.wilcoxon`](../src/cellmcp/tools/de_tools.py#L491) | core | Cell-wise Wilcoxon. EXPLORATORY — p-values are pseudo-replicated. |

## doublet

Doublet calling (always per sample) and cluster-level enrichment.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.doublet.call`](../src/cellmcp/tools/doublet_tools.py#L31) | core | Call doublets per sample and write scores to obs. Does not filter. |
| [`cell.doublet.cluster_enrichment`](../src/cellmcp/tools/doublet_tools.py#L216) | core | Per-cluster doublet fraction with a binomial test. |
| [`cell.doublet.filter`](../src/cellmcp/tools/doublet_tools.py#L284) | core | Remove predicted doublets and mint a new handle. |

## enrich

ORA, GSEA, TF activity, per-cell signature and Hallmark scoring.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.enrich.gsea`](../src/cellmcp/tools/enrich_tools.py#L252) | core | GSEA prerank on the full ranked list. Preferred over ORA when power allows. |
| [`cell.enrich.list_libraries`](../src/cellmcp/tools/enrich_tools.py#L57) | core | Curated enrichment-library recommendations for a question type. |
| [`cell.enrich.ora`](../src/cellmcp/tools/enrich_tools.py#L107) | core | Over-representation of a DE result's up/down gene sets using local GMT files. |
| [`cell.enrich.score_hallmark`](../src/cellmcp/tools/enrich_tools.py#L493) | core | Score MSigDB Hallmark sets per cell, mouse-native where it matters. |
| [`cell.enrich.score_panel`](../src/cellmcp/tools/enrich_tools.py#L429) | core | Score a whole shipped panel of signatures at once. Works offline. |
| [`cell.enrich.score_signature`](../src/cellmcp/tools/enrich_tools.py#L358) | core | Score a gene signature per cell (score_genes / AUCell / ssGSEA). |
| [`cell.enrich.tf_activity`](../src/cellmcp/tools/enrich_tools.py#L568) | core | TF activity from a DE result via decoupler + CollecTRI (preferred over ORA). |

## export

Notebook, project report, methods draft and reproducibility bundle.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.export.bundle`](../src/cellmcp/tools/export_tools.py#L712) | general | Package registered results, references, project history and checksums. |
| [`cell.export.methods_paragraph`](../src/cellmcp/tools/export_tools.py#L447) | general | Draft a methods section from the provenance log. DRAFT ONLY. |
| [`cell.export.notebook`](../src/cellmcp/tools/export_tools.py#L146) | general | Assemble every logged step into a runnable .ipynb / .Rmd. |
| [`cell.export.report`](../src/cellmcp/tools/export_tools.py#L304) | general | Project narrative with figures, tables, citations, decisions and failed steps. |

## figure

Publication figures, plotted values and a reusable plotting script.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`bio.figure.kmeans_heatmap`](../src/cellmcp/tools/heatmap_tools.py#L222) | general | Cluster genes by expression profile and plot a heatmap with optional enrichment. |
| [`bio.figure.plot`](../src/cellmcp/tools/figure_tools.py#L161) | general | Draw scatter, box or volcano figures from a local table or project artifact. |
| [`bio.figure.split_umap`](../src/cellmcp/tools/umap_tools.py#L202) | general | Split an existing UMAP by group with shared axes and a common legend or scale. |
| [`bio.figure.volcano_enrichment`](../src/cellmcp/tools/volcano_tools.py#L194) | general | Plot a volcano and directional enrichment from all tested genes and a local GMT. |

## genome

Alignment summaries and interval overlaps via samtools and bedtools.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`bio.genome.flagstat`](../src/cellmcp/tools/genome_tools.py#L117) | general | Summarize a local BAM using samtools flagstat, split by QC pass/fail. |
| [`bio.genome.intersect`](../src/cellmcp/tools/genome_tools.py#L202) | general | Count overlapping B intervals per A interval with bedtools intersect -c. |

## help

Catalog, argument details and workflow guidance.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.help.explain_tool`](../src/cellmcp/tools/help_tools.py#L116) | general | Full docstring and argument list for one tool. |
| [`cell.help.list_tools`](../src/cellmcp/tools/help_tools.py#L46) | general | List available tools, optionally filtered by category. |
| [`cell.help.workflow`](../src/cellmcp/tools/help_tools.py#L89) | general | State-aware next steps: reads the project and tells you what to do next. |

## integrate

Normalization, HVG, PCA, Harmony and alternative batch correction.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.integrate.alternative`](../src/cellmcp/tools/integrate_tools.py#L407) | core | scVI / Scanorama / BBKNN behind the same signature as harmony. |
| [`cell.integrate.assess`](../src/cellmcp/tools/integrate_tools.py#L482) | core | Batch mixing vs label preservation, before and after integration. |
| [`cell.integrate.harmony`](../src/cellmcp/tools/integrate_tools.py#L264) | core | Harmony batch correction, with a confounding guard. |
| [`cell.integrate.preprocess`](../src/cellmcp/tools/integrate_tools.py#L85) | core | Restore counts, normalize, log1p, HVG, scale, PCA. |

## io

Ingest and handles: load 10x/h5ad/mtx/Seurat, describe, lineage, save.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.io.attach_counts`](../src/cellmcp/tools/io_tools.py#L363) | core | Attach raw counts from a separate matrix to a counts-free handle. |
| [`cell.io.build_multisample`](../src/cellmcp/tools/io_tools.py#L516) | core | Concatenate per-sample inputs into one annotated object. The normal entry point. |
| [`cell.io.cache_status`](../src/cellmcp/tools/io_tools.py#L725) | core | In-memory AnnData cache state. |
| [`cell.io.describe`](../src/cellmcp/tools/io_tools.py#L632) | core | Shape, obs schema, layers, embeddings. |
| [`cell.io.lineage`](../src/cellmcp/tools/io_tools.py#L659) | core | ASCII lineage tree of dataset handles. |
| [`cell.io.load_10x`](../src/cellmcp/tools/io_tools.py#L175) | core | Load a CellRanger filtered matrix. |
| [`cell.io.load_h5ad`](../src/cellmcp/tools/io_tools.py#L229) | core | Load an existing .h5ad. |
| [`cell.io.load_mtx_export`](../src/cellmcp/tools/io_tools.py#L274) | core | Load the SCE mtx-export layout (matrix/genes/barcodes/metadata). |
| [`cell.io.load_seurat_rds`](../src/cellmcp/tools/io_tools.py#L478) | core | Convert a Seurat .rds to h5ad via the R bridge. |
| [`cell.io.save_h5ad`](../src/cellmcp/tools/io_tools.py#L697) | core | Export a handle to an .h5ad path. |
| [`cell.io.set_label`](../src/cellmcp/tools/io_tools.py#L674) | core | Give a handle a human alias. |

## memory

Project memory: open/resume, brief, annotations, parameters, decisions, notes.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.memory.brief`](../src/cellmcp/tools/memory_tools.py#L150) | general | THE resume call: full project state in <=1500 tokens. |
| [`cell.memory.export`](../src/cellmcp/tools/memory_tools.py#L430) | general | Export the whole project memory as markdown or JSON. |
| [`cell.memory.get_annotations`](../src/cellmcp/tools/memory_tools.py#L226) | core | Read back recorded annotations with their rationales. |
| [`cell.memory.get_param`](../src/cellmcp/tools/memory_tools.py#L313) | core | Read a recorded parameter. |
| [`cell.memory.list_params`](../src/cellmcp/tools/memory_tools.py#L329) | core | List all recorded parameters. |
| [`cell.memory.list_projects`](../src/cellmcp/tools/memory_tools.py#L128) | general | List every project under the project root. |
| [`cell.memory.note`](../src/cellmcp/tools/memory_tools.py#L370) | general | Append a free-text note. |
| [`cell.memory.open_project`](../src/cellmcp/tools/memory_tools.py#L20) | general | Create or re-attach a project; returns a resume briefing. |
| [`cell.memory.record_annotation`](../src/cellmcp/tools/memory_tools.py#L169) | core | Record cluster->label assignments with evidence and rationale. |
| [`cell.memory.record_decision`](../src/cellmcp/tools/memory_tools.py#L344) | general | Record a non-parametric choice and the alternatives rejected. |
| [`cell.memory.revise_annotation`](../src/cellmcp/tools/memory_tools.py#L253) | core | Supersede an annotation with a new label; never deletes. |
| [`cell.memory.search`](../src/cellmcp/tools/memory_tools.py#L390) | general | Full-text search over rationales, decisions and notes. |
| [`cell.memory.set_param`](../src/cellmcp/tools/memory_tools.py#L283) | core | Record a named, reusable threshold with its rationale. |
| [`cell.memory.timeline`](../src/cellmcp/tools/memory_tools.py#L407) | general | Compact provenance log. |

## meta

Sample metadata, categorical ordering, colour palettes.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.meta.annotate_samples`](../src/cellmcp/tools/meta_tools.py#L15) | core | Attach a per-sample metadata table to obs. |
| [`cell.meta.assign_palette`](../src/cellmcp/tools/meta_tools.py#L264) | core | Assign and persist a colour palette for a categorical obs column. |
| [`cell.meta.get_palette`](../src/cellmcp/tools/meta_tools.py#L324) | core | Read back a recorded palette. |
| [`cell.meta.make_composite`](../src/cellmcp/tools/meta_tools.py#L207) | core | Combine obs columns into one, e.g. Type_Timepoint = "Burn D7". |
| [`cell.meta.order_categorical`](../src/cellmcp/tools/meta_tools.py#L156) | core | Set the category order for an obs column (D7 < D10 < D14, not alphabetical). |
| [`cell.meta.parse_sample_names`](../src/cellmcp/tools/meta_tools.py#L89) | core | Regex named groups from sample names into obs columns. |

## pathway

Offline over-representation using the full tested background.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`bio.pathway.ora`](../src/cellmcp/tools/pathway_tools.py#L10) | general | Test local gene sets against a supplied universe. Never uploads identifiers. |

## plot

Single-cell figures include UMAPs, dotplots, volcano grids, enrichment tiles, legends.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.plot.custom`](../src/cellmcp/tools/plot_tools.py#L657) | core | Run your own matplotlib against the house style. For figures no tool covers. |
| [`cell.plot.de`](../src/cellmcp/tools/plot_tools.py#L445) | core | Differential-expression figures: volcano grid, enrichment tile, or both. |
| [`cell.plot.matrix`](../src/cellmcp/tools/plot_tools.py#L289) | core | Gene-by-group matrix as a dotplot or a heatmap. |
| [`cell.plot.umap`](../src/cellmcp/tools/plot_tools.py#L47) | core | UMAP: a panel per colour key, or faceted by a categorical, with optional highlighting. |

## qc

Per-sample QC statistics, threshold discovery, filtering, ambient RNA.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.qc.apply_filters`](../src/cellmcp/tools/qc_tools.py#L746) | core | Apply thresholds and mint a new filtered handle. |
| [`cell.qc.cell_cycle_score`](../src/cellmcp/tools/qc_tools.py#L950) | core | Organism-aware S/G2M phase scoring. |
| [`cell.qc.estimate_ambient`](../src/cellmcp/tools/qc_tools.py#L1006) | core | Per-sample ambient RNA contamination fraction (SoupX/DecontX). |
| [`cell.qc.plot_sample_stats`](../src/cellmcp/tools/qc_tools.py#L844) | core | Violin/scatter QC grid per sample with threshold lines drawn. |
| [`cell.qc.preview_filters`](../src/cellmcp/tools/qc_tools.py#L659) | core | Dry-run a threshold set: cells lost per sample and their marker profile. |
| [`cell.qc.recommend_thresholds`](../src/cellmcp/tools/qc_tools.py#L454) | core | MAD-based (default) or platform-preset filtering thresholds, with rationale. |
| [`cell.qc.sample_stats`](../src/cellmcp/tools/qc_tools.py#L172) | core | Per-sample QC statistics, ambient probes, and quality flags. |

## runtime

Runtime status, local R library, version manifest, vetted R scripts.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.runtime.create`](../src/cellmcp/tools/runtime_tools.py#L62) | core | Build the managed Python (uv) or R (renv) environment. Shared; build once. |
| [`cell.runtime.exec_python`](../src/cellmcp/tools/runtime_tools.py#L649) | core | Run arbitrary Python in the managed venv. Needs --allow-raw-exec. |
| [`cell.runtime.exec_r`](../src/cellmcp/tools/runtime_tools.py#L551) | core | Run a named, vetted R script against a handle. No arbitrary code. |
| [`cell.runtime.exec_r_raw`](../src/cellmcp/tools/runtime_tools.py#L591) | core | Run arbitrary R. Disabled unless the server was started with --allow-raw-exec. |
| [`cell.runtime.manifest`](../src/cellmcp/tools/runtime_tools.py#L479) | general | Full version table for both runtimes. A deliverable, not a debug tool. |
| [`cell.runtime.status`](../src/cellmcp/tools/runtime_tools.py#L25) | core | Python and R runtime availability, image digest, vetted script list. |

## sub

Subclustering with proper re-normalization; drop clusters; map labels back.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.sub.drop_clusters`](../src/cellmcp/tools/subcluster_tools.py#L230) | core | Remove contaminating sub-clusters. `reason` is required and is recorded. |
| [`cell.sub.extract`](../src/cellmcp/tools/subcluster_tools.py#L24) | core | Subset to chosen labels and restore raw counts for re-normalization. |
| [`cell.sub.map_back`](../src/cellmcp/tools/subcluster_tools.py#L370) | core | Write sub-labels onto the parent object by barcode. |
| [`cell.sub.pipeline`](../src/cellmcp/tools/subcluster_tools.py#L136) | core | extract -> preprocess -> harmony -> neighbors -> umap -> leiden -> markers, one call. |
| [`cell.sub.recluster`](../src/cellmcp/tools/subcluster_tools.py#L303) | core | Re-run preprocess -> harmony -> neighbors -> umap -> leiden after dropping cells. |

## table

Summaries, independent comparisons and PCA from local quantitative tables.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`bio.table.compare`](../src/cellmcp/tools/table_tools.py#L95) | general | Compare independent groups by two-sided Welch t-tests on continuous measurements. |
| [`bio.table.inspect`](../src/cellmcp/tools/table_tools.py#L39) | general | Inspect a local table's dimensions, field types, missing and distinct counts. |
| [`bio.table.pca`](../src/cellmcp/tools/table_tools.py#L147) | general | Run centered PCA on a complete sample-by-feature matrix. |
| [`bio.table.summarize`](../src/cellmcp/tools/table_tools.py#L62) | general | Summarize each numeric feature, optionally by group, ignoring missing values. |

## traj

Trajectories: principal graph, PAGA, DPT, CellRank real-time kernel.

| Tool | First profile | Purpose |
| --- | --- | --- |
| [`cell.traj.cellrank`](../src/cellmcp/tools/traj_tools.py#L485) | full | CellRank RealTimeKernel — uses the actual experimental timepoints. |
| [`cell.traj.dpt`](../src/cellmcp/tools/traj_tools.py#L426) | full | Diffusion pseudotime from a root cell. |
| [`cell.traj.monocle`](../src/cellmcp/tools/traj_tools.py#L143) | full | Principal-graph trajectory with auditable root selection and a time sanity check. |
| [`cell.traj.paga`](../src/cellmcp/tools/traj_tools.py#L368) | full | PAGA connectivity graph over clusters. |
| [`cell.traj.pseudotime_genes`](../src/cellmcp/tools/traj_tools.py#L563) | full | Genes varying along pseudotime, with a binned heatmap. |

Regenerate with `python scripts/tool_catalog.py` from the development environment.

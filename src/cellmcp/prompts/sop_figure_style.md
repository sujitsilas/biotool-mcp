# Prepare figures and verify the final export

## Choose the data and the figure

- For local CSV or TSV measurements and registered table IDs, use
  `bio.figure.plot(source=source, x=x, y=y, kind="scatter", group=group, group_order=levels, id_column=sample_key)`.
  Use `kind="box"` with a categorical x and no separate group. Points are
  individual observations. Verify what each row represents.
- For a volcano plot use `bio.figure.plot(source=results, x=effect, y="padj", kind="volcano", x_label=contrast_label, padj_threshold=alpha, effect_threshold=cutoff)`.
  Pass signed effects and adjusted P values on their original scales. Include
  the direction and units of the contrast. Check exclusions and any display
  cap applied to zero P values.
- For a complete differential expression table, use `bio.figure.volcano_enrichment`
  with positive test versus reference log2 effects and a matching local GMT.
  Confirm the eligible background, filtering and contrast before interpreting.
- For ordered normalized condition means, use `bio.figure.kmeans_heatmap`.
  Inspect the cluster assignments and silhouette sweep before choosing modules.
- For a shared embedding use `bio.figure.split_umap` with an H5AD, project
  dataset ID or coordinate table. Check the split field and common color scale.
- For an AnnData handle in core or full, use
  `cell.plot.umap(dataset_id=ds, color=[key])`,
  `cell.plot.matrix(dataset_id=ds, groupby=key, genes=markers, kind="dot")`
  or `cell.plot.de(kind="volcano", de_run_id=de_id)` as appropriate.
  Set unique output prefixes when revising earlier panels. Match any marker
  panel to the tissue and organism.

## Preserve group identity

Use the same label, color and marker for each group across panels. Scatter,
box and categorical split UMAP plots share up to eight slots per grouping
column. The first four symbols are filled and the next four use distinct
open shapes. Give the full `group_order` on the first call, including groups
absent from that panel. Split larger sets across panels. For single-cell plots, inspect
`cell.meta.get_palette(key=key, dataset_id=ds)` before changing colors.
Check grayscale, contrast on the actual background and color vision
accessibility. Use shapes, labels or separate panels where colors overlap.

## Check the print layout

Apply any specified journal limits. Otherwise aim for 89 or 183 mm width,
11 pt bold axis titles, 9 pt ticks and legends, and a short 12 pt bold title
at final placement. Include units and explain denominators and uncertainty.
Widen or split crowded panels. Inspect the actual export for clipped labels,
overlap, font substitutions and raster resolution.

The table tool writes PDF, SVG and 600 dpi PNG with `points.csv` and
`redraw.py`. Keep them together. Single-cell plotting tools use separate
size profiles and usually write PDF and PNG. Verify dimensions at placement.
Keep the source tables, figure parameters, plotting code and any manual edits.

## Custom figures

The optional `cell.plot.custom` tool runs Python. Use only trusted, reviewed
code when explicitly enabled. The shared `style()` context serializes changes
to process-wide Matplotlib settings. For print-sized figures use this pattern
and replace the example labels and data.

```python
from cellmcp.style.rcparams import style, savefig

with style("publication"):
    fig, ax = plt.subplots(figsize=(89 / 25.4, 85 / 25.4))
    ax.scatter(x_values, y_values)
    ax.set(xlabel=x_title, ylabel=y_title)
    paths = savefig(fig, FIGDIR / "measurement_panel", hero=True)
    plt.close(fig)
```

For each figure compare plotted values, groups and exclusions against the
source. Record transformations, sample sizes, statistical tests and correction
families where relevant. Label figures as drafts until these checks pass.

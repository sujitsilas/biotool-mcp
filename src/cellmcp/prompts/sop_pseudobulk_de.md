# Compare conditions with pseudobulk differential expression

Use biological replicates for inference. Verify a raw counts layer and one
condition per independent sample. Resolve repeated measurements, technical
replicates and any confounding before fitting a model. Use the actual column
names and define `test` and `reference` in that order.

1. Inspect `cell.de.pseudobulk_matrix(dataset_id=ds, label_key=label_key, sample_key=sample_key, metadata_keys=design_columns)`.
   Check sample-by-label coverage, missing combinations and replicate counts.
2. Preview `cell.de.pseudobulk(dataset_id=ds, label_key=label_key, sample_key=sample_key, condition_key=condition_key, contrast=[test, reference], covariates=blocks, min_samples_per_arm=3, exclude_gene_groups=[], dry_run=True)`.
   Supply justified blocking factors or `[]` for an unblocked design. Review
   exclusions before changing the gene universe. Choose minimum cell and
   replicate requirements before inspecting significance.
3. Fit the reviewed design with `dry_run=False`. Keep `summary.run_id` as `de_id`.
   Check the actual design, warnings, `skipped`, `dropped_levels`, `n_dropped_units`
   and per-label tables. A positive log2 fold change favors the test arm.
   Report underpowered labels explicitly. Cell-wise tests are exploratory.
4. Use `cell.plot.de(kind="volcano", de_run_id=de_id, fdr=alpha, lfc=cutoff)`.
   Check the plotted limits, adjusted P values and the direction of highlighted
   genes against the corresponding source table.
5. For over-representation analysis, choose a local GMT with matching gene
   identifiers. Run `cell.enrich.ora(de_run_id=de_id, label=population, library=local_gmt, fdr=alpha, lfc=cutoff)`.
   Check the tested background derived from the DE table, reported overlap,
   library version, thresholds and multiple-testing family. Keep the full
   results separately from terms selected for display.
6. For a nonempty result, pass its `summary.run_id` as `ora_id` to
   `cell.plot.de(kind="enrichment", enrich_run_ids=[ora_id])`. Use a separate
   panel per population and record any terms excluded from display.

# Check single-cell quality and preview filtering

Use the raw-counts handle as `ds`. Set `sample_key` to the actual library column.
Keep thresholds specific to the assay and biological question.

1. Run `cell.qc.sample_stats(dataset_id=ds, sample_key=sample_key)`.
   Review the full table, flags, gene coverage and chemistry. Compare library
   size, detected genes, mitochondrial fraction and complexity across samples.
   Interpret keratin and collagen probes only where those markers are relevant.
2. Use `cell.qc.recommend_thresholds(dataset_id=ds, sample_key=sample_key, method="mad")`.
   Compare `summary.cohort` with the per-sample table and platform preset.
   A null mitochondrial cutoff leaves that filter inactive. Check whether an
   apparent neutrophil loss or another low-RNA population explains outliers.
3. Pass one reviewed threshold dictionary as `limits` to both
   `cell.qc.plot_sample_stats(dataset_id=ds, sample_key=sample_key, thresholds=limits)`
   and `cell.qc.preview_filters(dataset_id=ds, sample_key=sample_key, thresholds=limits)`.
   Check retention by sample, `lost_by_lineage` and `neutrophil_risk`. Investigate
   disproportionate losses and repeat the preview after any revision.
4. Save the thresholds with `cell.memory.set_param(name="qc.thresholds", value=limits, rationale=reason)`.
   Call `cell.qc.apply_filters(dataset_id=ds, sample_key=sample_key, thresholds=limits, dry_run=True)`.
   Include any planned `exclude_samples` in this dry run. Review the combined loss.
   Apply with the same arguments and `dry_run=False` after review. Above 30% loss
   get explicit confirmation before adding `confirm=True`.
5. On the filtered handle, use `cell.doublet.call(dataset_id=ds, method="scrublet", sample_key=sample_key)`.
   Compare predictions with marker coexpression and cluster enrichment before
   removing cells. Record chemistry limitations and any failed libraries.

# Assign major cell types using markers and sample context

Update `ds` after each successful transformation. Keep the QC and pre-integration
handles for comparison. Use a marker panel appropriate to the organism and tissue.

1. Run `cell.integrate.preprocess(dataset_id=ds, n_hvg=2000, hvg_flavor="seurat", exclude_gene_groups=[])`.
   Review feature selection and the PCA. Document any study-specific exclusions.
2. If technical batches need correction, check the batch-by-condition design.
   Use `cell.integrate.harmony(dataset_id=ds, batch_key=batch_key, biological_key=condition_key)`
   only when supported by that design. Respect a confounding warning. Compare
   `cell.integrate.assess(dataset_id=ds, batch_key=batch_key)` with marker evidence
   for retained biology. Choose `rep` as `"X_pca"` or `"X_pca_harmony"` accordingly.
3. Run `cell.cluster.neighbors(dataset_id=ds, use_rep=rep)`, then
   `cell.cluster.umap(dataset_id=ds)`. Check resolution sensitivity with
   `cell.cluster.leiden_sweep(dataset_id=ds)`. Use
   `cell.cluster.leiden(dataset_id=ds, resolution=resolution)` and keep
   `summary.cluster_key` as `key`.
4. Check `cell.cluster.cluster_qc(dataset_id=ds, cluster_key=key, sample_key=sample_key)`.
   Investigate sample-specific clusters. Get exploratory markers with
   `cell.cluster.marker_genes(dataset_id=ds, groupby=key, method="wilcoxon")`.
   Compare the ranked genes with positive and negative markers in
   `cell.plot.matrix(dataset_id=ds, groupby=key, genes=markers, kind="dot")`.
5. The bundled lineage priors are skin-focused. For a matching tissue, optionally
   run `cell.annotate.score_lineages(dataset_id=ds, cluster_key=key)` followed by
   `cell.annotate.marker_report(dataset_id=ds, cluster_key=key)`. Review proposals
   against independent evidence. Give uncertain clusters an explicit label.
6. Map every cluster with `cell.annotate.apply_labels(dataset_id=ds, cluster_key=key, mapping=labels, new_key="cell_types")`.
   On the labeled handle, record `cell.memory.record_annotation(dataset_id=ds, obs_key="cell_types", mapping=labels, rationale=reason, evidence=evidence)`.
   Inspect `cell.plot.umap(dataset_id=ds, color=["cell_types"], split_by=sample_key)`.

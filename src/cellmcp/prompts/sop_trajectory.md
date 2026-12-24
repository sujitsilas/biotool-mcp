# Evaluate a candidate trajectory

Use the full profile. Choose a biologically plausible compartment, embedding
and root state before fitting. Record the independent evidence for direction.
Pseudotime is an inferred ordering. Its units do not measure elapsed time.

1. Inspect `cell.io.describe(dataset_id=ds)` for a suitable representation,
   cell-state labels and any measured timepoints. Check that every proposed
   split contains the chosen root label.
2. Run `cell.traj.monocle(dataset_id=ds, cluster_key=state_key, root_label=root, basis=rep, time_key=time_key)`.
   Keep the returned handle as `ordered` and `summary.pseudotime_key` as `pt`.
   Record `implementation` and review `per_split` for root purity, leaf status,
   fallback selection and sample coverage. Optional `split_by` fits separate
   graphs with independently normalized pseudotime scales.
3. Compare plausible representations such as PCA and UMAP. UMAP distances depend
   on the visualization settings. Review `rho_pseudotime_vs_timepoint` where
   available. Investigate weak or reversed agreement with measured time.
4. For an alternative ordering, try
   `cell.traj.dpt(dataset_id=ds, label_key=state_key, root_label=root, time_key=time_key)`
   on a handle with a neighbor graph. With real timepoints and the optional
   backend, consider `cell.traj.cellrank(dataset_id=ds, time_key=time_key, use_rep=rep)`.
5. Use `cell.traj.pseudotime_genes(dataset_id=ordered, pseudotime_key=pt)` for
   exploratory associations. Check the contribution of each biological sample
   and avoid pooling separately fitted graphs for this analysis.
6. Record the selected approach, uncertainty and sensitivity to the root with
   `cell.memory.record_decision(question=question, choice=method, rationale=reason)`.

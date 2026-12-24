# Resolve subtypes within a compartment

Save the labeled parent as `parent`. Use the new subset handle as `sub` after
each transformation. Recompute variable features and the embedding within the
subset so the analysis can resolve variation inside the selected populations.

1. Check labels and size with
   `cell.sub.extract(dataset_id=parent, label_key="cell_types", labels=selected, dry_run=True)`.
   Confirm that raw counts exist and several samples support the selection.
2. For a first pass without batch correction, use
   `cell.sub.pipeline(dataset_id=parent, label_key="cell_types", labels=selected, resolution=resolution, skip_harmony=True, exclude_gene_groups=[])`.
   Read `summary.cluster_key` as `key`. For a more tailored analysis, start with
   `cell.sub.extract(dataset_id=parent, label_key="cell_types", labels=selected)`
   and follow the first-pass workflow including the batch design check.
3. Review `cell.cluster.cluster_qc(dataset_id=sub, cluster_key=key, sample_key=sample_key)`
   and `cell.plot.matrix(dataset_id=sub, groupby=key, genes=markers)`.
   Verify that candidate subtypes have consistent markers across samples.
4. For a supported exclusion, preview
   `cell.sub.drop_clusters(dataset_id=sub, cluster_key=key, clusters=remove, reason=reason, dry_run=True)`.
   Obtain confirmation before applying it with `confirm=True`. Rebuild features,
   neighbors, clusters and marker evidence after exclusion.
5. Apply `cell.annotate.apply_labels(dataset_id=sub, cluster_key=key, mapping=labels, new_key="subtype")`
   and record `cell.memory.record_annotation(dataset_id=sub, obs_key="subtype", mapping=labels, rationale=reason)`.
6. Preview `cell.sub.map_back(sub_dataset_id=sub, parent_dataset_id=parent, obs_key="subtype", dry_run=True)`.
   Investigate unmatched barcodes and resolve any lineage mismatch. The default
   minimum match rate is 95%. Apply to a new parent handle after review.

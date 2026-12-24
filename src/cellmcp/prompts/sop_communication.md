# Explore ligand–receptor signals across contexts

Use the full profile and reviewed population labels. Expression data generate
hypotheses about signaling. Direct evidence of an interaction requires additional
measurements.

1. Check which populations and biological replicates are present in each
   context. If the comparison spans two factors, create a context column with
   `cell.meta.make_composite(dataset_id=ds, keys=[condition_key, time_key], new_key="context")`.
   Use the returned handle for subsequent calls.
2. LIANA requires the optional backend and access to a public resource. Confirm
   network permission before use. Preview
   `cell.ccc.liana(dataset_id=ds, label_key=label_key, groupby_context="context", method="rank_aggregate", dry_run=True)`.
   Check the organism, resource and minimum cell count, then run the approved
   analysis with `dry_run=False`. Retain the original `summary.run_id` as `lr_id`.
   Review each context and any populations omitted for low cell counts.
3. Use `cell.ccc.plot_lr_dotplot(run_id=lr_id, context=arm_a, sources=senders, targets=receivers)`
   for each arm. Check comparable populations and expression coverage. Compare
   matched pairs with `cell.ccc.liana_differential(run_id=lr_id, context_a=arm_a, context_b=arm_b)`.
   Interpret the score difference as descriptive. Check the specificity field
   and whether each pair appears in both contexts.
4. If CellChat is available locally, check `cell.runtime.status()` and run
   `cell.ccc.cellchat_r(dataset_id=ds, label_key=label_key, split_by="context", organism=species)`.
   Only use `cell.ccc.cellchat_compare(run_ids=ids)` with at least two compatible
   CellChat run IDs. A single split run returns one ID.
5. Save the context definitions, exclusions, replicate limitations and candidate
   pairs with `cell.memory.note(tag="communication", body=assessment)`.

# Compare relative cell abundance

Confirm the biological replicate, sample denominator and cell labels before
comparing groups. Check for changes in recovery or filtering across conditions.

1. Run `cell.abundance.proportions(dataset_id=ds, label_key=label_key, sample_key=sample_key, group_keys=[condition_key])`.
   For a planned stratification, add the stratum as the second group key. Check
   each denominator and count independent samples per arm. The plotted stars
   use individual test P values. Address multiplicity before making claims.
2. Relative fractions sum to one. An expanding population can lower other
   fractions even if the absolute counts are stable. For a compositional model
   where available, review the reference population and use
   `cell.abundance.sccoda(dataset_id=ds, label_key=label_key, condition_key=condition_key, sample_key=sample_key, reference_cell_type=reference_label)`.
3. For neighborhood-level shifts, use a handle with exactly the two relevant
   conditions and sufficient independent samples. Run
   `cell.abundance.milo_py(dataset_id=ds, label_key=label_key, sample_key=sample_key, condition_key=condition_key, contrast=[test, reference], covariates=blocks, use_rep=rep)`.
   Verify the embedding and fitted design. Resolve any dropped or confounded
   covariates. The Python implementation applies Benjamini–Hochberg adjustment.
4. Where available, compare with the R implementation using
   `cell.abundance.milo_r(dataset_id=ds, label_key=label_key, sample_key=sample_key, condition_key=condition_key, contrast=[test, reference], covariates=blocks, use_rep=rep)`.
   Record the backend, adjustment and sensitivity to the neighborhood settings.
5. Save the choice of method and limitations with
   `cell.memory.record_decision(question=question, choice=method, rationale=reason)`.

# Investigate mixed marker programs

A mixed profile can reflect a cell state, ambient RNA, a doublet or a merged
cluster. Preserve the original handle and compare candidate explanations.

1. Review `cell.plot.matrix(dataset_id=ds, groupby=label_key, genes=markers)`
   with study-specific markers. For a tissue represented by the built-in
   skin-oriented reference, use
   `cell.annotate.contamination_audit(dataset_id=ds, label_key=label_key, sample_key=sample_key)`.
   Treat `likely_cause` as a hypothesis. Check whether the pattern recurs across
   independent samples and whether the reference covers the observed populations.
2. For diffuse low-level signal, check the R backend with `cell.runtime.status()`.
   Estimate ambient RNA with
   `cell.qc.estimate_ambient(dataset_id=ds, method="decontx", sample_key=sample_key, apply_correction=False)`.
   Review per-sample estimates before choosing correction. If applied, verify
   the new count layer and rerun preprocessing from the returned handle.
3. For cells with doublet calls, check
   `cell.doublet.cluster_enrichment(dataset_id=ds, cluster_key=key)`.
   Inspect mixed clusters with `cell.sub.extract(dataset_id=ds, label_key=label_key, labels=selected)`
   and repeat preprocessing and clustering. Retain coherent biological states
   unless there is independent evidence to remove them.
4. Where the reference fits, `cell.annotate.refine_loop(dataset_id=ds, label_key=label_key, auto_apply=False)`
   proposes follow-up actions. Review each proposed change and preview any
   filtering or feature removal before asking for confirmation. Excluding a
   gene from feature selection cannot estimate ambient RNA.
5. Record the evidence, alternatives and remaining uncertainty with
   `cell.memory.record_decision(question=question, choice=decision, rationale=reason, alternatives=options)`.

# Start or resume a single-cell project

Use the core or full profile. For measurement tables, use `bio.table.inspect(source=path)`.
In these examples, replace variables with actual paths, column names and values.
Use `ds` for the latest successful `dataset_id`. Keep earlier IDs to compare branches.

1. Call `cell.memory.open_project(name=project_name, organism=species, design_notes=design, output_dir=results_dir)`.
   Specify `"human"` or `"mouse"` for this workflow. Record the tissue, assay,
   independent biological units, repeat observations and experimental conditions.
   For an existing project, check `cell.memory.brief()` and `cell.io.lineage()`
   before loading another copy.
2. Choose one input route and pass the organism explicitly.
   - `cell.io.load_h5ad(path=path, organism=species)` for AnnData.
   - `cell.io.load_10x(path=path, sample_name=sample, organism=species, chemistry=chemistry)` for a single library.
   - `cell.io.build_multisample(inputs=rows, organism=species, chemistry=chemistry)`
     for multiple libraries. Each row needs `path` and a unique `sample`. Additional
     fields such as `condition`, `timepoint` and `batch` become observation metadata.
   Resolve gene naming or organism mismatches against the source annotation.
3. Check `cell.io.describe(dataset_id=ds)` and the observation schema. Confirm
   dimensions, cell identifiers, sample assignments and the raw counts layer.
   If counts are absent, use `cell.io.attach_counts(dataset_id=ds, path=counts_path)`
   only with matched raw measurements. Never reconstruct counts from scaled values.
4. Verify sample metadata before filtering. The multisample loader maps `sample`
   to `Sample` and `condition` to `Type`. Use the actual column names in subsequent
   calls. For ordered groups, use `cell.meta.order_categorical(dataset_id=ds, key=time_key, order=levels)`.
5. Record unresolved questions with `cell.memory.note(tag="setup", body=notes)`.
   Proceed to per-sample QC once the experimental design and counts are clear.

# From assay measurements to an auditable figure

1. Open a named project with `cell.memory.open_project`. Add the biological
   question and experimental unit to the design notes. Use a separate output
   directory if the input directory is shared.
2. Call `bio.data.inspect(path=source)` for a bounded metadata preview. Use
   `bio.table.inspect(source=source)` to check types, missing values and distinct
   counts. Resolve units and technical replicates before testing.
3. Run `bio.table.summarize(source=source, features=measurements, group_by=condition)`.
   If groups are independent, preview `bio.table.compare(source=source, features=measurements, group_by=condition, group_a=test, group_b=reference, sample_id=unit, dry_run=True)`.
   Confirm direction and sample counts before running. Use a model appropriate
   to the design for paired, repeated, adjusted or raw count data.
4. For a complete matrix of comparable samples, call
   `bio.table.pca(source=source, features=measurements, sample_id=unit, group_by=condition)`.
   Plot its scores ID with `bio.figure.plot(source=scores, x="PC1", y="PC2", group=condition, id_column=unit)`.
   Label axes with the explained variance. For raw measurements use a box plot
   with individual points. Specify the full group order on the first panel.
5. Check plotted rows, missingness, effect direction, units, group identity and
   final print size. Retain the redraw script and point table. Record decisions
   with `cell.memory.note`, then follow the references and export workflow.

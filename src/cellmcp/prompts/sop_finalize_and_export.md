# Review and export a single-cell analysis

1. Check `cell.memory.brief()` for open flags and `cell.memory.timeline()` for
   failed steps. Review `cell.memory.get_annotations(include_superseded=True)`
   and verify that the current annotations have evidence and rationale.
2. Check `cell.io.lineage(dataset_id=ds)` against figure and table metadata.
   Give the selected handle a unique label with
   `cell.io.set_label(dataset_id=ds, label=final_label)`. Preserve earlier versions.
3. Use `cell.runtime.manifest()` for software versions. Review
   `cell.export.methods_paragraph()` as a draft against the actual designs,
   exclusions and backends. Cite the methods actually used. Use
   `bio.cite.export(source=local_records, pmids=selected_pmids)` for local
   PubMed records. Verify that each paper supports the corresponding claim.
4. Generate `cell.export.notebook(fmt="both")` and `cell.export.report(fmt="md")`.
   Read the code before execution. Inspect paths and reference-only steps,
   including R steps. Replay supported cells in a clean environment and
   compare with the saved results. Document any checks that remain open.
5. Generate `cell.memory.export(fmt="md")`. Preview
   `cell.export.bundle(include_objects=False, dry_run=True)`, then create
   the archive at a new path after reviewing its scope. Count matrices are
   optional and may be sensitive. The memory database and file paths may
   also contain confidential information.
6. Inspect the final archive. Check for files written to a separate output
   directory, the plotted data and scripts, references, environment records
   and any required inputs. Verify paths after relocation. Keep the bundle
   local unless sharing has been authorized.

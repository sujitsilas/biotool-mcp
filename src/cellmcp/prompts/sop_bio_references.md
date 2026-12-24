# Verify references and export the project

1. Inspect the successful steps with `cell.memory.timeline()`. Review the text
   and candidate PMIDs from `cell.export.methods_paragraph()`. Match each
   included claim to the actual run and underlying evidence.
2. Browse available local methods records with
   `bio.cite.export(source="methods", dry_run=True)`. Supply selected PMIDs or
   an approved local PubMed NBIB file. A snapshot may be out of date.
3. If the user approves a public search on a server started with `--online`,
   run `bio.cite.search(query=public_terms, allow_network=True)`. Never send
   private data, project text or gene lists. Inspect the retrieved papers and
   linked corrections. Remove irrelevant or retracted references.
4. Use `bio.cite.export(source=metadata_id, pmids=selected)` with the saved
   metadata ID. Review authors, title, journal, year, DOI and PMID against
   each original article. Preserve the metadata alongside the bibliography.
5. Export a notebook, report and archive with `cell.export.notebook()`,
   `cell.export.report()` and `cell.export.bundle()`. Review the ZIP manifest,
   paths, project log, sample identifiers and plotted values before sharing.

# Check local sequencing files and gene sets

1. Open the project with `cell.memory.open_project`. Use `bio.data.inspect`
   for H5AD, 10x HDF5 and image metadata before deciding what to load.
2. For BAM, `bio.genome.flagstat(source=bam)` counts records by flag. These
   counts include categories that overlap. Check the library design before
   interpreting them as reads, fragments or unique molecules.
3. For two headerless BED3 files on the same assembly and naming convention,
   run `bio.genome.intersect(a=regions, b=annotations)`. Review counts per
   region, including zeroes. Duplicate annotation rows count separately.
4. For gene sets choose an organism-matched local GMT. Supply a query and the
   full set of genes eligible for selection. Check identifier conventions and
   preview `bio.pathway.ora(query=hits, background=tested, library=gmt, dry_run=True)`.
   Run with the prespecified filters. Report term size, overlap, tested family,
   multiple-testing adjustment and display filters separately. Keep the full CSV.

# Changelog

## genometranslator 0.0.0.9000

- Added
  [`write_zarr()`](https://thierrygosselin.github.io/genometranslator/reference/write_zarr.md)
  and `write_genome(..., output = "zarr")` for exporting active SeqArray
  selections to standards-based VCF Zarr stores with the reference
  `vcf2zarr` converter.

- Added
  [`read_vcz()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcz.md)
  and its
  [`read_zarr()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcz.md)
  alias for importing standards-based VCF Zarr through `vcztools`.
  [`read_genome()`](https://thierrygosselin.github.io/genometranslator/reference/read_genome.md)
  now detects `.vcz` and `.zarr` stores automatically;
  [`read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.md)
  redirects those inputs to the new reader.

- [`genome_gds()`](https://thierrygosselin.github.io/genometranslator/reference/genome_gds.md)
  now removes obsolete chromosome run-length indexes from its empty
  template before adding markers. Stale indexes could abort R when
  SeqArray read chromosome information, even when genotype reads
  succeeded. Regenerate affected existing GDS outputs with the updated
  writer.

- Removed the obsolete `tidy_vcf()` wrapper. Use
  [`read_genome()`](https://thierrygosselin.github.io/genometranslator/reference/read_genome.md)
  for automatic format detection,
  [`read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.md)
  for VCF-specific import controls, and
  [`tidy_genome()`](https://thierrygosselin.github.io/genometranslator/reference/tidy_genome.md)
  only when an in-memory table is required. Genomic filtering remains
  the responsibility of `radr`; the historical wrapper remains in
  `radiator` for legacy workflows.

- First commit: initial version of genometranslator

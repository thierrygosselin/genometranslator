# genometranslator 0.0.0.9000

* `genome_gds()` now removes obsolete chromosome run-length indexes from its
  empty template before adding markers. Stale indexes could abort R when
  SeqArray read chromosome information, even when genotype reads succeeded.
  Regenerate affected existing GDS outputs with the updated writer.

* Removed the obsolete `tidy_vcf()` wrapper. Use `read_genome()` for automatic
  format detection, `read_vcf()` for VCF-specific import controls, and
  `tidy_genome()` only when an in-memory table is required. Genomic filtering
  remains the responsibility of `radr`; the historical wrapper remains in
  `radiator` for legacy workflows.

* First commit: initial version of genometranslator




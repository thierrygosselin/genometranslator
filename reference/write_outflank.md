# Write OutFLANK

Calculate population FST components from diploid biallelic GDS genotypes
and write the per-locus table consumed by OutFLANK. Genotypes are read
in locus blocks; no full sample-by-locus matrix is constructed.

## Usage

``` r
write_outflank(
  data,
  strata = NULL,
  pop.select = NULL,
  filename = NULL,
  path.folder = getwd(),
  chunk.size = 1000L,
  min.called = 2L,
  invalid.loci = c("error", "exclude"),
  verbose = TRUE
)
```

## Arguments

- data:

  Open SeqArray GDS or GDS path. Active whitelists are respected.

- strata:

  Metadata table or TSV containing INDIVIDUALS and STRATA. Defaults to
  the individual metadata stored in GDS.

- pop.select:

  Optional population names to retain.

- filename:

  Output basename, default "genometranslator". All files receive a
  shared YYYYMMDD@HHMM timestamp before the extension, for example
  genometranslator_OutFLANK_YYYYMMDD@HHMM.tsv.

- path.folder:

  Output directory.

- chunk.size:

  Maximum loci per genotype read block.

- min.called:

  Minimum fully called individuals per population and locus, at least
  two. This is an estimability safeguard, not a recommended study size.

- invalid.loci:

  Either "error" (default) or "exclude". Exclusion of unestimable or
  monomorphic loci must be requested explicitly and is audited.

- verbose:

  Display progress messages.

## Value

A list with files (named TSV paths), FstDataFrame (exported statistics),
samples, populations, loci (all selected loci with STATUS and REASON),
and population.audit (called and missing counts per locus and
population).

## Details

- Requires at least two populations, matched by sample ID rather than
  metadata row order. GDS filters are restored on success and error.

- Existing files are never replaced. A same-minute filename collision
  stops the export; choose another basename or rerun in a later minute.

- Requires diploid biallelic hard calls. Presence/absence, multiallelic
  and symbolic alleles, and partial diploid calls are rejected. GL/PL
  and read depth are not used; no genotype imputation is performed.

- Computes the diploid biallelic Weir–Cockerham (1984) estimator theta
  and the corresponding no-sampling-correction statistic required by
  OutFLANK. This is a local implementation of the equations, not a call
  to MakeDiploidFSTMat.

- Equal population allele frequencies retain valid He and allele
  frequency. Negative corrected FST and zero uncorrected FST are not
  clipped. meanAlleleFreq refers to REF, the first allele in the GDS
  dictionary, matching OutFLANK's first-homozygote convention; REF is
  not necessarily ancestral. Allele-label reversal leaves FST and He
  unchanged.

- Each locus must meet min.called in every selected population and be
  polymorphic across those populations. Requested exclusions are
  recorded in the locus audit. Unsupported genotype encodings always
  stop the export.

- LocusName preserves MARKERS; missing or duplicate marker identifiers
  are rejected. Dictionaries retain GDS variant IDs and original locus
  order. Genotype memory scales with samples times chunk.size; output
  tables remain in memory. The population audit contains per-population
  call counts.

**Which FST is exported?**

- `FST` is the per-locus Weir–Cockerham (1984) theta estimate:
  \\a/(a+b+c)\\, where a, b and c are the among-population,
  among-individual-within-population and within-individual components.
  `T1` is a and `T2` is a+b+c. The calculation accounts for finite and
  unequal population sample sizes using fully called individuals at each
  locus. Negative estimates are possible and are retained.

- `FSTNoCorr` is OutFLANK's corresponding statistic without the
  finite-sample correction, with numerator `T1NoCorr` and denominator
  `T2NoCorr`. It is not interchangeable with corrected WC84 theta.
  OutFLANK fits its trimmed null distribution to this uncorrected
  statistic; both sets of components are supplied in its expected input
  schema.

- These estimators are chosen for compatibility with the OutFLANK
  method, not because WC84 is universally preferable to Hudson's, Nei's
  or other estimators. Substituting another estimator changes the
  statistic and requires reconsidering the null-model calibration. WC84
  is appropriate here for individual diploid genotype data; this
  implementation is not a pooled-read or genotype-likelihood estimator.

- A multilocus summary, if needed, is the ratio of summed numerators to
  summed denominators over the intended locus set, not the arithmetic
  mean of per-locus FST values. The writer itself exports per-locus
  values.

This function prepares statistics only: it does not fit the null model,
calculate p-values, prune LD or establish selection. Assess population
structure, admixture, batch effects, missingness and linkage before
fitting. Sample selection and complete-case requirements can change
ascertainment. OutFLANK's downstream handling of zero FST, missing flags
and numerical fitting must be checked for the installed version; this
writer does not repair those routines or depend on proposed upstream
patches. In particular, do not silently delete zero-FST loci merely to
make a scan run.

**Important for users of dartR's gl.outflank():** The reviewed
dartR.popgen 1.2.2 source (dated 23 March 2026) has the following
limitations; these should not be attributed to every release.

- dartR uses embedded OutFLANK routines. Updating the separate OutFLANK
  package does not automatically update those calculations.

- Reproduced problems include incorrect equal-frequency statistics,
  failure when calls remain in only one population, and likelihood
  overflow.

- This writer safeguards input preparation, but cannot repair downstream
  fitting or establish that the scan is appropriate for the data.

See
[`vignette("converter_comparison", package = "genometranslator")`](https://thierrygosselin.github.io/genometranslator/articles/converter_comparison.md),
section *dartR.popgen: OutFLANK wrapper*, for evidence, reproducible
examples, identifier and indexing cautions, and the limits of this
review.

## References

Weir BS, Cockerham CC (1984). Estimating F-statistics for the analysis
of population structure. Evolution 38:1358-1370.
[doi:10.1111/j.1558-5646.1984.tb05657.x](https://doi.org/10.1111/j.1558-5646.1984.tb05657.x)

Whitlock MC, Lotterhos KE (2015). Reliable detection of loci responsible
for local adaptation: inference of a null model through trimming the
distribution of FST. The American Naturalist 186(S1):S24-S36.
[doi:10.1086/682949](https://doi.org/10.1086/682949)

## See also

[OutFLANK documentation](https://github.com/whitlock/OutFLANK),
[`write_pcadapt`](https://thierrygosselin.github.io/genometranslator/reference/write_pcadapt.md),
[`write_bayescan`](https://thierrygosselin.github.io/genometranslator/reference/write_bayescan.md)

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
exported <- genometranslator::write_outflank("study.gds",
  strata = "samples.tsv", filename = "study")
# Review exported$loci and exported$population.audit before analysis.
# OutFLANK is optional and is not required by the writer.
fit <- OutFLANK::OutFLANK(exported$FstDataFrame,
  NumberOfSamples = nrow(exported$populations))
# Equivalently, reload the statistics TSV without changing its row order:
fst <- read.delim(exported$files[["statistics"]], check.names = FALSE,
  colClasses = c(LocusName = "character"))
} # }
```

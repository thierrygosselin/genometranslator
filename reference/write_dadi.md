# Write a dadi spectrum

Build a joint site-frequency spectrum from active diploid GDS calls and
write a native dadi `.fs` file.

## Usage

``` r
write_dadi(
  data,
  strata = NULL,
  group.column = "STRATA",
  pop.levels = NULL,
  folded = TRUE,
  ancestral.alleles = NULL,
  invariant.sites = 0,
  filename = NULL,
  path.folder = getwd(),
  chunk.size = 1000L,
  max.cells = 1e+07,
  overwrite = FALSE,
  verbose = TRUE,
  mask.corners = TRUE
)
```

## Arguments

- data:

  A GDS filepath or open `SeqVarGDSClass` connection.

- strata:

  Sample metadata data frame or TSV; NULL uses GDS metadata.

- group.column:

  Population column in sample metadata.

- pop.levels:

  Complete population order, matching the fastsimcoal model. Default is
  first appearance among active GDS samples.

- folded:

  Write a minor-allele spectrum (`_MSFS.obs`). FALSE writes a
  derived-allele spectrum (`_DSFS.obs`) and requires ancestral alleles.

- ancestral.alleles:

  Data frame with unique `VARIANT_ID` and `ANCESTRAL` columns. Ancestral
  bases must match REF or ALT; unknown/mismatched states are excluded
  and audited. REF is never assumed ancestral automatically.

- invariant.sites:

  Number of additional callable invariant sites absent from the input
  records, added to the all-zero bin. For unfolded spectra, these must
  be ancestral in all exported samples. Never include sites already
  represented in the GDS, filtered SNPs, or uncallable bases in this
  count.

- filename:

  Output basename without the `.fs` suffix.

- path.folder:

  Output directory.

- chunk.size:

  Number of variants read per genotype block.

- max.cells:

  Maximum number of joint-SFS cells, guarding memory use.

- overwrite:

  Replace existing output files.

- verbose:

  Display messages wrapped to 80 columns.

- mask.corners:

  Mask the all-ancestral and all-derived cells (default TRUE), as
  normally required for dadi inference. Counts remain in the file and
  audit even when masked. Folded spectra additionally mask cells above
  half the pooled chromosome count. Set FALSE only for a model that
  explicitly handles the monomorphic cells.

## Value

Invisibly, output paths, population mapping, flattened spectrum,
dimensions, mask, per-record audit, and export parameters.

## Details

Uses the same site selection and global folding as
[`write_fastsimcoal()`](https://thierrygosselin.github.io/genometranslator/reference/write_fastsimcoal.md).
Complete calls are required in every selected sample; no imputation,
projection, or likelihood-based estimation is performed. Eligible
invariant records are counted automatically, including in an all-sites
GDS. Missing genotypes are never replaced with reference calls. For an
unfolded spectrum, supply ancestral alleles for invariant records as
well as SNPs. REF is not assumed ancestral.

Population IDs in the file are P1, P2, etc.; the population sidecar maps
these IDs to the original names in `pop.levels` order. Dimensions are
chromosome counts plus one; the last population varies fastest. Load in
Python with `dadi.Spectrum.from_file("study.fs")`.

Counts of reported calls are not independent evidence of callability.
Review missingness, caller thresholds, ascertainment and upstream
filtering before inference. MAC/MAF filtering changes the SFS. Invariant
sites alone do not establish an unbiased callable-site denominator.
Input data and selections are preserved; existing files require
overwrite.

## Future work

Blocked gVCF support, population-specific projection, and
genotype-likelihood SFS estimation are not implemented. Block-aware
import must preserve boundaries and quality summaries without inventing
per-base information.

## References

dadi frequency-spectrum file specification:
<https://dadi.readthedocs.io/en/latest/user-guide/importing-data/>

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
result <- genometranslator::write_dadi(
  "study.gds", strata = "samples.tsv", pop.levels = c("North", "South"),
  filename = "study", path.folder = "exports"
)
result$parameters
} # }
```

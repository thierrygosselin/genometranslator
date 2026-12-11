# Write a fastsimcoal SFS

Build a joint site-frequency spectrum from active diploid GDS genotypes
and write the fastsimcoal multidimensional observed-SFS format.

## Usage

``` r
write_fastsimcoal(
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
  verbose = TRUE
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

  Output basename without the `_MSFS.obs`/`_DSFS.obs` suffix.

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

## Value

Invisibly, a list with output files, population mapping, a flattened
spectrum, dimensions, per-record audit, mask, and export parameters.

## Details

Exports one full joint spectrum, including for one or two groups, for
use with fastsimcoal's `--multiSFS` option and `-m` (folded) or `-d`
(unfolded). Population indices are zero-based; sample sizes are
chromosome counts, not individual counts. The last population varies
fastest in the flattened spectrum, as required by the format
specification.

Biallelic A/C/G/T SNPs and invariant A/C/G/T records with complete calls
in every selected sample contribute. No imputation, likelihood-based SFS
estimation, or projection is performed. Excluded sites and reasons are
written to an audit table. Complete-case exclusion can bias an SFS when
missingness is nonrandom; inspect the audit before demographic
inference. MAC/MAF filtering, discovery panels, and RAD locus
ascertainment also alter the SFS.

Folding uses the allele count pooled over all selected populations, not
independent per-population folding. A pooled frequency tie contributes
0.5 to each complementary configuration. Observed invariant records
remain in the spectrum. Invariant counts are never inferred from
chromosome lengths. Invariant records with ALT missing are counted
automatically; their calls must be reference homozygotes. Unfolded
spectra require an ancestral base for these records too. An ancestral
base different from REF places an invariant record in the fixed-derived
bin. Depth/quality thresholds are not applied here: a called genotype is
not independent proof of callability. Blocked gVCF is not supported
(future work). Duplicate mapped positions are excluded, not counted
repeatedly. The audit distinguishes input record type and whether
retained calls are invariant among the selected samples. A SNP-only
spectrum without a callable-site denominator requires an appropriate
polymorphic-site-conditioned inference strategy; it is not a complete
sequence SFS for absolute demographic scaling.

The active selection and metadata whitelists are respected. Selections
are restored even on failure; filepath-owned connections are closed. GDS
data and metadata are not changed. Diploid genotype calls are required,
not SilicoDArT presence/absence values.

## References

Official fastsimcoal manual, sections on minor-allele and
multidimensional site-frequency spectra:
<https://cmpg.unibe.ch/software/fastsimcoal2/man/fastsimcoal28.pdf>

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
sfs <- genometranslator::write_fastsimcoal(
  "study.gds", strata = "samples.tsv", pop.levels = c("North", "South"),
  filename = "study", path.folder = "exports", folded = TRUE
)
sfs$populations
# Supply a validated VARIANT_ID/ANCESTRAL table for an unfolded spectrum.
} # }
```

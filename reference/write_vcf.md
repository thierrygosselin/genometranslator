# Write VCF or BCF

Export selected GDS genotypes as VCF text, BGZF-compressed VCF, or
binary BCF. The filename extension selects the encoding. Legacy tidy
genotype tables remain supported through the existing GT-only
translator.

## Usage

``` r
write_vcf(
  data,
  strata = FALSE,
  filename = NULL,
  source = NULL,
  empty = FALSE,
  index = NULL,
  overwrite = FALSE,
  bcftools.path = "bcftools",
  verbose = TRUE
)
```

## Arguments

- data:

  An open SeqVarGDSClass, GDS filepath, or legacy tidy genotype table.

- strata:

  Legacy tidy-table option to include population information. Not
  supported for GDS input; population metadata are not VCF genotype
  fields.

- filename:

  Output path ending in `.vcf`, `.vcf.gz`, or `.bcf`. A basename without
  an extension receives `.vcf`. Default is timestamped.

- source:

  Legacy tidy-table source label. For GDS, existing annotations are
  used; leave NULL.

- empty:

  Write a legacy empty VCF template; default FALSE.

- index:

  NULL (default) creates a CSI index for compressed VCF and BCF. FALSE
  disables indexing. Plain VCF cannot be indexed.

- overwrite:

  Replace existing output; default FALSE. Existing sidecars must also be
  handled safely: export refuses to leave an obsolete index.

- bcftools.path:

  Path or command name of bcftools, required for compressed VCF and BCF.
  These outputs are coordinate-sorted before indexing.

- verbose:

  Print progress messages.

## Value

Invisibly, a named character vector with the output file and, when
requested, its CSI index.

## Details

GDS export uses SeqArray::seqGDS2VCF and preserves available VCF
INFO/FORMAT annotations, genotype allele indices and missing calls,
including invariant and multiallelic records. Active selections and
metadata whitelists are respected and restored. No genotype filtering or
imputation is performed. Annotations not retained on import cannot be
recovered. Original site-level INFO summaries (such as AF, AC, AN, NS or
DP) are not recalculated after sample selection; recalculate these with
downstream tools before interpreting them. Package-specific GDS metadata
are not automatically VCF header annotations.

BCF is a binary encoding, not a different genotype model or blocked
gVCF. Temporary output is created before publication; a failed
conversion does not replace the destination. Plain VCF preserves GDS
record order; compressed outputs are sorted with bcftools. The legacy
tidy path only exports fields constructed by the old translator, not GDS
depth or likelihood information.

## References

Danecek P, Auton A, Abecasis G et al. (2011). The variant call format
and VCFtools. Bioinformatics 27:2156-2158.
<https://samtools.github.io/hts-specs/VCFv4.3.pdf>
<https://samtools.github.io/bcftools/bcftools>

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
write_vcf(genome, filename = "study.vcf")
write_vcf(genome, filename = "study.vcf.gz")
write_vcf(genome, filename = "study.bcf")
} # }
```

# Write a Genepop file

Export diploid GDS calls in blocks, or validated long tidy genotype
data, with explicit population order and reversible ID mappings.

## Usage

``` r
write_genepop(
  data,
  pop.levels = NULL,
  genepop.header = NULL,
  markers.line = TRUE,
  filename = NULL,
  strata = NULL,
  group.column = "STRATA",
  path.folder = getwd(),
  chunk.size = 32L,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- data:

  Open GDS, GDS filepath, or long data frame containing STRATA,
  INDIVIDUALS, MARKERS and GT (four- or six-digit diploid codes).

- pop.levels:

  Complete population order, not a population filter.

- genepop.header:

  Optional single-line ASCII title.

- markers.line:

  TRUE writes comma-separated loci on one line; FALSE writes one locus
  per line.

- filename:

  Basename, optionally ending in .gen.

- strata:

  Optional sample metadata for GDS input; NULL uses GDS metadata.

- group.column:

  Population column for GDS metadata.

- path.folder:

  Output directory.

- chunk.size:

  Number of GDS individuals read per block.

- overwrite:

  Replace existing outputs.

- verbose:

  Display messages wrapped to 80 columns.

## Value

Invisibly, a list with files, sample/population/locus mappings.

## Details

GDS selections and metadata whitelists are respected and restored.
Missing alleles are 000, including partially missing genotypes. Each GDS
allele receives a locus-specific code: REF=001, first ALT=002, etc., up
to 999 alleles. These codes are labels, not nucleotide identities or
repeat lengths. An allele mapping table retains original strings. Phase,
coverage, likelihoods and coordinates are not carried by Genepop;
coordinate metadata are supplied separately in the locus map. Invariant
records are retained. Haploid/polyploid and SilicoDArT presence/absence
data are not supported.

Export identifiers are S1, S2, etc. for samples and L1, L2, etc. for
loci, avoiding delimiters and reserved words. Sidecars preserve original
names. Population blocks follow pop.levels or first appearance. Tidy
input must contain exactly one call per sample/locus and consistent
sample populations. No global R options are changed. Caller-owned GDS
connections remain open.

## References

Raymond M. and Rousset F. (1995). GENEPOP (version 1.2): population
genetics software for exact tests and ecumenicism. Journal of Heredity
86:248-249. Rousset F. (2008). genepop'007: a complete re-implementation
of the genepop software for Windows and Linux. Molecular Ecology
Resources 8:103-106.
[doi:10.1111/j.1471-8286.2007.01931.x](https://doi.org/10.1111/j.1471-8286.2007.01931.x)
<https://f-rousset.r-universe.dev/genepop/doc/the-input-file.html>

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
write_genepop("study.gds", strata = "samples.tsv", filename = "study",
  path.folder = "exports", pop.levels = c("North", "South"))
} # }
```

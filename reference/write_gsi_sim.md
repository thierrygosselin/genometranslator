# Write gsi_sim

Export active diploid GDS genotypes in the gsi_sim text format.
Genotypes are read in sample blocks; no full tidy genotype table is
created.

## Usage

``` r
write_gsi_sim(
  data,
  pop.levels = NULL,
  pop.labels = NULL,
  strata = NULL,
  filename = "gsi_sim",
  group.column = "STRATA",
  path.folder = getwd(),
  chunk.size = 32L,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- data:

  An open SeqArray GDS object or a GDS filename.

- pop.levels:

  Character vector listing every population once, in export order. NULL
  uses first appearance in the active sample order.

- pop.labels:

  Optional non-empty labels corresponding to pop.levels. Repeated labels
  explicitly merge populations.

- strata:

  Optional sample metadata table or TSV containing INDIVIDUALS and the
  grouping column. NULL uses the GDS metadata.

- filename:

  Output basename (optionally ending in .txt).

- group.column:

  Population column in metadata. Default: STRATA.

- path.folder:

  Output directory.

- chunk.size:

  Maximum individuals read per genotype block.

- overwrite:

  Allow replacement of existing output files.

- verbose:

  Display progress messages.

## Value

Invisibly, a list containing files and sample, population, locus and
allele mapping tables.

## Details

Only diploid GDS input is accepted. Active selections and metadata
whitelists are respected and restored, including after errors. No
additional biological filtering is performed. Multiallelic loci are
supported. Alleles are numbered from one within each GDS locus; zero
denotes missing. Partially missing calls are rejected, not silently
imputed. Safe S/P/L identifiers are used with companion mapping TSV
files. Export baseline and mixture samples separately, using the same
marker selection and allele dictionaries. The writer does not run
gsi_sim. Phase, coverage and genotype likelihoods are not represented by
this format.

## References

Anderson EC, Waples RS, Kalinowski ST (2008). An improved method for
predicting the accuracy of genetic stock identification. Canadian
Journal of Fisheries and Aquatic Sciences 65:1475-1486. Anderson EC
(2010). Assessing the power of informative subsets of loci for
population assignment: standard methods are upwardly biased. Molecular
Ecology Resources 10:701-710.

## See also

[Official gsi_sim documentation](https://github.com/eriqande/gsi_sim),
[`write_rubias()`](https://thierrygosselin.github.io/genometranslator/reference/write_rubias.md)

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
write_gsi_sim("study.gds", strata = "samples.tsv", filename = "baseline")
} # }
```

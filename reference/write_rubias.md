# Write rubias

Create the two-column-per-locus rubias tibble directly from active
diploid GDS genotypes, optionally writing it and mapping tables to disk.

## Usage

``` r
write_rubias(
  data,
  strata = NULL,
  filename = NULL,
  verbose = TRUE,
  path.folder = getwd(),
  chunk.size = 32L,
  overwrite = FALSE
)
```

## Arguments

- data:

  An open SeqArray GDS object or a GDS filename.

- strata:

  Metadata table or TSV. Use INDIVIDUALS and STRATA for an all-reference
  dataset, or INDIVIDUALS, SAMPLE_TYPE, REPUNIT and COLLECTION.
  Lowercase rubias names (indiv, sample_type, repunit, collection) also
  work. NULL uses GDS metadata. Extra metadata samples are ignored;
  every active sample must be covered exactly once.

- filename:

  Optional output basename; NULL returns the table without files.

- verbose:

  Display progress messages.

- path.folder:

  Output directory.

- chunk.size:

  Maximum individuals read per genotype block.

- overwrite:

  Allow replacement of existing output files.

## Value

A rubias tibble. Attributes loci, alleles and files contain the mapping
tables and any output paths. Genetic columns start at column 5.

## Details

The first columns are sample_type, repunit, collection and indiv.
Reference collections must belong to exactly one reporting unit. Mixture
repunit values must be NA, and collection identifies the mixture group.
Incomplete explicit rubias metadata is rejected rather than replaced by
all-reference defaults. GDS selections and whitelists are respected and
selections restored after success or failure.

Adjacent allele columns use safe L1/L1.2 names with an original-marker
map. Allele labels start at one within each locus, including
multiallelic loci. Missing diploid calls have two NA values. Partial
calls are rejected. This exporter supports diploids only, not rubias's
special haploid convention. Block reads reduce temporary memory, but the
returned wide tibble must fit in memory. Export reference and mixture
together before separating their rows to ensure identical locus columns
and allele coding. The export does not perform stock identification,
marker selection or quality filtering, and does not preserve phase,
depth or genotype likelihoods. The legacy unused parallel.core argument
has been removed.

## References

Moran BM, Anderson EC (2019). Bayesian inference from the conditional
genetic stock identification model. Canadian Journal of Fisheries and
Aquatic Sciences 76:551-560.
[doi:10.1139/cjfas-2018-0016](https://doi.org/10.1139/cjfas-2018-0016) .

## See also

[Official rubias input
documentation](https://eriqande.github.io/rubias/articles/rubias-overview.html),
[`write_gsi_sim()`](https://thierrygosselin.github.io/genometranslator/reference/write_gsi_sim.md)

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
x <- write_rubias("study.gds", strata = "samples.tsv", filename = "study")
# rubias functions use gen_start_col = 5.
} # }
```

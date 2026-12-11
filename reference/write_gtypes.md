# Write gtypes

Create the target diploid object directly from GDS allele indices.
Multiallelic loci are supported except by genlight, which requires
biallelic loci.

## Usage

``` r
write_gtypes(
  data,
  write = FALSE,
  filename = NULL,
  strata = NULL,
  path.folder = getwd(),
  chunk.size = 32L,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- data:

  Open SeqArray GDS or GDS filename.

- write:

  Write the returned object as RDS.

- filename:

  Output basename.

- strata:

  Optional metadata table or TSV with INDIVIDUALS and STRATA.

- path.folder:

  Output directory.

- chunk.size:

  Number of samples per GDS read block.

- overwrite:

  Replace existing output files.

- verbose:

  Display progress messages.

## Value

The target object with export.files and locus mapping attributes.

## Details

Uses active GDS whitelists and restores selections on exit. No implicit
filtering or imputation. Partial missing calls are rejected. In-memory
objects must fit in RAM. Numeric alleles are labels, not repeat sizes.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
write_gtypes("study.gds", strata = "samples.tsv")
} # }
```

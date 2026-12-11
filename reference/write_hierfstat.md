# Write FSTAT

Write an FSTAT text file and return a hierfstat-style data frame. Allele
width follows the dictionary (one to three digits), rather than assuming
single-digit alleles.

## Usage

``` r
write_hierfstat(
  data,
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
write_hierfstat("study.gds", strata = "samples.tsv")
} # }
```

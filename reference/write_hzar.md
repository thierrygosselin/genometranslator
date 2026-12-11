# Write HZAR

Export ALT allele frequencies and called diploid sample sizes.

## Usage

``` r
write_hzar(
  data,
  distances,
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

  Open SeqArray GDS or GDS path.

- distances:

  Table or TSV containing STRATA and Distance (finite numeric).

- filename:

  Output basename.

- strata:

  Sample metadata with INDIVIDUALS and STRATA.

- path.folder:

  Output directory.

- chunk.size:

  Samples per read block.

- overwrite:

  Replace existing files.

- verbose:

  Display progress messages.

## Value

A table with Population, Distance, and paired L\*.freq/L\*.n columns.
Export paths are in the export.files attribute.

## Details

Biallelic diploid data only. Frequencies are calculated from current
called genotypes, not historical metrics. Entirely missing
population/locus cells have NA frequency and sample size zero. Distances
are matched by label, not row order. No missing distances are invented.
GDS filters are restored.

## See also

[HZAR](https://cran.r-project.org/package=hzar)

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
write_hzar("study.gds", distances = "distances.tsv", strata = "samples.tsv")
} # }
```

# Write STRUCTURE

Two rows per diploid sample, a locus header, sample label and numeric
population. Set ONEROWPERIND=0, LABEL=1, POPDATA=1, MARKERNAMES=1 and
MISSING=-9 in STRUCTURE. Allele codes are positive locus-specific
labels.

## Usage

``` r
write_structure(
  data,
  pop.levels = NULL,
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

  Open SeqArray GDS or GDS path. Active whitelists are respected.

- pop.levels:

  Population labels in the desired order.

- filename:

  Optional output basename; use path.folder for the directory.

- strata:

  Metadata table or TSV with INDIVIDUALS and STRATA.

- path.folder:

  Output directory.

- chunk.size:

  Number of samples per GDS read block.

- overwrite:

  Allow replacement of existing output files.

- verbose:

  Display progress messages.

## Value

Export paths and mappings, or the target object as described above.

## Details

GDS selections are restored, including on errors. Partial diploid calls
are rejected by allele-based conversions. No implicit biological
filtering or imputation is performed. Safe locus/sample IDs have mapping
tables. In-memory matrices must fit in RAM; block reads limit temporary
memory.

## References

Pritchard JK, Stephens M, Donnelly P. (2000) Inference of population
structure using multilocus genotype data. Genetics. Genetics Society of
America. 155: 945–959.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
write_structure("study.gds", filename = "study")
} # }
```

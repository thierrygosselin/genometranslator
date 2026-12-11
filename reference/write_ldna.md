# Write LDna

Computes SNPRelate gametic r-squared and returns the lower triangle (NA
diagonal and upper triangle). Memory is quadratic in marker count.
max.markers prevents unexpectedly large allocation. Requires SNPRelate.

## Usage

``` r
write_ldna(
  data,
  filename = NULL,
  parallel.core = 1L,
  path.folder = getwd(),
  overwrite = FALSE,
  verbose = TRUE,
  max.markers = 10000L
)
```

## Arguments

- data:

  Open SeqArray GDS or GDS path. Active whitelists are respected.

- filename:

  Optional output basename; use path.folder for the directory.

- parallel.core:

  Number of LD calculation threads.

- path.folder:

  Output directory.

- overwrite:

  Allow replacement of existing output files.

- verbose:

  Display progress messages.

- max.markers:

  Maximum number of loci allowed in the dense LD matrix.

## Value

Export paths and mappings, or the target object as described above.

## Details

GDS selections are restored, including on errors. Partial diploid calls
are rejected by allele-based conversions. No implicit biological
filtering or imputation is performed. Safe locus/sample IDs have mapping
tables. In-memory matrices must fit in RAM; block reads limit temporary
memory.

## References

Kemppainen P, Knight CG, Sarma DK et al. (2015) Linkage disequilibrium
network analysis (LDna) gives a global view of chromosomal inversions,
local adaptation and geographic structure. Molecular Ecology Resources,
15, 1031-1045.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
write_ldna("study.gds", filename = "study")
} # }
```

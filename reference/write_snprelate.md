# Write SNPRelate

Converts the active SeqArray selection directly using
SeqArray::seqGDS2SNP. Requires SNPRelate and biallelic loci. Returns an
open read-only SNPRelate GDS; close it with SNPRelate::snpgdsClose.

## Usage

``` r
write_snprelate(
  data,
  filename = NULL,
  verbose = TRUE,
  path.folder = getwd(),
  overwrite = FALSE
)
```

## Arguments

- data:

  Open SeqArray GDS or GDS path. Active whitelists are respected.

- filename:

  Optional output basename; use path.folder for the directory.

- verbose:

  Display progress messages.

- path.folder:

  Output directory.

- overwrite:

  Allow replacement of existing output files.

## Value

Export paths and mappings, or the target object as described above.

## Details

GDS selections are restored, including on errors. Partial diploid calls
are rejected by allele-based conversions. No implicit biological
filtering or imputation is performed. Safe locus/sample IDs have mapping
tables. In-memory matrices must fit in RAM; block reads limit temporary
memory.

## References

Zheng X, Levine D, Shen J, Gogarten SM, Laurie C, Weir BS. A
high-performance computing toolset for relatedness and principal
component analysis of SNP data. Bioinformatics. 2012;28: 3326-3328.
doi:10.1093/bioinformatics/bts606

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
write_snprelate("study.gds", filename = "study")
} # }
```

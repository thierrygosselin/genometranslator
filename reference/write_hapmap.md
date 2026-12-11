# Write HapMap

Writes the eleven HapMap metadata columns followed by diploid nucleotide
calls (NN missing). Biallelic A/C/G/T SNPs with mapped coordinates are
required; no coordinates are invented.

## Usage

``` r
write_hapmap(
  data,
  filename = NULL,
  path.folder = getwd(),
  chunk.size = 32L,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- data:

  Open SeqArray GDS or GDS path. Active whitelists are respected.

- filename:

  Optional output basename; use path.folder for the directory.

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

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
write_hapmap("study.gds", filename = "study")
} # }
```

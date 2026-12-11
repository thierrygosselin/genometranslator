# Write stockR

Returns a loci-by-individuals ALT dosage matrix (0/1/2, NA missing),
with grps and sample.grps attributes. Optional file output uses RDS.

## Usage

``` r
write_stockr(
  data,
  filename = NULL,
  verbose = TRUE,
  strata = NULL,
  path.folder = getwd(),
  chunk.size = 32L,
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

- strata:

  Metadata table or TSV with INDIVIDUALS and STRATA.

- path.folder:

  Output directory.

- chunk.size:

  Number of samples per GDS read block.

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

Foster SD, Feutry P, Grewe PM, Berry O, Hui FKC, Davies CR. Reliably
discriminating stock structure with genetic markers: Mixture models with
robust and fast computation.
[doi:10.1111/1755-0998.12920](https://doi.org/10.1111/1755-0998.12920) .

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
write_stockr("study.gds", filename = "study")
} # }
```

# List current active filters in a genometranslator GDS object

List current active filters for individuals and markers in a
genometranslator GDS object. Optionally include the persistent filtering
history and write that history to a TSV file.

## Usage

``` r
list_filters(gds, history = FALSE, filename = NULL, verbose = TRUE)
```

## Arguments

- gds:

  A genome GDS file path or object. Default: `gds = NULL`.

- history:

  Include the complete filtering history stored in the GDS.

- filename:

  Optional TSV filepath used to export the filtering history. Supplying
  a filename automatically retrieves the history.

- verbose:

  Display the active-filter summary and history messages.

## See also

[`sync_gds`](https://thierrygosselin.github.io/genometranslator/reference/sync_gds.md),
[`reset_filters`](https://thierrygosselin.github.io/genometranslator/reference/reset_filters.md),
[`import_filter_history`](https://thierrygosselin.github.io/genometranslator/reference/import_filter_history.md).

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
# List active filters for individuals and markers
list_filters(gds)

# Include thresholds and before/after dimensions, then save them
list_filters(
  gds,
  history = TRUE,
  filename = "filters_parameters_complete.tsv"
)
} # }
```

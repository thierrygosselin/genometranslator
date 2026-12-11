# Join sample metadata with genomic data

Join a prepared metadata table to a tidy data frame or to a
genometranslator GDS object. Matching is always performed by
`INDIVIDUALS`, never by row order. For a GDS object, the joined metadata
is written to its `individuals.meta` node and the active sample filter
is synchronized to samples represented in the metadata.

## Usage

``` r
update_gds_strata(data, strata = NULL, pop.id = FALSE, verbose = TRUE)
```

## Arguments

- data:

  A tidy data frame, or an open genometranslator GDS object.

- strata:

  (path or object) The strata file or object. Additional documentation
  is available in
  [`read_strata`](https://thierrygosselin.github.io/genometranslator/reference/read_strata.md).
  Use that function to whitelist/blacklist populations/individuals.
  Option to set `pop.levels/pop.labels` is also available. Default:
  `strata = NULL`.

- pop.id:

  (logical) When `pop.id = TRUE`, the strata returns the stratification
  colname `POP_ID`. With the default, Returns `STRATA`. Default:
  `pop.id = FALSE`.

- verbose:

  Logical indicating whether progress messages are emitted. Default:
  `verbose = TRUE`.

## Value

A data frame for tabular input, or the updated GDS object for GDS input.

## See also

[`read_strata`](https://thierrygosselin.github.io/genometranslator/reference/read_strata.md),
[`summary_strata`](https://thierrygosselin.github.io/genometranslator/reference/summary_strata.md),
[`change_pop_names`](https://thierrygosselin.github.io/genometranslator/reference/change_pop_names.md)

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
data <- genometranslator::update_gds_strata(
    data = my_tidy_dataset_object,
    strata = my_strata_object)
} # }
```

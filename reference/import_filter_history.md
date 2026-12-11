# Import legacy filter-parameter files into a GDS

Imports one or more historical `filters_parameters_*.tsv` files into the
persistent filtering history stored in a genometranslator GDS. Each
element of `paths` may be a parameter file or a filter-results directory
containing one or more parameter files. Files are imported in the order
supplied.

## Usage

``` r
import_filter_history(
  gds,
  paths,
  replace = FALSE,
  filename = NULL,
  verbose = TRUE
)
```

## Arguments

- gds:

  A writable genome GDS filepath or open `SeqVarGDSClass` object.

- paths:

  Character vector of parameter files or filter-results folders.

- replace:

  Replace the existing GDS history instead of appending to it.

- filename:

  Optional TSV filepath for a snapshot of the resulting cumulative
  history.

- verbose:

  Display progress messages.

## Value

Invisibly returns the cumulative filter-history tibble.

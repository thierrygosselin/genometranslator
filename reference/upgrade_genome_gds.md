# Upgrade a legacy GDS file

Creates a modern `.gds` copy, migrates the package metadata namespace
from `/radiator` to `/genometranslator`, repairs metadata that can be
reconstructed from SeqArray nodes, modernizes marker identifiers, and
validates marker and sample correspondence. The source file is never
modified and information that was not stored cannot be reconstructed.

## Usage

``` r
upgrade_genome_gds(
  gds,
  filename = NULL,
  repair = TRUE,
  modernize.markers = TRUE,
  validate = TRUE,
  report = TRUE,
  report.filename = NULL,
  overwrite = FALSE,
  open = FALSE,
  verbose = TRUE
)
```

## Arguments

- gds:

  Path to a GDS file or an open GDS connection.

- filename:

  Output filename. A missing `.gds` extension is added. When `NULL`,
  `x.gds.rad` becomes `x.gds`; an existing `x.gds` becomes
  `x_upgraded.gds`. Default: `filename = NULL`.

- repair:

  Reconstruct missing marker and individual metadata and create missing
  current-schema nodes when possible. Default: `repair = TRUE`.

- modernize.markers:

  Rebuild stable marker identifiers using the current
  `CHROM__LOCUS__POS` convention. Previous identifiers and changed
  coordinates are retained in `ORIGINAL_*` columns. Default:
  `modernize.markers = TRUE`.

- validate:

  Compare metadata identifiers and dimensions with the core SeqArray
  nodes. Default: `validate = TRUE`.

- report:

  Write a TSV migration report beside the output GDS. Default:
  `report = TRUE`.

- report.filename:

  Optional report filepath. The default is based on the output filename.

- overwrite:

  Whether an existing output file may be replaced. Default:
  `overwrite = FALSE`.

- open:

  Whether to return an open, writable SeqArray connection instead of the
  output path. Default: `open = FALSE`.

- verbose:

  Whether to report migration progress.

  Default: `verbose = TRUE`.

## Value

Invisibly returns the output path, or an open SeqArray connection when
`open = TRUE`. The returned object carries the migration table in an
`upgrade_report` attribute; a returned path also carries the report
filepath in `report_filename` when a report was written.

## Examples

``` r
if (FALSE) { # \dontrun{
upgraded <- upgrade_genome_gds("shark.gds.rad")
attr(upgraded, "upgrade_report")
} # }
```

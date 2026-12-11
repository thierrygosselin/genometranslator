# Read a genlight object

Import an adegenet `genlight` object, standardize its sample and marker
metadata, and optionally produce tidy genomic data or a GDS
representation.

## Usage

``` r
read_genlight(
  data,
  tidy = TRUE,
  gds = TRUE,
  write = FALSE,
  verbose = FALSE,
  parallel.core = 1L
)
```

## Arguments

- data:

  (path or object) A genlight object in the global environment or path
  to a genlight file that will be open with `readRDS`.

- tidy:

  (logical) Generate a tidy dataset. Default: `tidy = TRUE`.

- gds:

  Logical. Generate a genometranslator GDS representation. Default:
  `gds = TRUE`.

- write:

  Logical. Save the tidy table as a uniquely named RDS file. Default:
  `write = FALSE`.

- verbose:

  Logical indicating whether progress messages are emitted. Default:
  `verbose = FALSE`.

- parallel.core:

  Positive integer retained for reader-call compatibility; this
  conversion is serial.

## Value

With `tidy = TRUE`, a tidy tibble. With `tidy = FALSE, gds = TRUE`, the
generated GDS result. With both options false, the original `genlight`
object. tidy=TRUE takes precedence without creating a GDS as a side
effect.

## Details

Missing marker fields are generated when necessary:

1.  `is.null(genlight@pop)`: pop will be integrated in the tidy dataset.

2.  `is.null(data@chromosome)`: `DENOVO` is used in the tidy dataset.

3.  `is.null(data@loc.names)`: L1 to `ncol(genlight)` will be integrated
    in the tidy dataset.

4.  `is.null(data@position)`: an integer string of length =
    `ncol(genlight)` will be integrated in the tidy dataset.

Generated fields preserve a unique marker identifier but do not create
reference-genome coordinates. When `loc.all` is unavailable, symbolic
`REF = "0"` and `ALT = "1"` labels preserve the dosage orientation.

## Dependencies

Required package dependencies are declared in DESCRIPTION and installed
with genometranslator. Run
[`genometranslator_dependencies()`](https://thierrygosselin.github.io/genometranslator/reference/genometranslator_dependencies.md)
to inspect core packages, optional packages, and external executables.

Reading and writing `genlight` objects requires the optional CRAN
package [adegenet](https://cran.r-project.org/package=adegenet).

Required package dependencies are declared in `DESCRIPTION` and are
installed with genometranslator. Any additional dependency needed only
for this format or option is identified in this help page. Use
[`genometranslator_dependencies()`](https://thierrygosselin.github.io/genometranslator/reference/genometranslator_dependencies.md)
to inspect the availability of core packages, optional packages, and
external executables.

## References

Jombart T (2008) adegenet: a R package for the multivariate analysis of
genetic markers. Bioinformatics, 24, 1403-1405.

Jombart T, Ahmed I (2011) adegenet 1.3-1: new tools for the analysis of
genome-wide SNP data. Bioinformatics, 27, 3070-3071.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
if (requireNamespace("adegenet", quietly = TRUE)) {
  x <- readRDS("genotypes.genlight.rds")
  genotypes <- genometranslator::read_genlight(x, gds = FALSE)
}
} # }
```

# Read an FSTAT file

Import and validate diploid data in the FSTAT text format (Goudet,
1995). The header, locus count, unique locus names, and genotype-row
widths are checked before genotypes are standardized and returned in
long or wide form.

## Usage

``` r
read_fstat(data, strata = NULL, tidy = TRUE, filename = NULL, verbose = FALSE)
```

## Arguments

- data:

  Path to an FSTAT file, commonly with extension `.dat`, or a one-column
  data frame containing its lines.

- strata:

  (optional) A tab delimited file with 2 columns. Header: `INDIVIDUALS`
  and `STRATA`. The `STRATA` column can be any hierarchical grouping.
  Supply a sample metadata table as described in
  [`read_strata()`](https://thierrygosselin.github.io/genometranslator/reference/read_strata.md).
  Default: `strata = NULL`.

- tidy:

  (optional, logical) With `tidy = FALSE`, the markers are the variables
  and the genotypes the observations (wide format). With the default:
  `tidy = TRUE`, markers and genotypes are variables with their own
  columns (long format). Default: `tidy = TRUE`.

- filename:

  (optional) The file name for the tidy data frame written to the
  working directory. With the default, The tidy data is in the global
  environment only (i.e. not written in the working directory). Default:
  `filename = NULL`.

- verbose:

  Logical indicating whether progress messages are emitted. Default:
  `verbose = FALSE`.

## Value

A tibble in long form with `STRATA`, `INDIVIDUALS`, `MARKERS`, and
six-digit `GENOTYPE`, or wide form when `tidy = FALSE`. If `filename` is
supplied, the same table is also written as a tab-separated file.

## Field handling

Population codes become `STRATA`; deterministic identifiers of the form
`IND-1`, `IND-2`, ... become `INDIVIDUALS`; locus names become
`MARKERS`; and each allele is padded to three digits. Supplied strata
metadata replaces the embedded population code and must contain every
generated individual identifier.

## Dependencies

Required package dependencies are declared in `DESCRIPTION` and are
installed with genometranslator. Any additional dependency needed only
for this format or option is identified in this help page. Use
[`genometranslator_dependencies()`](https://thierrygosselin.github.io/genometranslator/reference/genometranslator_dependencies.md)
to inspect the availability of core packages, optional packages, and
external executables.

## References

Goudet J. (1995). FSTAT (Version 1.2): A computer program to calculate
F-statistics. Journal of Heredity, 86, 485-486.

## See also

[hierfstat](https://github.com/jgx65/hierfstat)

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
# We will use the fstat dataset provided with adegenet package
if (requireNamespace("hierfstat", quietly = TRUE)) {

# The simplest form of the function:
fstat.file <- genometranslator::read_fstat(
    data = system.file(
    "extdata/diploid.dat",
    package = "hierfstat"
    )
 )

# To output a data frame in wide format, with markers in separate columns:
nancycats.wide <- genometranslator::read_fstat(
    data = system.file(
        "extdata/diploid.dat",
        package = "hierfstat"
    ),
tidy = FALSE
)
}
} # }
```

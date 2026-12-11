# Read a gtypes object

Import a diploid strataG `gtypes` object and standardize its sample,
stratum, locus, and allele fields as a tidy genotype table. Required
data-slot columns and diploid allele counts are validated.

## Usage

``` r
read_gtypes(
  data,
  path.folder = getwd(),
  write.dictionary = TRUE,
  verbose = FALSE
)
```

## Arguments

- data:

  A gtypes object (\>= v.2.0.2), or its saved RDS file.

- path.folder:

  Directory for the identifier-synonym dictionary.

- write.dictionary:

  Write the dictionary when sample or population identifiers change
  during import. Default: `TRUE`.

- verbose:

  Logical indicating whether progress messages are emitted. Default:
  `verbose = FALSE`.

## Value

A tibble with `STRATA`, `INDIVIDUALS`, `MARKERS`, and six-digit `GT`.
Nucleotide alleles use a stable A/C/G/T mapping, numeric alleles retain
their values, and other labels are encoded within each locus. The
identifier_dictionary and identifier_dictionary_file attributes record
every changed sample or population identifier.

## Dependencies

Required package dependencies are declared in DESCRIPTION and installed
with genometranslator. Run
[`genometranslator_dependencies()`](https://thierrygosselin.github.io/genometranslator/reference/genometranslator_dependencies.md)
to inspect core packages, optional packages, and external executables.

`gtypes` support requires the optional GitHub package
[strataG](https://github.com/EricArcher/strataG). Consult its repository
for current installation and troubleshooting information.

Required package dependencies are declared in `DESCRIPTION` and are
installed with genometranslator. Any additional dependency needed only
for this format or option is identified in this help page. Use
[`genometranslator_dependencies()`](https://thierrygosselin.github.io/genometranslator/reference/genometranslator_dependencies.md)
to inspect the availability of core packages, optional packages, and
external executables.

## References

Archer FI, Adams PE, Schneiders BB. strataG: An r package for
manipulating, summarizing and analysing population genetic data.
Molecular Ecology Resources. 2017; 17: 5-11. doi:10.1111/1755-0998.12559

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
if (requireNamespace("strataG", quietly = TRUE)) {
  x <- readRDS("genotypes.gtypes.rds")
  genotypes <- genometranslator::read_gtypes(x)
}
} # }
```

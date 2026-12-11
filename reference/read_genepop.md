# Read a Genepop file

Validate and read diploid Genepop text into a long or wide tibble. Two-
and three-digit allele codes may differ between loci, but must be
consistent within each locus. Continued individual records are
supported.

## Usage

``` r
read_genepop(
  data,
  strata = NULL,
  tidy = TRUE,
  filename = NULL,
  verbose = FALSE
)
```

## Arguments

- data:

  Filepath or one-column data frame containing all lines, including the
  title.

- strata:

  Optional sample metadata accepted by
  [`read_strata()`](https://thierrygosselin.github.io/genometranslator/reference/read_strata.md).
  Must cover every individual; its STRATA column replaces numbered
  population blocks.

- tidy:

  TRUE returns long STRATA/INDIVIDUALS/MARKERS/GT data; FALSE returns
  one genotype column per locus.

- filename:

  Optional TSV output path.

- verbose:

  Display progress messages.

## Value

A long or wide tibble, optionally also saved as TSV. The
identifier_dictionary and identifier_dictionary_file attributes provide
a reversible audit of changed sample and marker identifiers.

## Details

Zero denotes a missing allele. Partial missing calls are retained; each
allele is padded to three digits in the returned GT string. Numeric
allele labels are not nucleotide identities or inferred repeat lengths.
Blank/duplicate cleaned individual names receive generated identifiers
and an id_conversion attribute. Every changed sample or locus identifier
is also recorded in a common identifier_dictionary attribute and in
`genometranslator_dictionary_synonyms_YYYYMMDD@HHMM.tsv`. The original
title is retained as genepop_title. Population blocks are numbered in
file order unless strata is supplied. Locus names are trimmed; embedded
spaces are removed, and collisions rejected.

Genepop itself also supports haploid loci, but this reader deliberately
rejects two- or three-character haploid genotypes rather than inventing
diploid calls. Genotypes must have four or six numeric characters. Empty
populations, internal blank lines, malformed rows, duplicate loci and
inconsistent coding are errors. Continuations cannot cross a Pop
separator. Genepop does not retain read depth, likelihoods, phase or
genomic coordinates; prefer GDS or VCF when these are needed.

## References

Raymond M. and Rousset F. (1995). GENEPOP (version 1.2): population
genetics software for exact tests and ecumenicism. Journal of Heredity
86:248-249. Rousset F. (2008). genepop'007: a complete re-implementation
of the genepop software for Windows and Linux. Molecular Ecology
Resources 8:103-106.
[doi:10.1111/j.1471-8286.2007.01931.x](https://doi.org/10.1111/j.1471-8286.2007.01931.x)
Official input specification:
<https://f-rousset.r-universe.dev/genepop/doc/the-input-file.html>

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
x <- read_genepop("study.gen")
wide <- read_genepop("study.gen", tidy = FALSE)
} # }
```

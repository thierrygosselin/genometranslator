# Import and tidy [DArT](http://www.diversityarrays.com) metadata.

Used internally in [radr](https://github.com/thierrygosselin/radr) and
might be of interest for users. The function generate a tidy dataset of
[DArT](http://www.diversityarrays.com) markers and associated metadata.
Usefull to filter before importing the actual dataset.

## Usage

``` r
tidy_dart_metadata(
  data,
  filename = NULL,
  verbose = FALSE,
  parallel.core = parallel::detectCores() - 1
)
```

## Arguments

- data:

  DArT output file. Note that most popular formats used by DArT are
  recognised (1- and 2- row format, also called binary, and count
  data.). If you encounter a problem, sent me your data so that I can
  update the function. The function can import `.csv` or `.tsv` files.

- filename:

  (optional) The function uses
  [`read_parquet`](https://arrow.apache.org/docs/r/reference/read_parquet.html),
  to write the tidy data frame in the working directory. The file
  extension appended to the `filename` provided is `.arrow.parquet`.
  With default: `filename = NULL`, the tidy data frame is in the global
  environment only (i.e. not written in the working directory...).
  Default: `filename = NULL`.

- verbose:

  Logical indicating whether progress messages are emitted. Default:
  `verbose = FALSE`.

- parallel.core:

  Default: `parallel.core = parallel::detectCores() - 1`.

## Value

A tidy dataframe with these columns:

1.  MARKERS: stable identifier composed of a filesystem-safe chromosome
    component, LOCUS, and POS, separated by two underscores. De novo
    markers use `DENOVO__LOCUS__POS`. A reference chromosome such as
    `NC_054479.1` remains unchanged in CHROM but is encoded as
    `NC_054479_1` inside MARKERS. Genomic coordinates must be read from
    CHROM and POS rather than recovered by splitting MARKERS.

2.  CHROM: the exact reference sequence name; for de novo markers:
    DENOVO.

3.  LOCUS: the locus.

4.  POS: the SNP id on the LOCUS.

5.  REF: the reference allele.

6.  ALT: the alternate allele.

7.  CALL_RATE: call rate output specific of DArT.

8.  AVG_COUNT_REF: the coverage for the reference allele, output
    specific of DArT.

9.  AVG_COUNT_SNP: the coverage for the alternate allele, output
    specific of DArT.

10. REP_AVG: the reproducibility average, output specific of DArT.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
clownfish.dart.tidy <- genometranslator::tidy_dart_metadata(
data = "clownfish.dart.tsv",
verbose = TRUE)
} # }
```

# Read a genind object

Import an adegenet `genind` object, standardize its sample and locus
information, and optionally produce tidy genomic data or a GDS
representation. Diploid biallelic and multiallelic objects are
supported; GDS generation is currently limited to biallelic data.

## Usage

``` r
read_genind(data, tidy = TRUE, gds = TRUE, write = FALSE, verbose = FALSE)
```

## Arguments

- data:

  (path or object) A genind object in the global environment or path to
  a genind file that will be open with `readRDS`.

- tidy:

  (logical) Generate a tidy dataset. Default: `tidy = TRUE`.

- gds:

  Logical. Generate a genometranslator GDS representation. Currently,
  for biallelic datasets only. Default: `gds = TRUE`.

- write:

  Logical. Save the tidy table as a uniquely named RDS file. Default:
  `write = FALSE`.

- verbose:

  Logical indicating whether progress messages are emitted. Default:
  `verbose = FALSE`.

## Value

With `tidy = TRUE`, a tidy tibble. With `tidy = FALSE, gds = TRUE`, the
generated GDS result. With both options false, the original `genind`
object. tidy=TRUE takes precedence and does not create a GDS as a side
effect. Requesting GDS for multiallelic input is an explicit error; the
tidy representation supports multiallelic loci.

## Note

[genind](https://github.com/thibautjombart/adegenet) objects, like
genepop, are not optimal genomic format for RADseq datasets, they lack
important genotypes and markers metadata: chromosome, locus, snp,
position, read depth, allele depth, etc.
[genlight](https://github.com/thibautjombart/adegenet) object is a more
interesting container and is memory efficient, see
[`read_genlight`](https://thierrygosselin.github.io/genometranslator/reference/read_genlight.md).

Alleles are assigned stable codes in the object's allele order. The
allele_dictionary attribute retains the original allele labels. Locus
names, including periods, are preserved rather than parsed as allele
separators.

In the unlikely event that the genind object as no
stratification/population, *pop* will be added to the strata column.

## Dependencies

Required package dependencies are declared in DESCRIPTION and installed
with genometranslator. Run
[`genometranslator_dependencies()`](https://thierrygosselin.github.io/genometranslator/reference/genometranslator_dependencies.md)
to inspect core packages, optional packages, and external executables.

Reading and writing `genind` objects requires the optional CRAN package
[adegenet](https://cran.r-project.org/package=adegenet).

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
  data("nancycats", package = "adegenet")
  cats <- genometranslator::read_genind(nancycats, gds = FALSE)
}
} # }
```

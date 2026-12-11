# Write PLINK

Export genomic data to PLINK 2 PGEN/PVAR/PSAM or PLINK 1 BED/BIM/FAM,
PED/MAP, or TPED/TFAM. The active data are first represented as VCF and
the official PLINK 2 engine creates the requested fileset. Used
internally in
[genometranslator](https://github.com/thierrygosselin/genometranslator)
and [assigner](https://github.com/thierrygosselin/assigner) and might be
of interest for users.

## Usage

``` r
write_plink(
  data,
  filename = NULL,
  format = c("pgen", "bed", "ped", "tped"),
  path.folder = getwd(),
  plink.path = NULL,
  plink.args = character(),
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- data:

  A tidy data frame object in the global environment or a tidy data
  frame in wide or long format in the working directory. *How to get a
  tidy data frame ?* Look into genometranslator
  [`tidy_genome`](https://thierrygosselin.github.io/genometranslator/reference/tidy_genome.md).

- filename:

  Output prefix without a PLINK extension. With `NULL`, a timestamped
  prefix is created in `path.folder`.

- format:

  Output flavour: `"pgen"` (PGEN/PVAR/PSAM), `"bed"` (BED/BIM/FAM),
  `"ped"` (PED/MAP), or `"tped"` (TPED/TFAM). Default: `"pgen"`.

- path.folder:

  Output directory. Default: current working directory.

- plink.path:

  Optional path to PLINK 2. With `NULL`, executable names `plink2` and
  then `plink` are searched on PATH.

- plink.args:

  Additional PLINK 2 command-line arguments. These are appended before
  `--out`; use only documented PLINK 2 flags.

- overwrite:

  Logical. Permit replacement of an existing fileset. Default: `FALSE`.

- verbose:

  Logical. Print PLINK 2 progress. Default: `TRUE`.

## Value

Invisibly, the paths of every file in the generated PLINK fileset.

## Details

PGEN is the recommended general PLINK output. BED is useful for
ADMIXTURE and other software that expects PLINK 1 binary input. PED and
TPED are uncompressed legacy exchange formats. BED, PED, and TPED
workflows should normally use filtered biallelic markers; this function
does not silently remove unsuitable variants.

## Data filtering

This writer does not silently filter markers or individuals. It may
validate requirements imposed by the destination format and stop with an
informative error when the input is unsuitable. It is the user's
responsibility to filter and quality-control the data appropriately for
the intended analysis before generating the output. Use
[radr](https://thierrygosselin.github.io/radr/) or another suitable
workflow when filtering is required.

## Dependencies

Required package dependencies are declared in `DESCRIPTION` and are
installed with genometranslator. Any additional dependency needed only
for this format or option is identified in this help page. Use
[`genometranslator_dependencies()`](https://thierrygosselin.github.io/genometranslator/reference/genometranslator_dependencies.md)
to inspect the availability of core packages, optional packages, and
external executables.

## References

Purcell S, Neale B, Todd-Brown K, Thomas L, Ferreira MAR, Bender D, et
al. PLINK: a tool set for whole-genome association and population-based
linkage analyses. American Journal of Human Genetics. 2007: 81: 559–575.
doi:10.1086/519795

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
# Modern PLINK 2 files
genometranslator::write_plink(genome, "study", format = "pgen")

# PLINK 1 binary files for ADMIXTURE and legacy pipelines
genometranslator::write_plink(genome, "study_admixture", format = "bed")

# Text-based legacy exports
genometranslator::write_plink(genome, "study", format = "ped")
genometranslator::write_plink(genome, "study", format = "tped")
} # }
```

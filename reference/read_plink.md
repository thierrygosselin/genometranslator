# Read PLINK

Read PLINK 1 BED/BIM/FAM, PED/MAP, or TPED/TFAM files and PLINK 2
PGEN/PVAR/PSAM files. Inputs are converted to a connection SeqArray
[SeqArray](https://github.com/zhengxwen/SeqArray) GDS object/file of
class `SeqVarGDSClass` (Zheng et al. 2017). The Genomic Data Structure
(GDS) file format is detailed in
[gdsfmt](https://github.com/zhengxwen/gdsfmt).

Used internally in
[genometranslator](https://github.com/thierrygosselin/genometranslator)
and might be of interest for users.

## Usage

``` r
read_plink(
  data,
  filename = NULL,
  strata = NULL,
  plink.path = NULL,
  parallel.core = parallel::detectCores() - 1,
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  Path to the primary PLINK genotype file: `.pgen`, `.bed`, `.ped`, or
  `.tped`. Companion files with the same prefix must be present.

  - PLINK 2: `pgen/pvar/psam` (`pvar.zst` is accepted).

  - PLINK 1 binary: `bed/bim/fam`.

  - PLINK 1 text: `ped/map` or `tped/tfam`.

- filename:

  (optional) The file name of the Genomic Data Structure (GDS) file.
  genometranslator will append `.gds` to the filename. If the filename
  chosen exists in the working directory, the default
  `radiator_datetime.gds` is chosen. Default: `filename = NULL`.

- strata:

  Optional sample metadata passed to the VCF/GDS importer for formats
  normalized with PLINK 2.

- plink.path:

  Optional path to the PLINK 2 executable. With `NULL`, `plink2` and
  then `plink` are searched on PATH.

- parallel.core:

  Default: `parallel.core = parallel::detectCores() - 1`.

- verbose:

  Logical indicating whether progress messages are emitted. Default:
  `verbose = TRUE`.

- ...:

  Additional arguments passed to lower-level readers, translators, or
  writers.

## Value

A writable `SeqVarGDSClass` connection for every supported flavour.
Changed sample, population, and marker identifiers are recorded in
`genometranslator_dictionary_synonyms_YYYYMMDD@HHMM.tsv`; its rows and
path are also available through the identifier_dictionary and
identifier_dictionary_file attributes.

## Details

BED is imported directly with SeqArray. PGEN, PED, and TPED are
converted to a temporary VCF with PLINK 2 and then imported to GDS. The
temporary conversion files are removed after a successful import.

## Dependencies

Required package dependencies are declared in DESCRIPTION and installed
with genometranslator. Run
[`genometranslator_dependencies()`](https://thierrygosselin.github.io/genometranslator/reference/genometranslator_dependencies.md)
to inspect core packages, optional packages, and external executables.

Binary BED input uses the declared Bioconductor dependencies SeqArray
and gdsfmt. PLINK 2 is required to normalize PGEN/PVAR/PSAM, PED/MAP,
and TPED/TFAM input.

## References

Zheng X, Gogarten S, Lawrence M, Stilp A, Conomos M, Weir BS, Laurie C,
Levine D (2017). SeqArray – A storage-efficient high-performance data
format for WGS variant calls. Bioinformatics.

PLINK: a tool set for whole-genome association and population-based
linkage analyses. American Journal of Human Genetics. 2007: 81: 559–575.
doi:10.1086/519795

## See also

[PLINK 2 formats](https://www.cog-genomics.org/plink/2.0/formats)

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
modern <- genometranslator::read_plink("study.pgen")
admixture <- genometranslator::read_plink("study.bed")
legacy <- genometranslator::read_plink("study.tped")
} # }
```

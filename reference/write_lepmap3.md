# Write Lep-MAP3

Export a validated VCF and transposed pedigree for Lep-MAP3 ParentCall2,
using genotype likelihoods retained in a SeqArray GDS.

## Usage

``` r
write_lepmap3(
  data,
  pedigree,
  likelihood = c("auto", "PL", "GL"),
  filename = NULL,
  path.folder = getwd(),
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- data:

  Open SeqArray GDS or existing GDS path.

- pedigree:

  Data frame or tab-separated file with FAMILY, INDIVIDUALS, FATHER,
  MOTHER and SEX. IDs must match the active GDS samples exactly. Parent
  IDs use 0 for unknown; SEX uses 1 (male), 2 (female), or 0 (unknown).
  Optional PHENOTYPE defaults to 0 and is not used for linkage mapping.

- likelihood:

  Likelihood field: auto prefers PL, otherwise GL. An explicit choice
  exports only that field alongside GT; no likelihoods are manufactured.

- filename:

  Output basename.

- path.folder:

  Output directory.

- overwrite:

  Replace existing export files.

- verbose:

  Display messages wrapped to 80 characters.

## Value

Invisibly, named paths to the VCF, pedigree, sample and marker mapping
tables, and a text file containing an example ParentCall2 command.

## Details

- Supports diploid, biallelic A/C/G/T SNPs. Unsupported variants are
  rejected, not silently discarded. Active GDS filters and metadata
  whitelists are respected; the caller's GDS selection is restored on
  success or error.

- PL values must be non-negative integers; GL values must be finite
  log10 likelihoods. Each observed vector contains three values in VCF
  order (REF/REF, REF/ALT, ALT/ALT). Fully missing vectors remain
  missing; partial vectors and markers without any observed likelihoods
  are rejected.

- The minimal VCF retains GT and the selected likelihood field, not
  unrelated annotations. PL/GL values are not converted to posterior
  calls.

- Pedigrees are matched by sample ID, never by row order or STRATA. This
  initial exporter requires all named parents to be exported samples in
  the same family. Parent sex, self-parenting and ancestry cycles are
  checked. At least one parent-offspring relationship is required.
  Unsequenced parents and other more general Lep-MAP3 inputs are not
  supported by this exporter.

- Pedigree rows are family, individual, father, mother, sex, phenotype;
  each starts with CHR and POS. The command is a template, not an
  executed analysis. No sex-chromosome model, segregation filter or
  linkage threshold is selected automatically. Population HWE/LD filters
  should not be applied indiscriminately to mapping families.

## References

Rastas, P. (2017). Lep-MAP3: robust linkage mapping even for
low-coverage whole genome sequencing data. Bioinformatics, 33,
3726-3732.
[doi:10.1093/bioinformatics/btx494](https://doi.org/10.1093/bioinformatics/btx494)
.

## See also

[Lep-MAP3 input
specification](https://sourceforge.net/p/lep-map3/wiki/LM3%20Home/),
`read_vcf`, `write_vcf`.

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
pedigree <- data.frame(FAMILY = "F1",
  INDIVIDUALS = c("father", "mother", "offspring"),
  FATHER = c("0", "0", "father"), MOTHER = c("0", "0", "mother"),
  SEX = c(1, 2, 0))
write_lepmap3("family.gds", pedigree, filename = "family")
} # }
```

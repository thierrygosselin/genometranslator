# Write an Arlequin file

Export active diploid GDS genotypes as an Arlequin project, with sample,
population, and allele-code mapping tables.

## Usage

``` r
write_arlequin(
  data,
  pop.levels = NULL,
  filename = NULL,
  strata = NULL,
  group.column = "STRATA",
  path.folder = getwd(),
  chunk.size = 32L,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- data:

  A GDS filepath or open `SeqVarGDSClass` connection.

- pop.levels:

  Complete population order; never a population filter.

- filename:

  Output basename, optionally ending in `.arp`.

- strata:

  Sample metadata data frame or TSV file. NULL uses GDS metadata. Must
  cover every active sample, with unique `INDIVIDUALS` identifiers.

- group.column:

  Population column in sample metadata.

- path.folder:

  Output directory.

- chunk.size:

  Number of individuals read per block.

- overwrite:

  Replace existing output files.

- verbose:

  Display messages, wrapped to 80 columns.

## Value

Invisibly, a list of output paths, sample/population maps, and exported
variant IDs. The input GDS is not modified.

## Details

Writes diploid `STANDARD` data with unknown gametic phase. Individuals
have frequency one and two allele rows. Missing alleles are `?`,
matching the profile declaration. Each biallelic or multiallelic record
is one locus, with REF coded 1 and successive ALTs coded 2, 3, etc.
Original sequences are recorded in the allele map. Phase is not
exported. Haploid, polyploid, and presence/absence data are not
supported.

Exports the intersection of active selections and metadata whitelists.
Temporary selections are restored on success or error. Filepaths are
opened read-only and closed; caller-owned connections remain open. Safe
identifiers replace sample/population names in the project; mapping
tables retain the original names. The Structure section puts all
populations in one group, without inferring a biological hierarchy.

## References

Excoffier, L., Laval, G., and Schneider, S. (2005). Arlequin ver. 3.0:
An integrated software package for population genetics data analysis.
Evolutionary Bioinformatics Online, 1, 47-50.

Official Arlequin format specification (sections 4 and 5):
<https://cmpg.unibe.ch/software/arlequin3522/man/Arlequin35.pdf>

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
export <- genometranslator::write_arlequin(
  "study.gds", strata = "samples.tsv", filename = "study",
  path.folder = "exports"
)
export$files
} # }
```

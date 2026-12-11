# Read and prepare strata

Import and prepare sample metadata for genomic analyses. In addition to
reading a table, `read_strata()` standardizes identifiers, validates the
population-level arguments, controls factor ordering and relabelling,
selects populations, removes blacklisted individuals, and returns the
resolved metadata and filtering configuration together.

The prepared table can therefore be used as both sample metadata and a
sample whitelist by downstream genometranslator functions.

## Usage

``` r
read_strata(
  strata,
  pop.levels = NULL,
  pop.labels = NULL,
  pop.select = NULL,
  blacklist.id = NULL,
  keep.two = FALSE,
  path.folder = getwd(),
  filename = NULL,
  write.dictionary = TRUE,
  verbose = FALSE
)
```

## Arguments

- strata:

  A data frame containing sample metadata, or the path to a
  tab-delimited metadata file. The required columns are `INDIVIDUALS`
  and `STRATA`; `POP_ID` is accepted as an alias for `STRATA`.
  Additional metadata columns are retained unless `keep.two = TRUE`.

- pop.levels:

  (optional, string) This refers to the levels in a factor. In this
  case, the id of the pop. Use this argument to have the pop ordered
  your way instead of the default alphabetical or numerical order. e.g.
  `pop.levels = c("QUE", "ONT", "ALB")` instead of the default
  `pop.levels = c("ALB", "ONT", "QUE")`. White spaces in population
  names are replaced by underscore. Default: `pop.levels = NULL`.

- pop.labels:

  (optional, string) Use this argument to rename/relabel your pop or
  combine your pop. e.g. To combine `"QUE"` and `"ONT"` into a new pop
  called `"NEW"`: (1) First, define the levels for your pop with
  `pop.levels` argument: `pop.levels = c("QUE", "ONT", "ALB")`. (2)
  then, use `pop.labels` argument:
  `pop.labels = c("NEW", "NEW", "ALB")`. To rename `"QUE"` to `"TAS"`:
  `pop.labels = c("TAS", "ONT", "ALB")`. Default: `pop.labels = NULL`.
  White spaces in population names are replaced by underscore.

- pop.select:

  (optional, string) Selected list of populations for the analysis. e.g.
  `pop.select = c("QUE", "ONT")` to select `QUE` and `ONT` population
  samples (out of 20 pops). If `pop.labels` argument was used to rename
  the strata column, use the new names with `pop.select`. Default:
  `pop.select = NULL`.

- blacklist.id:

  (optional, path or object) A blacklist file in the working directory
  or object in the global environment. The data frame as 1 column (named
  `INDIVIDUALS`) and is filled with the individual IDs The ids are
  cleaned with
  [`clean_ind_names`](https://thierrygosselin.github.io/genometranslator/reference/clean_ind_names.md)
  for separators, only `-` are tolerated. Duplicates are removed
  automatically. Default: `blacklist.id = NULL`.

- keep.two:

  (optional, logical) The output is limited to 2 columns:
  `INDIVIDUALS, STRATA`. By default all the samples metadata is
  imported. Default: `keep.two = FALSE`.

- path.folder:

  (optional, path) If `!is.null(blacklist.id) || !is.null(pop.select)`,
  the modified strata is written by default in the working directory.
  Default: `path.folder = getwd()`.

- filename:

  (optional, character) If
  `!is.null(blacklist.id) || !is.null(pop.select)`, the modified strata
  is written by default in the working directory with date and time
  appended to `strata_genometranslator_filtered`, to make the file
  unique. If you plan on writing more than 1 strata file per minute, use
  this argument to supply the unique filename. When filename is not
  NULL, it will also trigger saving the strata to a file. Default:
  `filename = NULL`.

- write.dictionary:

  Write an identifier-synonym dictionary when sample or population
  identifiers are standardized. Importers set this to `FALSE` internally
  and merge the rows into their format-level dictionary. Default:
  `write.dictionary = TRUE`.

- verbose:

  Logical indicating whether progress messages are emitted. Default:
  `verbose = FALSE`.

## Value

A list containing:

- `strata`:

  The standardized, ordered, and optionally filtered sample-metadata
  table.

- `pop.levels`:

  The resolved order of the `STRATA` factor.

- `pop.labels`:

  The resolved group labels, when supplied.

- `pop.select`:

  The standardized population selection.

- `blacklist.id`:

  The standardized individual blacklist.

- `identifier.dictionary`:

  A tibble mapping changed original identifiers to their standardized
  synonyms. Unchanged identifiers are omitted.

- `identifier.dictionary.file`:

  The dictionary path, or `NULL` when no identifier changed or writing
  was disabled internally.

## Details

The minimum table contains `INDIVIDUALS` and `STRATA`. `STRATA` can
represent populations, sampling sites, sequencing batches, families, or
another grouping appropriate to the analysis. Other descriptive columns
are preserved as sample metadata.

`read_strata()` performs the following preparation:

1.  reads every input column as character data when `strata` is a file;

2.  renames `POP_ID` to `STRATA` when `STRATA` is absent;

3.  checks that the input is tabular, contains both required columns and
    at least one row, and has no missing or empty sample or group
    identifiers;

4.  standardizes `INDIVIDUALS` with
    [`clean_ind_names`](https://thierrygosselin.github.io/genometranslator/reference/clean_ind_names.md)
    and replaces spaces in `STRATA`, level, label, and selection values
    with underscores;

5.  checks that `pop.labels` has a corresponding `pop.levels` value and
    that both vectors have equal length;

6.  establishes the `STRATA` factor order and optionally relabels or
    combines groups;

7.  removes individuals supplied through `blacklist.id` and retains only
    groups supplied through `pop.select`;

8.  standardizes DArT `TARGET_ID`, when present, and sorts rows by
    `STRATA` and `INDIVIDUALS`; and

9.  writes the prepared table when filtering changed it or when
    `filename` is supplied; and

10. records every changed sample or population identifier in
    `genometranslator_dictionary_synonyms_YYYYMMDD@HHMM.tsv`.

When passed to an importer, the prepared strata table takes precedence
over population assignments embedded in the genomic format. It also acts
as a sample whitelist: samples absent from the table are not retained by
importers that use strata for matching, including VCF and haplotype
workflows.

A Stacks population map can be used after its columns are named
`INDIVIDUALS` and `STRATA`.

## Column handling

- `INDIVIDUALS`:

  Required. Converted to character and standardized with
  [`clean_ind_names`](https://thierrygosselin.github.io/genometranslator/reference/clean_ind_names.md):
  underscores and colons become hyphens, while spaces and commas are
  removed. Missing and empty identifiers are rejected.

- `STRATA`:

  Required canonical grouping column. Converted to a factor after spaces
  are replaced with underscores. Its levels can be ordered, relabelled,
  combined, or selected with `pop.levels`, `pop.labels`, and
  `pop.select`. Missing and empty values are rejected. The returned
  column is always named `STRATA`.

- `POP_ID`:

  Accepted only as an input alias when `STRATA` is absent. It is renamed
  to `STRATA` during preparation.

- `TARGET_ID`:

  Optional DArT identifier. Converted to uppercase and standardized with
  [`clean_ind_names`](https://thierrygosselin.github.io/genometranslator/reference/clean_ind_names.md).

- Other columns:

  Preserved without renaming or recoding and returned as additional
  sample metadata. Set `keep.two = TRUE` to retain only `INDIVIDUALS`
  and `STRATA`.

For DArT data see
[`read_dart`](https://thierrygosselin.github.io/genometranslator/reference/read_dart.md)

[example.strata.tsv](https://www.dropbox.com/s/g0vsek0dmtpxntt/example.strata.tsv?dl=0).

[example.dart.strata.tsv](https://www.dropbox.com/s/utq2h6o00v55kep/example.dart.strata.tsv?dl=0).

## VCF

VCF file users, not sure about the sample id inside your file ? See the
example in
[`extract_individuals_vcf`](https://thierrygosselin.github.io/genometranslator/reference/extract_individuals_vcf.md)

## DArT

DArT file users, not sure about the sample id inside your file ? See the
example in
[`extract_dart_target_id`](https://thierrygosselin.github.io/genometranslator/reference/extract_dart_target_id.md)

## Dependencies

Required package dependencies are declared in `DESCRIPTION` and are
installed with genometranslator. Any additional dependency needed only
for this format or option is identified in this help page. Use
[`genometranslator_dependencies()`](https://thierrygosselin.github.io/genometranslator/reference/genometranslator_dependencies.md)
to inspect the availability of core packages, optional packages, and
external executables.

## See also

[`summary_strata`](https://thierrygosselin.github.io/genometranslator/reference/summary_strata.md),
[`change_pop_names`](https://thierrygosselin.github.io/genometranslator/reference/change_pop_names.md),
[`update_gds_strata`](https://thierrygosselin.github.io/genometranslator/reference/update_gds_strata.md)

## Examples

``` r
if (FALSE) { # \dontrun{
strata.info <- genometranslator::read_strata(strata)

# The result contains the prepared table and the resolved settings.
names(strata.info)

# to get the strata
new.strata <- strata.info$strata

# Filtering the metadata also writes the prepared strata table.

new.strata <- genometranslator::read_strata(
    strata = strata,
    blacklist.id = "blacklisted.ids.tsv",
    pop.select = c("TAS", "SA")
    )

} # }
```

# Write COLONY

Export diploid allele-index calls from a SeqArray GDS to a COLONY input
file, with sample, locus and allele correspondence tables. This function
exports data; it does not run COLONY or infer relationships.

## Usage

``` r
write_colony(
  data,
  strata = NULL,
  sample.markers = NULL,
  pop.select = NULL,
  allele.freq = NULL,
  inbreeding = 0,
  mating.sys.males = 0,
  mating.sys.females = 0,
  clone = 0,
  run.length = 2,
  analysis = 1,
  allelic.dropout = 0,
  error.rate = 0.02,
  random.seed = 1234L,
  role.column = NULL,
  probability.father = NULL,
  probability.mother = NULL,
  num.runs = 1L,
  filename = NULL,
  path.folder = getwd(),
  chunk.size = 32L,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- data:

  Open SeqArray GDS or an existing GDS path. Active selections and
  genometranslator whitelists are respected and restored after export.

- strata:

  Optional sample metadata table or TSV file with unique INDIVIDUALS.
  Must cover every active sample; matching is by ID, not row order.

- sample.markers:

  Optional number of loci to sample without replacement.

- pop.select:

  Optional STRATA values to retain before locus sampling.

- allele.freq:

  NULL to let COLONY estimate frequencies, "overall" to estimate them
  from all exported samples, or STRATA values defining the frequency
  reference subset. Every allele observed in the export must occur in
  that subset. Empirical frequencies are not rounded to two decimals.

- inbreeding:

  0 for no inbreeding, 1 to allow inbreeding.

- mating.sys.males, mating.sys.females:

  0 for polygamy, 1 for monogamy. These describe mating over the sampled
  cohorts, not only one breeding season.

- clone:

  0 to disable clone inference, 1 to enable it.

- run.length:

  1, 2, 3 or 4 for short, medium, long or very long runs.

- analysis:

  0 for pairwise-likelihood score, 1 for full likelihood, or 2 for their
  combined method.

- allelic.dropout, error.rate:

  Scalar allelic-dropout and other typing error probabilities from zero
  (inclusive) to one (exclusive). Applied to every exported locus.

- random.seed:

  Positive integer used for locus sampling and written to COLONY.
  Default 1234. Sampling restores the caller's R random-number state.

- role.column:

  Optional metadata column containing offspring, father or mother
  (case-insensitive; whitespace is trimmed). Each sample has one role.
  NULL treats all samples as offspring. At least one offspring is
  required.

- probability.father, probability.mother:

  Candidate-parent inclusion probabilities from zero to one, inclusive.
  Required when candidates are present; otherwise zero. They are not
  estimated from the number of candidates.

- num.runs:

  Number of replicate COLONY runs.

- filename:

  Output basename, optionally ending in .dat.

- path.folder:

  Output directory.

- chunk.size:

  Number of samples per GDS read block.

- overwrite:

  Allow replacement of existing export files.

- verbose:

  Display messages wrapped to 80 characters.

## Value

Invisibly, named paths to the COLONY .dat file and sample, locus and
allele mapping TSV files. COLONY uses S1... sample IDs and L1... locus
IDs; interpret results through these tables. Run COLONY in a separate
folder for each dataset: its output prefix is the fixed safe name
colony_result.

## Details

- Exports codominant, diploid SNP or multiallelic calls. Allele codes
  are positive integers local to each locus. Fully missing calls become
  0 0; partially missing calls, symbolic alleles and presence/absence
  data are rejected.

- Uses dioecious diploid settings, full-sibship scaling, no sibship
  prior, no known/excluded relationships, and very-high likelihood
  precision. Haplodiploid, dominant-marker and overlapping sample-role
  exports are not supported. Candidate parents are optional, never
  guessed from sample names.

- Rejects loci without at least two observed alleles across exported
  samples. No imputation, LD pruning or biological null-allele calling
  occurs. Assess population structure, batch effects, linkage and typing
  errors before inference. Multiple SNPs from one RAD locus are not
  independent evidence.

- Depth, genotype likelihoods and phase are not represented in this
  hard-call format. Preserve the original GDS. Error-rate parameters are
  locus-level model settings, not per-genotype GL or PL values.

- Reads the GDS in sample blocks, but retains the exported allele matrix
  in RAM. This is not an out-of-core whole-genome inference workflow.

- Files are staged before publication; existing files are protected
  unless overwrite is TRUE. The GDS is never modified.

## References

Jones, O. R., & Wang, J. (2010). COLONY: a program for parentage and
sibship inference from multilocus genotype data. Molecular Ecology
Resources, 10, 551–555.
[doi:10.1111/j.1755-0998.2009.02787.x](https://doi.org/10.1111/j.1755-0998.2009.02787.x)
.

Wang, J. (2012). Computationally efficient sibship and parentage
assignment from multilocus marker data. Genetics, 191, 183–194.
[doi:10.1534/genetics.111.138149](https://doi.org/10.1534/genetics.111.138149)
.

## See also

<https://www.zsl.org/about-zsl/resources/software/colony> for the
official software and user guide, section 4.1 (input specification).

## Author

Thierry Gosselin <thierrygosselin@icloud.com>

## Examples

``` r
if (FALSE) { # \dontrun{
files <- genometranslator::write_colony("study.gds",
  filename = "study", path.folder = "colony_export", random.seed = 1234)
# For candidate parents, metadata must assign each sample one explicit role:
files <- genometranslator::write_colony("study.gds", strata = "samples.tsv",
  role.column = "ROLE", probability.father = 0.5,
  probability.mother = 0.5, filename = "parentage")
} # }
```

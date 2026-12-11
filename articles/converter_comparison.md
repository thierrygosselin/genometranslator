# Choosing a genomic data converter

## Compare conversion paths, not just format lists

A converter must preserve the information required by the downstream
analysis. Test sample identities, allele identities, ploidy,
missingness, chromosome names, positions, phase, and relevant
annotations. A successful exit alone is not proof of a faithful
conversion. This article records scoped comparisons with other
converters; it is not a claim that genometranslator supports every
format or that every alternative is unreliable.

## PGDSpider 3.0.0.0: caution with VCF

PGDSpider provides a broad collection of population-genetic formats, a
GUI, and configurable command-line conversions (Lischer & Excoffier,
2012). Its documentation explicitly warns that whole-input memory use
makes very large NGS files unsuitable. See the [official
website](https://software.bioinformatics.unibe.ch/pgdspider/).

On 4 September 2026, the supplied version 3.0.0.0 was examined using
compiled class inspection and synthetic CLI conversions under Java 17.
These findings are version- and path-specific, not conclusions drawn
from software age or unverified issue reports. They should be retested
against future versions.

### Reproduced concerns

| Conversion/test | Observed result | Interpretation |
|:---|:---|:---|
| VCF input with `GT:PL` values `0/0:.` and `0/1:.`; likelihood calling disabled | Both calls became missing | Missing PL erased valid GT calls even though PL-based calling was disabled. |
| Biallelic VCF input with sample `DP` values but no `GT`; likelihood calling disabled | Both samples became `0/1` | Depth alone does not establish heterozygosity. |
| VCF to VCF | Tested DP/PL fields were dropped; `QUAL=50` became `QUAL=-1` | Not an annotation-preserving round-trip; missing QUAL should be `.`. |
| Microsatellite Genepop to PED | An unsupported-data error was logged, followed by a completion message and exit status zero | Scripts must inspect output and logs, not only the exit status. |

The VCF reader behaviour is visible in
`ParseVcf.parseDataLineVariant()`; the SNP VCF output is constructed in
`VcfWriter`. The initial two reader problems were reproduced in runs
reporting successful conversion. These are not merely losses imposed by
a less expressive destination format.

The [VCF
specification](https://samtools.github.io/hts-specs/VCFv4.3.pdf) allows
genotype fields without GT. A converter must not manufacture calls in
their absence. Missing likelihoods likewise do not imply that an
existing GT is missing.

### Controls that worked and limits of the audit

- A diploid Genepop round-trip preserved the tested allele pairs,
  missing data, and population boundaries; allele-code width changed
  from two to three digits.
- Genepop to FSTAT preserved the tested genotypes and population
  assignments.
- SNP-coded Genepop to PED preserved the tested allele pairs and
  missingness.
- Arlequin, STRUCTURE, BCF, and other paths were not exhaustively
  tested. These findings do not establish that all PGDSpider conversions
  are defective.

### Minimal VCF reproduction

Use two samples and three biallelic records, with matching VCF header
definitions:

| Record     | FORMAT | Sample 1 | Sample 2 |
|:-----------|:-------|:---------|:---------|
| Control    | GT:DP  | 0/0:10   | 0/1:12   |
| Missing PL | GT:PL  | 0/0:.    | 0/1:.    |
| No GT      | DP     | 10       | 12       |

Set `PARSER_FORMAT=VCF`, `WRITER_FORMAT=VCF`,
`VCF_PARSER_PLOIDY_QUESTION=DIPLOID`, `VCF_PARSER_PL_QUESTION=false`,
`VCF_PARSER_MONOMORPHIC_QUESTION=true`,
`VCF_PARSER_EXC_MISSING_LOCI_QUESTION=false`, and
`VCF_WRITER_DATA_TYPE_QUESTION=SNP`; leave optional quality thresholds
unset. Compare the output allele calls and annotations with the input,
not just the number of records. All three records can remain while their
meaning changes.

## genometranslator: safeguards and limitations

For supported VCF/GDS workflows,
[`read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.md)
and
[`write_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/write_vcf.md)
use SeqArray. Imported INFO and FORMAT fields can be retained in GDS and
exported again. Use `vcf.metadata = TRUE` to request all available
FORMAT fields. Use `markers.info` to choose the INFO fields needed
downstream. The defaults can select fields based on the caller. Check
exported sample and marker IDs as well as allele indices, phase,
missingness, and the annotation definitions. After sample subsetting,
original INFO values such as `AC`, `AN`, and `AF` can still describe the
input panel. Recalculate them for the exported samples when needed.

For VCF Zarr output,
[`write_zarr()`](https://thierrygosselin.github.io/genometranslator/reference/write_zarr.md)
delegates the VCF-to-Zarr encoding to the reference `vcf2zarr`
implementation from `bio2zarr`. The package therefore does not maintain
a second, partial interpretation of the VCF Zarr specification. The
fidelity of a Zarr export still depends on which INFO and FORMAT fields
were retained when the source VCF was imported into GDS.

For VCF Zarr input,
[`read_vcz()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcz.md)
(also available as
[`read_zarr()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcz.md))
delegates decoding to `vcztools view` and then imports the streamed
temporary VCF through
[`read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.md).
[`read_genome()`](https://thierrygosselin.github.io/genometranslator/reference/read_genome.md)
selects this path automatically for `.vcz` and `.zarr` inputs. This
supports the VCF Zarr schema rather than arbitrary Zarr arrays.

The comparison also exposed issues in genometranslator, addressed as
follows:

- VCF chromosome names are imported without SeqArray’s default `chr`
  stripping.
- Valid FORMAT cardinalities, including AD `Number=R` and PL `Number=G`,
  are no longer unconditionally replaced by `.`. Malformed caller output
  may need explicit header repair before import; valid headers should
  not be weakened.
- Every sample-bearing record is checked for a leading GT before output
  creation. A record without GT is valid VCF but is not supported by
  this genotype-GDS import route. Previously it could produce a GDS that
  failed during subsequent VCF export.

For GT-free records, retain the original VCF. If genotype storage is
required, prepare a separate copy with explicitly missing GT calls using
known sample ploidy, or perform upstream genotype calling. Do not assume
diploidy, infer GT from depth alone, or replace missing calls with
reference homozygotes. This is an explicit unsupported-input safeguard,
not support for likelihood-only VCF. Existing affected GDS files should
be reimported from the original VCF; these changes cannot reconstruct
discarded names or annotations.

Regression tests cover valid calls with missing PL, chromosome
identifiers, FORMAT cardinalities, and late records without GT. They are
not a guarantee of lossless conversion for every VCF extension. Blocked
gVCF remains unsupported. Some exporters materialise matrices in RAM
despite the file-backed GDS input.

## genepopedit: manipulation is not necessarily format-neutral

The supplied genepopedit 1.0.0.6 source was examined on 4 September
2026. The findings below concern specific helpers and export paths, not
every operation in the package. Its documented scope is diploid,
six-digit allele coding and prescribed sample-name and spacing
conventions.

- **Missing alleles can enter frequency calculations.** In the supplied
  `AlleleFreqLoci` helper, `c("001001", "000000", "000000")` gives a
  frequency of 1/3 for allele 1, rather than 1 among called alleles. The
  companion `AlleleFreq` helper selects missing code `0` as the major
  allele for this example. Missing codes are removed only when more than
  two distinct allele values are present. A monomorphic population with
  missing observations is therefore an important failure case. An
  entirely missing vector returns 0 rather than an undefined frequency.
  These are direct helper reproductions, not a test of every end-to-end
  filtering workflow.
- **The requested in-memory FSTAT result is not returned.** A small
  compliant input with `genepop_fstat(..., addworkspace = TRUE)`
  returned `NULL` rather than the promised data frame. The object is
  assigned locally but is not returned along that branch.
- **Population naming conventions matter.** Two separate `Pop` blocks
  using the same sample-name prefix were merged by the tested
  individual-subsetting and FSTAT-export paths. The README requires
  population prefixes before the underscore, so this is a documented
  input convention that callers must respect—not evidence that all
  compliant Genepop files are mishandled. Do not assume explicit `Pop`
  boundaries always take precedence over names.

Successful controls are equally important: the frequency helper returned
0.75 for allele 1 in `c("001001", "001002", "000000")`; a two-population
FSTAT fixture with distinct, compliant population prefixes retained both
groups. These controls narrow the concerns to the cases described above.

Relevant source:
[AlleleFreqLoci](https://github.com/rystanley/genepopedit/blob/master/R/AlleleFreqLoci.R),
[AlleleFreq](https://github.com/rystanley/genepopedit/blob/master/R/AlleleFreq.R),
[genepop_fstat](https://github.com/rystanley/genepopedit/blob/master/R/genepop_fstat.R),
and the [input conventions](https://github.com/rystanley/genepopedit).
These links may change; the findings refer to the inspected version.

For genomic workflows, keep the annotated VCF/GDS as the working master
and export Genepop only when a downstream analysis requires it. A
dedicated Genepop editor can still be useful for its intended inputs,
but it cannot recover read depths, likelihoods or genomic annotations
absent from Genepop.

## dartR.captive: COLONY export options need validation

The supplied `dartR.captive-main.zip` was inspected on 4 September 2026,
specifically `R/gl2colony.r` (`gl2colony()`, `parental.ids()` and its
local `gl2structure()` helper). These findings concern that source
snapshot, not every dartR release and not COLONY’s inference engine. The
requirements below were checked against the COLONY user guide supplied
with the 15 July 2025 Mac distribution, section 4.1. See the [official
COLONY software and
documentation](https://www.zsl.org/about-zsl/resources/software/colony).

### Verified conversion problems

- **Known allele frequencies are incomplete.** `known.allele.freq = 1`
  writes the flag, but no allele counts, allele labels or frequency
  records. COLONY requires these records immediately after the flag.
- **Nonzero sibship priors lack required values.** The documented
  numeric `sibship.prior = 1`, `2` or `3` lacks the two mean sibship
  sizes; `4` lacks the effective-size and sex-ratio inputs. Passing the
  documented indicator alone produces an incomplete prior record.
- **Known and excluded relationship counts lack supporting records.**
  Nonzero known-sibship or exclusion counts can be written, but the
  writer has no corresponding inputs/output blocks for family
  memberships or excluded pairs. A positive known-parent count likewise
  needs dyad records. Counts without those records are not usable
  pedigree constraints.
- **Partial role metadata are overwritten.** If any one of `offspring`,
  `mother` or `father` is absent, all three columns are reset and every
  sample becomes offspring. A warning is printed, but existing roles are
  discarded.
- **Role whitespace is not consistently handled.** `parental.ids()`
  lowercases strings but does not actually trim them. It accepts
  `"yes "` and `" yes"`, but not `" yes "`; a synthetic test omitted the
  latter sample.

Synthetic calls using an actual `genlight` object reproduced the
incomplete frequency/prior/known-sibship output and the whitespace
omission. Only the dartR console/path/datatype helper functions were
substituted for the isolated writer test; the genotype conversion, role
selection and file-writing code were unchanged. The incomplete file was
accompanied by a successful-export message. These were format checks,
not end-to-end COLONY inference runs.

### What worked, and why retain COLONY

- The tested diploid biallelic dosage conversion preserved `0`, `1`, `2`
  and missing calls as `1 1`, `1 2`, `2 2` and `0 0`, respectively.
- COLONY’s `mk@`, `0@` and scalar-error `x@` shorthand is valid; its use
  is not a bug. The problems above are conditional on particular options
  or metadata, not proof that every default export fails.
- COLONY supports joint sibship and parentage reconstruction, including
  candidate parents and mating-system assumptions (Jones & Wang, 2010;
  Wang, 2012). This remains a useful complementary analysis, not
  something made redundant solely by the availability of another kinship
  program.

The legacy genometranslator writer also had a serious
settings-forwarding bug: it accepted analysis arguments but called its
helper with only data and a filename. Its replacement uses validated
diploid GDS calls, explicit optional sample roles, reproducible locus
sampling, complete empirical-frequency blocks, and sample/locus/allele
mapping files. Unsupported pedigree constraints are not exposed. This
does not certify COLONY’s engine, nor imply that any writer can repair
inadequate genotyping, population structure or linked-marker sampling.

## dartR.base: coordinate and annotation fidelity

Updated for the CRAN release of **dartR.base 1.3.0** (18 November 2026).
`gl.read.vcf()` can keep selected sequencing evidence in the R object.
`gl2vcf()` creates a new VCF from hard genotype calls through PLINK 1.9.
[dartR.base release
notes](https://cran.r-project.org/web/packages/dartR.base/news/news.html)

### What the VCF reader and writer retain

| VCF information | `gl.read.vcf(parser = "vcfR")`, default | `gl.read.vcf(parser = "cpp")` | `gl2vcf()` output |
|:---|:---|:---|:---|
| Sample and variant IDs, coordinates, REF and ALT | Retained for imported records. Missing variant IDs can be generated from chromosome and position | Retained for imported SNPs | Marker IDs and positions come from the object. Alleles come from `loc.all`. PLINK can normalize chromosome labels and builds sample IDs from population and individual IDs |
| `GT` and phase | GT is stored as ALT allele dosage. Phase is discarded | Diploid GT is stored as ALT allele dosage. Phase is discarded | Unphased `GT` calls for supported diploid biallelic SNPs |
| `QUAL`, `FILTER`, and INFO | Stored as locus metrics. INFO keys are matched by name, subject to the caveat below | Same locus-metric parser | New PLINK header, missing `QUAL` and `FILTER`, and PLINK’s provisional-reference flag `PR`. Source annotations are omitted |
| Sample `DP` | Mean over called genotypes with recorded depth, in `loc.metrics$rdepth` | No sample depth summary | Omitted |
| `AD` or `BSDP` | With `read.counts = TRUE`, REF and ALT count matrices from `AD`, with a `BSDP` fallback for compatible SNPs | Omitted | Omitted |
| `PL` or `GL` | In genotype mode with `likelihoods = TRUE`, three normalized Phred-scale matrices for `0/0`, `0/1`, and `1/1`, using `PL` or converting `GL` | Omitted | Omitted |
| Other FORMAT fields, such as `GQ`, `FT`, and `PS` | Omitted | Omitted | Omitted |
| Variant types | Includes biallelic indels as well as biallelic SNPs | Diploid biallelic single-base SNPs | SNP export using single-character allele labels |

Both evidence switches default to `FALSE`. The optional matrices are in
`x@other$geno.metrics`. The reader can retain informative likelihoods
for a missing GT call. Likelihood triplets with no information, such as
`0,0,0`, become missing in the likelihood matrices. Site-level
`INFO/DP`, when parsed, is separate from the mean computed from sample
`FORMAT/DP`. INFO values are stored in a locus table. Their original VCF
header definitions and types are discarded. [VCF reader
source](https://github.com/cran/dartR.base/blob/1.3.0/R/gl.read.vcf.r) ·
[Depth and likelihood
source](https://github.com/cran/dartR.base/blob/1.3.0/R/utils.vcf.depth.r)

The default parser reads the VCF into memory before any conversion to
file-backed genotypes. The C++ route uses tidypopgen to read genotype
data in blocks and can retain a file-backed genotype matrix with
`fbm = TRUE`. The optional `vcfR` evidence matrices are held in memory.
[C++ parser
source](https://github.com/cran/dartR.base/blob/1.3.0/R/utils.vcf.cpp.r)

``` r

calls <- dartR.base::gl.read.vcf(
  "study.vcf.gz", read.counts = TRUE, likelihoods = TRUE
)
names(calls@other$geno.metrics)
```

In a two-SNP round trip with dartR.base 1.3.0 and PLINK 1.9.2, positions
100 and 200 and both REF/ALT pairs were retained, including at a SNP
fixed for ALT. The exported chromosome changed from `chr1` to `1`,
sample `b` became `pop1_b`, and its phased `1|0` call became `0/1`.
PLINK wrote `GT` as the only FORMAT field and replaced the original site
annotations with missing `QUAL` and `FILTER` and a `PR` flag. The two
parsers agreed on the SNP dosages. The separate indel in the test input
was imported by `vcfR` and skipped by the C++ parser.

### Earlier audit findings revisited

- **INFO order.** The September snapshot assigned values by position. In
  1.3.0, the records `DP=10;AC=1` and `AC=2;DP=20` give the expected DP
  values of 10 and 20. A separate limitation remains in both parsers. If
  the first record’s `QUAL` or `INFO` is missing, the shared parser
  drops INFO annotations from the whole import. [Shared INFO
  parser](https://github.com/cran/dartR.base/blob/1.3.0/R/utils.vcf.cpp.r)
- **VCF positions and alleles.** `gl2vcf()` uses explicitly named
  `snp.pos` and `snp.chr` fields first, then the corresponding slots.
  Valid positions below 1,000 are retained. The two PLINK passes set ALT
  and REF from `loc.all`, including at SNPs fixed for ALT in the
  exported sample. [VCF writer
  source](https://github.com/cran/dartR.base/blob/1.3.0/R/gl2vcf.r)
- **GDS sorting.** `gl2gds()` now applies the same sort order to
  markers, coordinates, alleles, and genotype columns. It writes the
  SNPRelate schema. Supply named coordinate metrics for mapped output
  and check their types. A factor-typed position field can be exported
  as factor codes. [GDS writer
  source](https://github.com/cran/dartR.base/blob/1.3.0/R/gl2gds.r)
- **PLINK sex codes.** `gl2plink()` now converts scalar labels,
  including the default `unknown`, to the numeric sex codes used by
  PLINK. [PLINK writer
  source](https://github.com/cran/dartR.base/blob/1.3.0/R/gl2plink.r)

Before reusing an exported VCF, check IDs and chromosomes against the
input. For example, PLINK’s VCF recode joins the family and individual
IDs with an underscore. When the downstream workflow needs the source
phase, read counts, likelihoods, or annotations, retain the original VCF
and use an export path that carries those fields. [PLINK VCF recode
documentation](https://www.cog-genomics.org/plink/1.9/data#recode)

### MAC filtering after VCF or DArT import

In dartR.base 1.3.0, the global filter
`gl.filter.maf(threshold = 3, by.pop = FALSE)` turns the count-style
threshold into a frequency. With 100 diploid samples, that cutoff is
$`3/(2 \times 100) = 1.5\%`$. It then compares the minor allele
frequency (MAF) among the genotype calls at each SNP to that fixed
cutoff. Identical samples and genotype calls give the same decision
after importing a VCF, a one-row DArT SNP report, or a two-row DArT SNP
report. [dartR filter
source](https://github.com/cran/dartR.base/blob/1.3.0/R/gl.filter.maf.r#L115-L209)

| Called samples out of 100 | REF copies | ALT copies | Observed MAC | MAF among calls | dartR `threshold = 3` | Observed MAC cutoff of 3 |
|---:|---:|---:|---:|---:|:---|:---|
| 100 | 197 | 3 | 3 | 1.500% | Keep | Keep |
| 100 | 198 | 2 | 2 | 1.000% | Drop | Drop |
| 67 | 132 | 2 | 2 | 1.493% | Drop | Drop |
| 66 | 2 | 130 | 2 | 1.515% | **Keep** | **Drop** |

At the last SNP, REF is the minor allele. Two copies among 132 called
chromosomes exceed the 1.5% frequency cutoff. An observed minor allele
count (MAC) cutoff of 3 drops that SNP. `radr::filter_mac_vcf()` counts
allele copies from sample `GT` in the VCF. After sample removal or
genotype masking, `radr::filter_ma(ma.stats = "mac")` recalculates the
count on the active GDS panel. [Detailed MAC comparison in the radr
vignette](https://thierrygosselin.github.io/radr/articles/dartr-genometranslator-radr-comparison.html#count-thresholds-when-call-rates-vary)

## dartR.popgen: OutFLANK wrapper

The September review used dartR.popgen 1.2.2. In CRAN **1.3.0** (18
November 2026), `gl.outflank()` passes one dosage column per SNP to the
embedded OutFLANK code and uses the dosage object’s marker IDs directly.
It retains input locus order and represents all-missing loci with rows
of missing statistics. The earlier wrapper used both allele columns
during fitting, then deduplicated results using names truncated at the
first period. [Release
notes](https://cran.r-project.org/web/packages/dartR.popgen/news/news.html)
· [Version 1.3.0
wrapper](https://github.com/cran/dartR.popgen/blob/1.3.0/R/gl.outflank.r)

### Reproduced calculation problems

- **Equal population frequencies:** the embedded diploid helper returns
  a scalar zero when among-population allele-frequency variance is zero.
  Its caller recycles that zero across all eight statistics, including
  He and mean allele frequency. Equal frequencies do not imply
  monomorphism.
- **Insufficient population data:** when missing-call removal leaves
  called genotypes in only one population, the helper errors rather than
  identifying the locus as unestimable.
- **Numerical overflow:** the embedded likelihood multiplies a
  probability by `gamma(df/2)`. The tested example at 400 degrees of
  freedom produces a nonfinite likelihood. This concerns fitting, not
  file conversion.

These three cases still reproduce with the 1.3.0 versions of the
embedded `utils.outflank.diploids.r` and `utils.outflank.likelihood.r`
helpers. They were exercised in isolation from the full fitting
workflow.

``` r

# Two populations, each with two individuals of each genotype.
WC_FST_Diploids_2Alleles(matrix(2, nrow = 2, ncol = 3))
# Reviewed source: scalar 0. Expected He and mean frequency are both 0.5.

getFSTs_diploids(rep(c("A", "B"), each = 3), c(0, 1, 2, 9, 9, 9))
# Reviewed source: error; only population A has called genotypes.

negLLdfFstTrim(.1, 400, .1, .05, .2)
# Reviewed source: nonfinite result from the gamma calculation.
```

### Interpreting the wrapper output

The returned `index` is `!OutlierFlag`. Inspect `LocusName`, the outlier
flag, and missing statistics together before using results to subset
loci. Use the named parameters documented by the wrapper to set
thresholds for the embedded scan. The wrapper accepts `...` but omits it
from that call.

### What write_outflank does—and does not—address

[`genometranslator::write_outflank()`](https://thierrygosselin.github.io/genometranslator/reference/write_outflank.md)
exports one row per selected locus, preserves and validates marker IDs,
matches population metadata by sample ID, and checks the called sample
count in every selected population. It retains valid equal-frequency
statistics and audits explicitly requested exclusions. Its method is
WC84 theta plus OutFLANK’s corresponding uncorrected components (Weir &
Cockerham, 1984; Whitlock & Lotterhos, 2015).

The exported statistics are inputs to downstream fitting. Assess the
fitted null model and the study design before interpreting outliers as
evidence of selection. [Version 1.3.0 diploid
helpers](https://github.com/cran/dartR.popgen/blob/1.3.0/R/utils.outflank.diploids.r)
· [Version 1.3.0 likelihood
source](https://github.com/cran/dartR.popgen/blob/1.3.0/R/utils.outflank.likelihood.r)

## Recommendation

Prefer a tested VCF/GDS workflow when retaining genomic coordinates and
genotype annotations matters. For PGDSpider, validate the exact
input/output route and settings, especially any VCF reader path. For
Genepop, PED, and other legacy formats, information such as likelihoods
may be unrepresentable regardless of the converter. Keep the original
VCF as the source of record.

## References

Weir, B. S., & Cockerham, C. C. (1984). Estimating F-statistics for the
analysis of population structure. *Evolution*, 38, 1358–1370.
<https://doi.org/10.1111/j.1558-5646.1984.tb05657.x>.

Whitlock, M. C., & Lotterhos, K. E. (2015). Reliable detection of loci
responsible for local adaptation: inference of a null model through
trimming the distribution of FST. *The American Naturalist*, 186(S1),
S24–S36. <https://doi.org/10.1086/682949>.

Jones, O. R., & Wang, J. (2010). COLONY: a program for parentage and
sibship inference from multilocus genotype data. *Molecular Ecology
Resources*, 10, 551–555.
<https://doi.org/10.1111/j.1755-0998.2009.02787.x>.

Wang, J. (2012). Computationally efficient sibship and parentage
assignment from multilocus marker data. *Genetics*, 191, 183–194.
<https://doi.org/10.1534/genetics.111.138149>.

Stanley, R., with contributions from Bradbury, I., Wringe, B., Jeffery,
N., and Lehnert, S. *genepopedit: Simple and flexible manipulation of
genomic data*. R package, inspected version 1.0.0.6.
<https://github.com/rystanley/genepopedit>. Source inspected 4 September
2026.

Lischer, H. E. L., & Excoffier, L. (2012). PGDSpider: an automated data
conversion tool for connecting population genetics and genomics
programs. *Bioinformatics*, 28, 298–299.
<https://doi.org/10.1093/bioinformatics/btr642>.

Danecek, P., et al. (2011). The variant call format and VCFtools.
*Bioinformatics*, 27, 2156–2158.
<https://doi.org/10.1093/bioinformatics/btr330>.

Zheng, X., et al. (2017). SeqArray—a storage-efficient high-performance
data format for WGS variant calls. *Bioinformatics*, 33, 2251–2257.
<https://doi.org/10.1093/bioinformatics/btx145>.

# Package index

## Core workflow

Read, inspect, and translate genomic data.

- [`read_genome()`](https://thierrygosselin.github.io/genometranslator/reference/read_genome.md)
  : Read genomic data
- [`write_genome()`](https://thierrygosselin.github.io/genometranslator/reference/write_genome.md)
  : Write genomic data
- [`genome_translator()`](https://thierrygosselin.github.io/genometranslator/reference/genome_translator.md)
  : Translate genomic data between formats
- [`tidy_genome()`](https://thierrygosselin.github.io/genometranslator/reference/tidy_genome.md)
  : Convert a GDS genome to a tidy table
- [`genome_info()`](https://thierrygosselin.github.io/genometranslator/reference/genome_info.md)
  : Summarise genomic data dimensions
- [`genometranslator_dependencies()`](https://thierrygosselin.github.io/genometranslator/reference/genometranslator_dependencies.md)
  : Check genometranslator dependencies

## Sample metadata and strata

Prepare, validate, summarize, and modify sample groupings.

- [`read_strata()`](https://thierrygosselin.github.io/genometranslator/reference/read_strata.md)
  : Read and prepare strata
- [`summary_strata()`](https://thierrygosselin.github.io/genometranslator/reference/summary_strata.md)
  : Summary of strata
- [`update_gds_strata()`](https://thierrygosselin.github.io/genometranslator/reference/update_gds_strata.md)
  : Join sample metadata with genomic data
- [`change_pop_names()`](https://thierrygosselin.github.io/genometranslator/reference/change_pop_names.md)
  : Transform into a factor the STRATA column, change names and reorder
  the levels
- [`clean_ind_names()`](https://thierrygosselin.github.io/genometranslator/reference/clean_ind_names.md)
  : Clean individual's names for genomic workflows
- [`clean_pop_names()`](https://thierrygosselin.github.io/genometranslator/reference/clean_pop_names.md)
  : Clean population's names for genomic workflows
- [`check_pop_levels()`](https://thierrygosselin.github.io/genometranslator/reference/check_pop_levels.md)
  : Check the use of pop.levels, pop.labels and pop.select arguments.
- [`vcf_strata()`](https://thierrygosselin.github.io/genometranslator/reference/vcf_strata.md)
  : Join stratification metadata to a VCF (population-aware VCF)

## Read genomic data

Format-specific readers offering additional control.

- [`read_dart()`](https://thierrygosselin.github.io/genometranslator/reference/read_dart.md)
  : Read DArT
- [`read_fstat()`](https://thierrygosselin.github.io/genometranslator/reference/read_fstat.md)
  : Read an FSTAT file
- [`read_genepop()`](https://thierrygosselin.github.io/genometranslator/reference/read_genepop.md)
  : Read a Genepop file
- [`read_genind()`](https://thierrygosselin.github.io/genometranslator/reference/read_genind.md)
  : Read a genind object
- [`read_genlight()`](https://thierrygosselin.github.io/genometranslator/reference/read_genlight.md)
  : Read a genlight object
- [`read_gtypes()`](https://thierrygosselin.github.io/genometranslator/reference/read_gtypes.md)
  : Read a gtypes object
- [`read_plink()`](https://thierrygosselin.github.io/genometranslator/reference/read_plink.md)
  : Read PLINK
- [`read_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcf.md)
  : Read a VCF file
- [`read_vcz()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcz.md)
  [`read_zarr()`](https://thierrygosselin.github.io/genometranslator/reference/read_vcz.md)
  : Read a VCF Zarr store

## Write genomic data

Export genomic data, including VCF Zarr, without silently filtering
samples or markers.

- [`write_arlequin()`](https://thierrygosselin.github.io/genometranslator/reference/write_arlequin.md)
  : Write an Arlequin file
- [`write_bayescan()`](https://thierrygosselin.github.io/genometranslator/reference/write_bayescan.md)
  : Write BayeScan
- [`write_betadiv()`](https://thierrygosselin.github.io/genometranslator/reference/write_betadiv.md)
  : Write a betadiv file
- [`write_colony()`](https://thierrygosselin.github.io/genometranslator/reference/write_colony.md)
  : Write COLONY
- [`write_dadi()`](https://thierrygosselin.github.io/genometranslator/reference/write_dadi.md)
  : Write a dadi spectrum
- [`write_fastsimcoal()`](https://thierrygosselin.github.io/genometranslator/reference/write_fastsimcoal.md)
  : Write a fastsimcoal SFS
- [`write_gds()`](https://thierrygosselin.github.io/genometranslator/reference/write_gds.md)
  : Write a GDS file
- [`write_genepop()`](https://thierrygosselin.github.io/genometranslator/reference/write_genepop.md)
  : Write a Genepop file
- [`write_genind()`](https://thierrygosselin.github.io/genometranslator/reference/write_genind.md)
  : Write genind
- [`write_genlight()`](https://thierrygosselin.github.io/genometranslator/reference/write_genlight.md)
  : Write genlight
- [`write_genome()`](https://thierrygosselin.github.io/genometranslator/reference/write_genome.md)
  : Write genomic data
- [`write_gsi_sim()`](https://thierrygosselin.github.io/genometranslator/reference/write_gsi_sim.md)
  : Write gsi_sim
- [`write_gtypes()`](https://thierrygosselin.github.io/genometranslator/reference/write_gtypes.md)
  : Write gtypes
- [`write_hapmap()`](https://thierrygosselin.github.io/genometranslator/reference/write_hapmap.md)
  : Write HapMap
- [`write_hierfstat()`](https://thierrygosselin.github.io/genometranslator/reference/write_hierfstat.md)
  : Write FSTAT
- [`write_hzar()`](https://thierrygosselin.github.io/genometranslator/reference/write_hzar.md)
  : Write HZAR
- [`write_kinference()`](https://thierrygosselin.github.io/genometranslator/reference/write_kinference.md)
  : Write kinference
- [`write_ldna()`](https://thierrygosselin.github.io/genometranslator/reference/write_ldna.md)
  : Write LDna
- [`write_lepmap3()`](https://thierrygosselin.github.io/genometranslator/reference/write_lepmap3.md)
  : Write Lep-MAP3
- [`write_outflank()`](https://thierrygosselin.github.io/genometranslator/reference/write_outflank.md)
  : Write OutFLANK
- [`write_pcadapt()`](https://thierrygosselin.github.io/genometranslator/reference/write_pcadapt.md)
  : Write pcadapt
- [`write_plink()`](https://thierrygosselin.github.io/genometranslator/reference/write_plink.md)
  : Write PLINK
- [`write_rubias()`](https://thierrygosselin.github.io/genometranslator/reference/write_rubias.md)
  : Write rubias
- [`write_snprelate()`](https://thierrygosselin.github.io/genometranslator/reference/write_snprelate.md)
  : Write SNPRelate
- [`write_stockr()`](https://thierrygosselin.github.io/genometranslator/reference/write_stockr.md)
  : Write stockR
- [`write_structure()`](https://thierrygosselin.github.io/genometranslator/reference/write_structure.md)
  : Write STRUCTURE
- [`write_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/write_vcf.md)
  : Write VCF or BCF
- [`write_zarr()`](https://thierrygosselin.github.io/genometranslator/reference/write_zarr.md)
  : Write VCF Zarr

## Detect formats and encoding

- [`detect_genomic_format()`](https://thierrygosselin.github.io/genometranslator/reference/detect_genomic_format.md)
  : Used internally in radiator to detect the file format
- [`detect_dart_format()`](https://thierrygosselin.github.io/genometranslator/reference/detect_dart_format.md)
  : detect_dart_format
- [`detect_gt()`](https://thierrygosselin.github.io/genometranslator/reference/detect_gt.md)
  : detect_gt
- [`detect_biallelic_markers()`](https://thierrygosselin.github.io/genometranslator/reference/detect_biallelic_markers.md)
  : Detect biallelic data
- [`detect_indexing()`](https://thierrygosselin.github.io/genometranslator/reference/indexing_vcf.md)
  [`indexing_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/indexing_vcf.md)
  : Check and ensure that a VCF is bgzipped and indexed

## Work with GDS

- [`genome_gds()`](https://thierrygosselin.github.io/genometranslator/reference/genome_gds.md)
  : Genome GDS constructor
- [`genome_gds_skeleton()`](https://thierrygosselin.github.io/genometranslator/reference/genome_gds_skeleton.md)
  : genome_gds_skeleton
- [`summary_gds()`](https://thierrygosselin.github.io/genometranslator/reference/summary_gds.md)
  : summary_gds
- [`update_genome_gds()`](https://thierrygosselin.github.io/genometranslator/reference/update_genome_gds.md)
  : update_genome_gds
- [`upgrade_genome_gds()`](https://thierrygosselin.github.io/genometranslator/reference/upgrade_genome_gds.md)
  : Upgrade a legacy GDS file
- [`sync_gds()`](https://thierrygosselin.github.io/genometranslator/reference/sync_gds.md)
  : sync_gds
- [`tidy2gds()`](https://thierrygosselin.github.io/genometranslator/reference/tidy2gds.md)
  : tidy2gds
- [`parse_gds_metadata()`](https://thierrygosselin.github.io/genometranslator/reference/parse_gds_metadata.md)
  : parse_gds_metadata
- [`genome_parameters()`](https://thierrygosselin.github.io/genometranslator/reference/genome_parameters.md)
  : Track changes to genomic data
- [`list_filters()`](https://thierrygosselin.github.io/genometranslator/reference/list_filters.md)
  : List current active filters in a genometranslator GDS object
- [`import_filter_history()`](https://thierrygosselin.github.io/genometranslator/reference/import_filter_history.md)
  : Import legacy filter-parameter files into a GDS
- [`reset_filters()`](https://thierrygosselin.github.io/genometranslator/reference/reset_filters.md)
  : Reset filters (individuals and markers) in radiator GDS object.

## DArT utilities

- [`extract_dart_target_id()`](https://thierrygosselin.github.io/genometranslator/reference/extract_dart_target_id.md)
  :

  Extract [DArT](http://www.diversityarrays.com) TARGET_ID

- [`extract_dart_markers_metadata()`](https://thierrygosselin.github.io/genometranslator/reference/extract_dart_markers_metadata.md)
  : extract_dart_markers_metadata

- [`tidy_dart_metadata()`](https://thierrygosselin.github.io/genometranslator/reference/tidy_dart_metadata.md)
  :

  Import and tidy [DArT](http://www.diversityarrays.com) metadata.

## VCF and bcftools utilities

- [`bcftools_require()`](https://thierrygosselin.github.io/genometranslator/reference/bcftools_require.md)
  : Check that bcftools is available
- [`bcftools_exec()`](https://thierrygosselin.github.io/genometranslator/reference/bcftools_exec.md)
  : Run a bcftools command and log stderr
- [`detect_indexing()`](https://thierrygosselin.github.io/genometranslator/reference/indexing_vcf.md)
  [`indexing_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/indexing_vcf.md)
  : Check and ensure that a VCF is bgzipped and indexed
- [`check_header_source_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/check_header_source_vcf.md)
  : Check a VCF header and detect its source (caller)
- [`extract_individuals_vcf()`](https://thierrygosselin.github.io/genometranslator/reference/extract_individuals_vcf.md)
  : Extract individuals from vcf file

## Genotype and marker utilities

- [`extract_genotypes_metadata()`](https://thierrygosselin.github.io/genometranslator/reference/extract_genotypes_metadata.md)
  : extract_genotypes_metadata
- [`extract_individuals_metadata()`](https://thierrygosselin.github.io/genometranslator/reference/extract_individuals_metadata.md)
  : extract_individuals_metadata
- [`extract_markers_metadata()`](https://thierrygosselin.github.io/genometranslator/reference/extract_markers_metadata.md)
  : extract_markers_metadata

## Whitelists and blacklists

Import lists used to retain or exclude samples and markers.

- [`read_blacklist_id()`](https://thierrygosselin.github.io/genometranslator/reference/read_blacklist_id.md)
  : Read an individual blacklist
- [`read_whitelist()`](https://thierrygosselin.github.io/genometranslator/reference/read_whitelist.md)
  : Read a marker whitelist

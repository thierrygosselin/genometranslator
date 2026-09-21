# Read VCF with SeqArray ------------------------------------------------------
#' @title Read a VCF file
#' @section Dependencies:
#' Required package dependencies are declared in DESCRIPTION and installed
#' with genometranslator. Run `genometranslator_dependencies()` to inspect
#' core packages, optional packages, and external executables.
#'
#' VCF import uses the declared Bioconductor packages \pkg{SeqArray},
#' \pkg{gdsfmt}, and \pkg{Rsamtools}. VCF preparation and indexing may also
#' require the optional \command{bcftools} executable. See the installation
#' section of the package README and check visibility with
#' \code{Sys.which("bcftools")}.
#'
#' @name read_vcf
#' @rdname read_vcf
#' @export
#' @description
#' Read a VCF file and convert it to a
#' \href{https://github.com/zhengxwen/SeqArray}{SeqArray} GDS object
#' (\code{SeqVarGDSClass}; Zheng et al. 2017), with a
#' \code{/metadata} node containing genome-specific metadata.
#'
#' The function has an "advanced" mode (via \code{...}) that allows several
#' VCF-specific clean-ups.
#'
#' For users who want a fast and robust VCF-to-GDS import.
#' @section Conversion safeguards:
#' Sample-bearing records must contain a leading GT field. Valid VCF records
#' without GT are rejected before import: this genotype-GDS route cannot safely
#' represent them. Retain the original file; add explicitly missing GT calls in
#' a separate copy only with known sample ploidy, or call genotypes upstream.
#' Chromosome names retain their prefixes and valid FORMAT cardinalities are
#' preserved. Reimport affected older GDS files from the original VCF.
#'
#'
#' @param data (character)
#' Path to a VCF file (optionally bgzipped, \code{*.vcf} or \code{*.vcf.gz}).
#' Markers can be biallelic SNPs or haplotypes.
#' @section Future work:
#' TODO: add explicit support for blocked gVCF. This is not currently supported
#' by this interface. Planned work includes caller-specific block handling,
#' preservation of block boundaries and depth/quality summaries, and
#' block-aware counting of eligible invariant bases for SFS export.
#' Missing or uncovered positions must not be treated as reference calls.
#' Expanding blocks cannot restore original per-base quality measurements.
#'
#' @param all.sites NULL (default) detects invariant records automatically.
#' TRUE declares a site-level variant-and-invariant VCF; FALSE rejects
#' invariant records. This does not assert that every genomic base is callable.
#' Invariant records and missing genotypes are retained. The GDS stores
#' `vcf.site.content` metadata and a `SITE_TYPE` marker column. Counts describe
#' imported records, before optional filtering. ALT-bearing records can still
#' be monomorphic after sample selection. Existing caller provenance is unchanged.
#' gVCF reference blocks must be converted to site-level VCF first.
#' All-sites input requires `filter.haplotype.format = FALSE`. For SFS work,
#' do not subsequently remove invariant sites or filter by MAF/MAC.
#'
#' @param strata (optional)
#' Strata definition, passed to \code{\link{read_strata}}.
#' Can be a path to a strata file or an object.
#' Default: \code{strata = NULL}.
#'
#' @param filename (optional, character)
#' Base name of the GDS file to generate. genometranslator will append
#' \code{.gds} to the filename. If the chosen filename already exists
#' in \code{path.folder}, a timestamped default name is used instead.
#' Default: \code{filename = NULL}.
#'
#' @param vcf.stats (logical, optional)
#' Generate basic statistics for individuals and markers (missingness, coverage,
#' etc.) and write them to disk.
#' Computational cost can be high for very large unfiltered VCF
#' Default: \code{vcf.stats = FALSE}.
#'
#' @param parallel.core (integer, optional)
#' Approximate number of cores to use where parallelism is supported
#' (e.g. \code{SeqArray::seqApply}, some filter helpers).
#' Default: \code{parallel.core = parallel::detectCores() - 1}.
#'
#' @param verbose (logical, optional)
#' When \code{TRUE}, the function prints progress messages and a summary.
#' Default: \code{verbose = TRUE}.
#'
#'
#' @details
#' Typical performance (rough order of magnitude):
#' \itemize{
#'   \item a 35 GB VCF with ~4M SNPs: \eqn{\sim}7 minutes with 8 CPU;
#'   \item a 21 GB VCF with ~2M SNPs: \eqn{\sim}4 minutes with 8 CPU.
#' }
#'
#' The resulting GDS file can be reopened almost instantly in a later R session
#' with \code{genometranslator::read_genome()}. So it's worth waiting.
#'
#' Sample, population, and marker identifiers that change during import are
#' written to
#' \code{genometranslator_dictionary_synonyms_YYYYMMDD@@HHMM.tsv}. The long-form
#' dictionary records the entity, source format, original identifier,
#' standardized identifier, and reason. Unchanged identifiers are omitted.
#'
#' @section Provenance and structural variants:
#' The GDS records a VCF provenance table containing the original file path,
#' size, modification time, MD5 checksum, import time, inferred caller, exact
#' `##source` value, imported INFO and FORMAT fields, and available reference,
#' contig, command, and version header lines. This information helps distinguish
#' biological regional signals from caller, mapper, reference-build, batch, or
#' processing effects.
#'
#' Common structural-variant INFO fields, including `SVTYPE`, `END`, `SVLEN`,
#' `CIPOS`, `CIEND`, `MATEID`, and `EVENT`, are retained when present. Their
#' presence does not make a biallelic dosage an adequate representation of a
#' structural variant. Structural variants and candidate inversion-associated
#' haploblocks should be annotated and interpreted explicitly. A local genomic
#' signal should be called a candidate or putative inversion only until physical
#' breakpoint, mapping, assembly, linkage, or cytogenetic evidence supports it.
#'
#'
#' @section VCF file format behaviour:
#'
#' \strong{PLINK:}
#' \itemize{
#'   \item \code{LOCUS} is filled with an integer based on \code{CHROM}
#'   (\code{as.integer(factor(x = CHROM))});
#'   \item \code{COL} is set to \code{1L} (no within-read position available).
#' }
#'
#' \strong{ipyrad:}
#' \itemize{
#'   \item the pattern \code{"locus_"} is stripped from \code{CHROM};
#'   \item \code{COL} is set to \code{POS}.
#' }
#'
#' \strong{GATK / platypus / FreeBayes / samtools:}
#' \itemize{
#'   \item if the VCF \code{ID} column is \code{.}, it is replaced with
#'   the position (\code{POS});
#'   \item short-read locus identity is assumed to be encoded in
#'   \code{CHROM} + \code{POS}.
#' }
#'
#' \strong{Stacks:}
#' \itemize{
#'   \item \emph{de novo}: \code{CHROM} is typically "1";
#'     \code{LOCUS} corresponds to "CHROM" in the Stacks VCF;
#'     \code{COL} is \code{POS - 1};
#'   \item \emph{reference}: \code{ID} is split into \code{LOCUS}, \code{COL},
#'     \code{STRANDS}.
#' }
#'
#' \strong{DArT VCFs:}
#' \itemize{
#'   \item \code{CHROM == "."} is replaced by \code{"denovo"};
#'   \item missing \code{POS} (\code{NA}) are set to \code{50};
#'   \item \code{COL} is extracted from \code{LOCUS} (read position);
#'   \item \code{LOCUS} is the first group of digits, then joined with \code{POS}
#'     using \code{"_"}, and \code{POS} is replaced by \code{COL}.
#' }
#'
#' @section Advanced mode (\code{...}):
#'
#' The \code{...} provides import and output controls that are intentionally
#' kept outside the basic interface:
#' \itemize{
#'   \item \code{blacklist.id}, \code{pop.select}, \code{pop.levels}, \code{pop.labels};
#'   \item \code{filter.strands} - handle duplicate SNPs on opposite strands;
#'   \item \code{markers.info}, \code{vcf.metadata};
#'   \item \code{path.folder}, \code{random.seed}, \code{subsample.markers.stats};
#'   \item \code{filter.haplotype.format}, \code{parameters}, \code{internal}.
#' }
#'
#' @return
#' A \code{SeqVarGDSClass} object (GDS) with a \code{/metadata} node
#' containing per-marker and per-individual metadata and a record of all
#' filters applied. The identifier_dictionary and identifier_dictionary_file
#' attributes point to the identifier audit produced during this import.
#'
#' @seealso
#' \code{\link{tidy_genome}},
#' \code{\link{read_genome}}
#'
#' @references
#' Zheng X, Gogarten S, Lawrence M, Stilp A, Conomos M, Weir BS, Laurie C,
#' Levine D (2017). SeqArray -- A storage-efficient high-performance data
#' format for WGS variant calls. *Bioinformatics*.
#'
#' Danecek P, Auton A, Abecasis G et al. (2011) The variant call format and
#' VCFtools. *Bioinformatics* 27:2156-2158.
#'
#' @author Thierry Gosselin \email{thierrygosselin@@icloud.com}
#'
#' @examples
#' \dontrun{
#' # Simple import, no strata, defaults:
#' gds <- genometranslator::read_vcf(data = "populations.snps.vcf")
#'
#' # With strata and a few filters:
#' gds <- genometranslator::read_vcf(
#'   data                      = "populations.snps.vcf",
#'   strata                    = "strata_salamander.tsv",
#'   path.folder               = "salamander",
#'   filter.strands             = "blacklist",
#'   verbose                    = TRUE
#' )
#'
#' # Later, in a new R session, reopen the GDS:
#' gds <- genometranslator::read_genome(data = "radiator_20200911@0748.gds")
#' }
#'

read_vcf <- function(
    data,
    strata        = NULL,
    filename      = NULL,
    vcf.stats     = FALSE,
    parallel.core = parallel::detectCores() - 1,
    verbose       = TRUE,
    all.sites     = NULL,
    ...
) {

  if (is.character(data) && length(data) == 1L &&
      grepl("\\.(?:vcz|zarr)$", data, ignore.case = TRUE)) {
    rlang::abort("VCF Zarr input must be read with `read_vcz()` or `read_genome()`.")
  }

  if (!is.null(all.sites) &&
      (!is.logical(all.sites) || length(all.sites) != 1L || is.na(all.sites))) {
    stop("all.sites must be NULL, TRUE or FALSE.")
  }

  # Common startup -------------------------------------------------------------
  .start <- tgbase::startup(
    package = "genometranslator",
    f.name = "read_vcf",
    verbose = verbose
  )
  file.date <- .start$file.date
  on.exit(tgbase::teardown(.start), add = TRUE)
  res <- list()

  # Required package ----------------------------------------------------------
  suppressMessages(
    tgbase::check_package(package = "SeqArray", cran = FALSE, bioc = TRUE)
  )

  # Checking for missing arguments --------------------------------------------
  if (missing(data)) {
    rlang::abort("vcf file missing")
  }
  .validate_vcf_gt_records(data)

  # Function call and dotslist ------------------------------------------------
  rad.dots <- genometranslator_dots(
    func.name = as.list(sys.call())[[1]],
    fd        = rlang::fn_fmls_names(),
    args.list = as.list(environment()),
    dotslist  = rlang::dots_list(
      ...,
      .homonyms     = "error",
      .check_assign = TRUE
    ),
    keepers    = dots_keepers_read_vcf(),
    deprecated = dots_deprecated_read_vcf(),
    env        = environment(),
    assign     = TRUE,
    verbose    = FALSE
  )

  # Normalise optional ... arguments: create as NULL if missing
  dots.optional <- c(
    "blacklist.id",
    "pop.select",
    "pop.levels",
    "pop.labels",
    "filter.strands",
    "markers.info",
    "vcf.metadata",
    "path.folder",
    "random.seed",
    "subsample.markers.stats",
    "parameters",
    "filter.haplotype.format",
    "internal"
  )

  ## capture the environment we want to populate
  target_env <- environment()

  missing_vars <- !vapply(
    dots.optional,
    exists,
    logical(1),
    envir    = target_env,
    inherits = FALSE
  )

  purrr::walk(
    dots.optional[missing_vars],
    ~ assign(.x, NULL, envir = target_env)
  )

  # path.folder: default to getwd() if still NULL
  if (is.null(path.folder)) {
    path.folder <- getwd()
  }

  # filter.strands
  if (!is.null(filter.strands)) {
    filter.strands <- match.arg(
      filter.strands,
      c("blacklist", "whitelist", "ignore")
    )
  } else {
    filter.strands <- "blacklist"
  }


  # internal
  if (is.null(internal)) internal <- FALSE


  # Folders -------------------------------------------------------------------
  prefix.int <- FALSE
  if (TRUE %in% unique(stringi::stri_detect_fixed(str = path.folder, pattern = "@"))) {
    prefix.int <- TRUE
    internal   <- FALSE
  }

  wf <- path.folder <- tgbase::generate_folder(
    folder  = "read_vcf",
    path.folder = path.folder,
    prefix.int  = prefix.int,
    internal    = internal,
    file.date   = file.date,
    verbose     = verbose
  )

  radiator.folder <- tgbase::generate_folder(
    folder  = "import_gds",
    path.folder = path.folder,
    prefix.int  = TRUE,
    internal    = internal,
    file.date   = file.date,
    verbose     = verbose
  )

  # Store function call + args ------------------------------------------------
  tgbase::write_tgbase_tsv(
    data          = rad.dots,
    path.folder   = path.folder,
    filename      = "genometranslator_read_vcf_args",
    date          = TRUE,
    internal      = internal,
    write.message = "Function call and arguments stored in: ",
    verbose       = FALSE
  )

  if (is.null(filename)) {
    ind.file            <- stringi::stri_join("vcf_individuals_info_", file.date, ".tsv")
    markers.file        <- stringi::stri_join("vcf_markers_metadata_", file.date, ".tsv")
    blacklist.markers   <- stringi::stri_join("blacklist.markers_", file.date, ".tsv")
    blacklist.id.filename <- stringi::stri_join("blacklist.individuals_", file.date, ".tsv")
  } else {
    ind.file            <- stringi::stri_join(filename, "_vcf_individuals_info_", file.date, ".tsv")
    markers.file        <- stringi::stri_join(filename, "_vcf_markers_metadata_", file.date, ".tsv")
    blacklist.markers   <- stringi::stri_join(filename, "_blacklist.markers_", file.date, ".tsv")
    blacklist.id.filename <- stringi::stri_join(filename, "_blacklist.individuals_", file.date, ".tsv")
  }

  filename <- generate_filename(
    name.shortcut = filename,
    path.folder   = radiator.folder,
    extension     = "gds"
  )

  filename.short <- filename$filename.short
  filename       <- filename$filename

  # Random seed ---------------------------------------------------------------
  if (is.null(random.seed)) {
    random.seed <- sample(x = 1:1000000, size = 1)
  }
  set.seed(random.seed)

  readr::write_lines(
    x    = random.seed,
    file = file.path(radiator.folder, "random.seed")
  )
  if (verbose) {
    message("File written: random.seed (", random.seed, ")")
  }

  # Check VCF indexing ---------------------------------------------------------
  file.origin <- data

  if (detect_indexing(vcf = data)) {
    if (verbose) cli::cli_alert_warning("VCF is not ready for parallel reading: running bgzip + tabix")
    data <- indexing_vcf(vcf = data)
  }

  # VCF HEADER info ------------------------------------------------------------
  detect.source <- check_header_source_vcf(
    vcf          = data,
    markers.info = if (exists("markers.info")) markers.info else NULL,
    vcf.metadata = if (exists("vcf.metadata")) vcf.metadata else NULL
  )
  stacks.checks <- detect.source$stacks.check
  data.source <- detect.source$data.source
  check.header <- detect.source$check.header
  dp <- "DP" %in% check.header$format$ID # Check that DP is valid
  markers.info <- detect.source$markers.info
  # Preserve END when declared so reference blocks cannot masquerade as sites.
  if (!is.null(markers.info) && "END" %in% check.header$info$ID)
    markers.info <- unique(c(markers.info, "END"))
  overwrite.metadata <- detect.source$overwrite.metadata # may be NULL
  vcf.provenance <- .vcf_provenance_table(
    file = file.origin,
    data.source = data.source,
    source.raw = detect.source$vcf.source.raw,
    header = check.header,
    info.import = markers.info,
    format.import = overwrite.metadata
  )

  if (verbose) message("VCF source: ", data.source)

  # VCF -> GDS using SeqArray --------------------------------------------------

  # VCF size
  parallel.temp <- parallel.core
  # For small VCF, SeqArray parallel overhead is not worth it
  if (file.size(data) < 10000000) {
    parallel.temp <- FALSE
  }

  cli::cli_progress_step("Reading VCF")

  vcf_read_temp <- function(
    data,
    filename,
    parallel.temp,
    check.header,
    markers.info,
    overwrite.metadata
  ) {
    SeqArray::seqVCF2GDS(
      vcf.fn         = data,
      out.fn         = filename,
      parallel       = parallel.temp,
      storage.option = "ZIP_RA",
      ignore.chr.prefix = "",
      verbose        = FALSE,
      header         = check.header,
      info.import    = markers.info,        # INFO fields (NULL = all)
      fmt.import     = overwrite.metadata   # FORMAT fields (NULL = all)
    )
  }

  safe_vcf_read <- purrr::safely(.f = vcf_read_temp)

  data.safe <- safe_vcf_read(
    data              = data,
    filename          = filename,
    parallel.temp     = parallel.temp,
    check.header      = check.header,
    markers.info      = markers.info,
    overwrite.metadata = overwrite.metadata
  )

  if (is.null(data.safe$error)) {
    gds <- SeqArray::seqOpen(gds.fn = data.safe$result, readonly = FALSE)
  } else {

    # When an error is detected while reading the VCF...
    cli::cli_alert_warning("Parallel read failed, turning parallel OFF")

    os <- Sys.info()[["sysname"]]
    if (os == "Windows") {
      cli::cli_alert_info("Common problem with Windows machines")
    } else {
      cli::cli_alert_info("Not normal with UNIX machines: check your SeqArray installation")
    }

    gds <- SeqArray::seqVCF2GDS(
      vcf.fn         = data,
      out.fn         = filename,
      parallel       = FALSE,
      storage.option = "ZIP_RA",
      ignore.chr.prefix = "",
      verbose        = FALSE,
      header         = check.header,
      info.import    = markers.info,
      fmt.import     = overwrite.metadata
    ) %>%
      SeqArray::seqOpen(gds.fn = ., readonly = FALSE)
  }

  # no longer needed
  import.complete <- FALSE
  on.exit(if (!import.complete) try(SeqArray::seqClose(gds), silent = TRUE),
    add = TRUE)
  vcf_read_temp <- data.safe <- safe_vcf_read <- parallel.temp <- NULL
  check.header <- detect.source <- markers.info <- overwrite.metadata <- NULL

  cli::cli_progress_done()


  if (verbose) message("Analyzing VCF")

  # Radiator skeleton ---------------------------------------------------------
  metadata.node <- genome_gds_skeleton(gds)

  # Track input file and source -----------------------------------------------
  update_genome_gds(gds = gds, node.name = "input.file",  value = file.origin)
  update_genome_gds(gds = gds, node.name = "data.source", value = data.source)
  update_genome_gds(gds = gds, node.name = "vcf.provenance", value = vcf.provenance)

  site.types <- .vcf_site_types(SeqArray::seqGetData(gds, "allele"))
  if (any(site.types == "GVCF_REFERENCE")) {
    stop("gVCF reference alleles require conversion to site-level VCF first.")
  }
  observed.invariant <- any(site.types == "INVARIANT_RECORD")
  end.node <- gdsfmt::index.gdsn(gds, "annotation/info/END", silent = TRUE)
  if (!is.null(end.node)) {
    ends <- SeqArray::seqGetData(gds, "annotation/info/END")
    positions <- SeqArray::seqGetData(gds, "position")
    if (length(ends) == length(positions) && any(
        site.types == "INVARIANT_RECORD" & ends > positions, na.rm = TRUE))
      stop("Reference blocks with END require conversion to site-level VCF first.")
  }
  if (identical(all.sites, FALSE) && observed.invariant) {
    stop("Invariant records detected: use all.sites = TRUE or NULL.")
  }
  all.sites <- isTRUE(all.sites) || observed.invariant
  if (all.sites && isTRUE(filter.haplotype.format)) {
    stop("All-sites import requires filter.haplotype.format = FALSE.")
  }
  update_genome_gds(gds, node.name = "vcf.site.content", value = tibble::tibble(
    ALL_SITES = all.sites,
    INVARIANT_RECORDS = sum(site.types == "INVARIANT_RECORD"),
    SNP_RECORDS = sum(site.types == "SNP"),
    OTHER_RECORDS = sum(site.types %in% c("OTHER", "SYMBOLIC")),
    SCOPE = "Imported records; not a guarantee of genome-wide callability"
  ))
  if (verbose && all.sites) {
    message("All-sites VCF: preserving invariant records and missing calls.")
    message("Avoid monomorphic and MAF/MAC filtering when preparing an SFS.")
  }


  # Sample IDs -----------------------------------------------------------------
  individuals.vcf <- tibble::tibble(
    INDIVIDUALS_VCF   = SeqArray::seqGetData(gds, "sample.id")
  ) %>%
    dplyr::mutate(
      INDIVIDUALS_CLEAN = clean_ind_names(INDIVIDUALS_VCF)
    )
  identifier.dictionary <- .identifier_synonyms(
    original = individuals.vcf$INDIVIDUALS_VCF,
    standardized = individuals.vcf$INDIVIDUALS_CLEAN,
    entity = "sample",
    source.format = "VCF",
    reason = "reserved separators or whitespace standardized"
  )

  if (!identical(individuals.vcf$INDIVIDUALS_VCF,
                 individuals.vcf$INDIVIDUALS_CLEAN)) {
    if (verbose) message("Cleaning VCF's sample names")
    update_genome_gds(
      gds        = gds,
      node.name  = "id.clean",
      value      = individuals.vcf
    )
  }

  # Replace id in GDS ---------------------------------------------------------
  update_genome_gds(
    gds         = gds,
    metadata.node = FALSE,
    node.name   = "sample.id",
    value       = individuals.vcf$INDIVIDUALS_CLEAN,
    replace     = TRUE
  )

  individuals <- dplyr::select(
    individuals.vcf,
    INDIVIDUALS = INDIVIDUALS_CLEAN
  )
  individuals.vcf <- NULL

  # Strata handling -----------------------------------------------------------
  # This remains FALSE when no strata file is supplied. Previously it was
  # created only inside the non-NULL strata branch but consulted later during
  # output writing, which made the default read_vcf(data = ...) workflow fail.
  missing.samples <- FALSE
  strata.info <- genometranslator::read_strata(
    strata      = strata,
    pop.levels  = pop.levels,
    pop.labels  = pop.labels,
    pop.select  = pop.select,
    blacklist.id = blacklist.id,
    keep.two    = FALSE,
    path.folder = radiator.folder,
    write.dictionary = FALSE
  )
  identifier.dictionary <- dplyr::bind_rows(
    identifier.dictionary,
    strata.info$identifier.dictionary
  ) |>
    dplyr::distinct()
  strata <- strata.info$strata

  if (!is.null(strata)) {
    id.levels <- individuals$INDIVIDUALS


    # highlight samples in the strata but not in the vcf...
    check.strata <- strata %>%
      dplyr::filter(!INDIVIDUALS %in% individuals$INDIVIDUALS)

    # synchronize data and strata
    individuals %<>%
      dplyr::left_join(
        update_gds_strata(individuals, strata, verbose = verbose) %>%
          dplyr::mutate(FILTERS = "whitelist"),
        by = "INDIVIDUALS"
      ) %>%
      dplyr::mutate(
        FILTERS = tidyr::replace_na(FILTERS, "filter.stata")
      )

    # samples blacklisted by the strata
    bl <- dplyr::filter(individuals, FILTERS != "whitelist")


    if (nrow(bl) != 0) {
      if (verbose) {
        cli::cli_alert_info("    Number of sample blacklisted by the strata: {nrow(bl)}")
      }
    }

    if (nrow(check.strata) != 0) {
      if (verbose) {
        cli::cli_alert_info("    Number of sample in strata but not in data: {nrow(check.strata)}")
      }
      missing.samples <- TRUE
    }

    if (rlang::has_name(individuals, "NEW_ID")) {
      if (!identical(id.levels, individuals$INDIVIDUALS)) {
        rlang::abort("Wrong id order, contact author")
      }
      update_genome_gds(
        gds         = gds,
        metadata.node = FALSE,
        node.name   = "sample.id",
        value       = individuals$NEW_ID,
        replace     = TRUE
      )
      individuals %<>% dplyr::rename(
        INDIVIDUALS = NEW_ID,
        OLD_ID      = INDIVIDUALS
      )
    }
  } else {
    individuals %<>%
      dplyr::mutate(
        STRATA  = "1pop",
        FILTERS = "whitelist"
      )
  }

  strata <- generate_strata(
    data   = dplyr::filter(individuals, FILTERS == "whitelist"),
    pop.id = FALSE
  )

  if (!is.factor(individuals$STRATA)) {
    individuals$STRATA <- factor(individuals$STRATA)
  }

  individuals %<>%
    dplyr::mutate(
      ID_SEQ     = seq_len(dplyr::n()),
      STRATA_SEQ = as.integer(factor(STRATA, levels = levels(STRATA)))
    )

  update_genome_gds(
    gds       = gds,
    node.name = "individuals.meta",
    value     = individuals,
    sync      = TRUE
  )

  # Reference genome or de novo -----------------------------------------------
  ref.genome <- detect_ref_genome(data = gds, verbose = verbose)

  # Markers metadata -----------------------------------------------------------
  markers.meta <- extract_markers_metadata(gds = gds)
  input.markers <- dplyr::select(
    markers.meta,
    VARIANT_ID,
    ORIGINAL_ID = LOCUS
  )

  cleaned.vcf.meta <- clean_vcf_markers_meta(
    markers.meta  = markers.meta,
    gds           = gds,
    data.source   = data.source,
    ref.genome    = ref.genome,
    stacks.checks = stacks.checks,
    verbose       = verbose
  )

  markers.meta   <- cleaned.vcf.meta$markers.meta
  markers.meta$SITE_TYPE <- site.types[match(markers.meta$VARIANT_ID,
    SeqArray::seqGetData(gds, "variant.id"))]
  detect.strand  <- cleaned.vcf.meta$detect.strand
  cleaned.vcf.meta <- NULL

  marker.dictionary <- .identifier_synonyms(
    original = input.markers$ORIGINAL_ID[
      match(markers.meta$VARIANT_ID, input.markers$VARIANT_ID)
    ],
    standardized = markers.meta$MARKERS,
    entity = "marker",
    source.format = "VCF",
    reason = "canonical CHROM__LOCUS__POS identifier generated"
  )
  identifier.dictionary <- dplyr::bind_rows(
    identifier.dictionary,
    marker.dictionary
  ) |>
    dplyr::distinct()
  dictionary.path <- .write_identifier_synonyms(
    dictionary = identifier.dictionary,
    path.folder = radiator.folder,
    file.date = file.date,
    verbose = verbose
  )
  attr(gds, "identifier_dictionary") <- identifier.dictionary
  attr(gds, "identifier_dictionary_file") <- dictionary.path

  update_genome_gds(
    gds       = gds,
    node.name = "markers.meta",
    value     = markers.meta
  )

  # Replace chromosome in GDS with cleaned CHROM -------------------------------
  update_genome_gds(
    gds         = gds,
    metadata.node = FALSE,
    node.name   = "chromosome",
    value       = markers.meta$CHROM,
    replace     = TRUE
  )

  # Bi- vs multi-allelic -------------------------------------------------------
  biallelic <- detect_biallelic_markers(data = gds, verbose = verbose)
  update_genome_gds(
    gds       = gds,
    node.name = "biallelic",
    value     = biallelic
  )

  # radiator_parameters: generate + initiate -----------------------------------
  filters.parameters <- genome_parameters(
    generate      = TRUE,
    initiate      = FALSE,
    update        = FALSE,
    parameter.obj = parameters,
    path.folder   = radiator.folder,
    file.date     = file.date,
    verbose       = verbose,
    internal      = internal
  )

  filters.parameters <- genome_parameters(
    generate      = FALSE,
    initiate      = TRUE,
    update        = TRUE,
    parameter.obj = filters.parameters,
    data          = gds,
    filter.name   = "vcf",
    param.name    = "original values in VCF + strata",
    values        = "",
    path.folder   = path.folder,
    file.date     = file.date,
    internal      = internal,
    verbose       = FALSE
  )


  # VCF-specific filters -------------------------------------------------------
if (verbose) message("VCF-specific filters")

  # 1) Duplicate SNPs on different strands -------------------------------------
  if (detect.strand) {
    strand.out <- filter_duplicated_markers_strands(
      gds                = gds,
      markers.meta       = markers.meta,
      filters.parameters = filters.parameters,
      path.folder        = path.folder,
      file.date          = file.date,
      filter.strands     = filter.strands,
      detect.strand      = detect.strand,
      parallel.core      = parallel.core,
      internal           = internal,
      verbose            = verbose
    )

    markers.meta       <- strand.out$markers.meta
    filters.parameters <- strand.out$filters.parameters
    strand.out         <- NULL
  }

  # 2) VCF FILTER column -------------------------------------------------------
  clean.vcf <- filter_vcf_filter_column(
    gds                = gds,
    markers.meta       = markers.meta,
    filters.parameters = filters.parameters,
    path.folder        = wf,
    file.date          = file.date,
    verbose            = verbose
  )

  filters.parameters <- clean.vcf$filters.parameters
  markers.meta       <- NULL
  clean.vcf          <- NULL

  # 3) Haplotype / non-biallelic cleanup ---------------------------------------
  haplo.out <- filter_haplotype_format(
    gds                     = gds,
    filters.parameters      = filters.parameters,
    path.folder             = path.folder,
    file.date               = file.date,
    filter.haplotype.format = filter.haplotype.format,
    internal                = internal,
    verbose                 = verbose
  )

  filters.parameters <- haplo.out$filters.parameters
  haplo.out          <- NULL

  if (isTRUE(filter.haplotype.format)) {
    # Filtering may have removed every multiallelic variant. Clear the cached
    # value so it is inferred again from the active variants.
    update_genome_gds(
      gds       = gds,
      node.name = "biallelic",
      value     = NULL
    )
    biallelic <- detect_biallelic_markers(data = gds, verbose = verbose)
    update_genome_gds(
      gds       = gds,
      node.name = "biallelic",
      value     = biallelic
    )
  }

  if (!biallelic && stacks.checks) {
    dp <- FALSE
  }


  # Final sync and outputs -----------------------------------------------------

  if (verbose) message("Preparing output files...")

  markers.meta <- extract_markers_metadata(gds, whitelist = TRUE)
  strata       <- extract_individuals_metadata(
    gds                = gds,
    ind.field.select   = c("INDIVIDUALS", "STRATA"),
    whitelist          = TRUE
  )

  sync_gds(gds = gds)

  path.folder.filtered <- tgbase::generate_folder(
    folder  = "filtered",
    path.folder = wf,
    internal    = FALSE,
    file.date   = file.date,
    verbose     = verbose
  )

  # Whitelist markers ----------------------------------------------------------
  tgbase::write_tgbase_tsv(
    data          = markers.meta,
    path.folder   = path.folder.filtered,
    filename      = "whitelist.markers",
    date          = TRUE,
    internal      = internal,
    write.message = "standard",
    verbose       = verbose
  )

  # Blacklist markers ----------------------------------------------------------
  bl <- extract_markers_metadata(gds, blacklist = TRUE)
  if (nrow(bl) > 0) {
    tgbase::write_tgbase_tsv(
      data          = bl,
      path.folder   = path.folder.filtered,
      filename      = "blacklist.markers",
      date          = TRUE,
      internal      = internal,
      write.message = "standard",
      verbose       = verbose
    )
  }

  # Blacklist individuals ------------------------------------------------------
  blacklist.id.out <- extract_individuals_metadata(gds, blacklist = TRUE)
  if (nrow(blacklist.id.out) > 0) {
    tgbase::write_tgbase_tsv(
      data          = blacklist.id.out,
      path.folder   = path.folder.filtered,
      filename      = "blacklist.id",
      date          = TRUE,
      internal      = internal,
      write.message = "standard",
      verbose       = verbose
    )
  }

  if (missing.samples) {
    tgbase::write_tgbase_tsv(
      data          = check.strata,
      path.folder   = path.folder.filtered,
      filename      = "check.strata.missing.id.in.data",
      date          = TRUE,
      internal      = internal,
      write.message = "standard",
      verbose       = verbose
    )
  }



  # Filtered strata ------------------------------------------------------------
  tgbase::write_tgbase_tsv(
    data          = strata,
    path.folder   = path.folder.filtered,
    filename      = "strata.filtered",
    date          = TRUE,
    internal      = internal,
    write.message = "standard",
    verbose       = verbose
  )


  # VCF stats (optional) -------------------------------------------------------

  if (vcf.stats) {
    message("statistics was turned on somehow...")

    # large VCFs not really the tools or time to do that
    # subsampling the number of SNPs is accurate
    # will give us an idea of the state of the VCF...
    # Even subsampling 10% gives an pretty accurate picture...

    n.markers <- length(markers.meta$VARIANT_ID)
    n.ind     <- length(strata$INDIVIDUALS)
    n.snp     <- as.numeric(n.markers)

    if (is.null(subsample.markers.stats)) {
      subsample.markers.stats <- choose_markers_subsample_prop(
        n.markers        = n.snp,
        n.ind            = n.ind,
        vector.size.limit = 2^31,
        max.mem.gb       = 10,
        bytes.per.cell   = 4,
        n.matrices       = 4,      # set this to what your vcf.stats step actually holds
        small.vcf.cutoff = 200000,
        cap.prop = 0.3
      )
    }

    # sanitize user-provided values too
    subsample.markers.stats <- as.numeric(subsample.markers.stats)
    if (!is.finite(subsample.markers.stats) || subsample.markers.stats <= 0) subsample.markers.stats <- 0.10
    if (subsample.markers.stats > 1) subsample.markers.stats <- 1

    if (subsample.markers.stats < 1) {
      if (verbose) {
        message(
          "Subsampling turned ON for fast coverage statistics (prop = ",
          subsample.markers.stats, ")"
        )
      }
      markers.subsampled <- withr::with_seed(
        seed = random.seed,
        code = dplyr::slice_sample(markers.meta, prop = subsample.markers.stats)
      )

      variant.select <- markers.subsampled$VARIANT_ID

      subsample.filename <- stringi::stri_join(
        "markers.subsampled_",
        file.date,
        ".tsv"
      )

      dplyr::tibble(
        VARIANT_ID  = markers.subsampled$VARIANT_ID,
        RANDOM_SEED = random.seed
      ) %>%
        readr::write_tsv(file = file.path(path.folder.filtered, subsample.filename))

      markers.subsampled <- subsample.filename <- NULL
    } else {
      variant.select <- NULL
    }


    # currently coverage stats will not work with multi allelic data...
    if (ref.genome) {
      snp.per.locus.check <- FALSE
    } else {
      snp.per.locus.check <- TRUE
    }

    # stats...
    i.m.stats <- generate_stats(
      gds          = gds,
      snp.per.locus = snp.per.locus.check,
      subsample    = variant.select,
      exhaustive   = TRUE,
      force.stats  = TRUE,
      path.folder  = path.folder.filtered,
      plot         = TRUE,
      digits       = 6,
      file.date    = file.date,
      parallel.core = parallel.core,
      verbose      = verbose
    )

    ind.missing <- round(
      i.m.stats$i.stats$MEAN[i.m.stats$i.stats$GROUP == "missing genotypes"],
      2
    )
    if (dp) {
      ind.cov.total <- round(
        i.m.stats$i.stats$MEAN[i.m.stats$i.stats$GROUP == "total coverage"], 0
      )
      ind.cov.mean <- round(
        i.m.stats$i.stats$MEAN[i.m.stats$i.stats$GROUP == "mean coverage"], 0
      )
    }
    markers.missing <- round(
      i.m.stats$m.stats$MEAN[i.m.stats$m.stats$GROUP == "missing genotypes"],
      2
    )
    if (dp) {
      markers.cov <- round(
        i.m.stats$m.stats$MEAN[i.m.stats$m.stats$GROUP == "mean coverage"],
        0
      )
    }
  }


  # Summary --------------------------------------------------------------------

  number.info <- SeqArray::seqGetFilter(gdsfile = gds)


  if (verbose) {
    if (vcf.stats) {
      message("statistics was turned on somehow...")

      message("\nVCF summary\nMissing data: ")
      message("    markers: ", markers.missing)
      message("    individuals: ", ind.missing)
      if (dp) {
        message("\n\nCoverage info:")
        message("    individuals mean total coverage: ", ind.cov.total)
        message("    individuals mean genotype coverage: ", ind.cov.mean)
        message("    markers mean coverage: ", markers.cov)
      }
    }
  }

  message("\nVCF info:")
  message("Number of chromosome/contig/scaffold: ",
          length(unique(markers.meta$CHROM)))
  message("Number of locus: ", length(unique(markers.meta$LOCUS)))
  message("Number of markers: ",
          length(number.info$variant.sel[number.info$variant.sel]))
  summary_strata(strata)

  message("radiator Genomic Data Structure (GDS) file: ", basename(filename))

  import.complete <- TRUE
  return(gds)
} # End read_vcf



# Internal nested Function -----------------------------------------------------
# Context-specific keepers/deprecated ------------------------------------------

#' @title Dot-keepers for read_vcf
#' @description
#' Return the set of `...` arguments supported by \code{read_vcf()}.
#' This builds on the global core keepers and adds/removes any
#' read_vcf-specific arguments.
#' @keywords internal
#' @param exclude
#' Default: \code{exclude = NULL}.
#'
#' @param extra
#' Default: \code{extra = NULL}.
#'
#' @export
dots_keepers_read_vcf <- function(extra = NULL, exclude = NULL) {
  base <- c(
    # Arguments explicitly consumed inside read_vcf(). Importing and format
    # validation belong here; general genomic filtering belongs in radr.
    "filter.strands", "filter.haplotype.format",
    "blacklist.id", "pop.select", "pop.levels", "pop.labels",
    "path.folder",
    "markers.info", "vcf.metadata",
    "subsample.markers.stats",
    "parameters", "random.seed", "internal"
  )
  if (!is.null(extra)) {
    base <- c(base, extra)
  }
  if (!is.null(exclude)) {
    base <- setdiff(base, exclude)
  }

  unique(base)
}#END dots_keepers_read_vcf


#' @title Deprecated dot-arguments for read_vcf
#' @description
#' Return the set of deprecated `...` arguments understood by
#' \code{read_vcf()}. Currently this is just the global deprecated set,
#' but the helper allows you to add read_vcf-specific deprecated args
#' later if needed.
#' @keywords internal
#' @param exclude
#' Default: \code{exclude = NULL}.
#'
#' @param extra
#' Default: \code{extra = NULL}.
#'
#' @export
dots_deprecated_read_vcf <- function(extra = NULL, exclude = NULL) {
  base <- dots_deprecated_core()
  if (!is.null(extra)) {
    base <- c(base, extra)
  }
  if (!is.null(exclude)) {
    base <- setdiff(base, exclude)
  }
  unique(base)
}#END dots_deprecated_read_vcf


#' @title choose markers subsample prop
#' @description
#' Choose the best subsampling prop based on different metrics
#' @keywords internal
#' @rdname choose_markers_subsample_prop
#' @author Thierry Gosselin \email{thierrygosselin@@icloud.com}
#' @param safety.margin
#' Default: \code{safety.margin = 0.9}.
#'
#' @param allowed
#' Default: \code{allowed = c(1, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01)}.
#'
#' @param cap.prop
#' Default: \code{cap.prop = 0.3}.
#'
#' @param small.vcf.cutoff
#' Default: \code{small.vcf.cutoff = 2e+05}.
#'
#' @param n.matrices
#' Default: \code{n.matrices = 1}.
#'
#' @param bytes.per.cell
#' Default: \code{bytes.per.cell = 4}.
#'
#' @param max.mem.gb
#' Default: \code{max.mem.gb = 10}.
#'
#' @param vector.size.limit
#' Default: \code{vector.size.limit = 2^31}.
#'
#' @export
choose_markers_subsample_prop <- function(n.markers,
                                          n.ind,
                                          vector.size.limit = 2^31,
                                          max.mem.gb = 10,
                                          bytes.per.cell = 4,
                                          n.matrices = 1,
                                          small.vcf.cutoff = 200000,
                                          cap.prop = 0.30,
                                          allowed = c(1, 0.30, 0.20, 0.10, 0.05, 0.02, 0.01),
                                          safety.margin = 0.90) {

  n.markers <- as.numeric(n.markers)
  n.ind     <- as.numeric(n.ind)

  if (n.markers < small.vcf.cutoff) return(1)

  prop.max.vector <- (vector.size.limit / (n.markers * n.ind)) * safety.margin
  prop.max.vector <- max(min(prop.max.vector, 1), 0)

  max.mem.bytes <- max.mem.gb * 1024^3
  denom.bytes   <- n.markers * n.ind * bytes.per.cell * n.matrices
  prop.max.mem  <- (max.mem.bytes / denom.bytes) * safety.margin
  prop.max.mem  <- max(min(prop.max.mem, 1), 0)

  prop.max <- min(prop.max.vector, prop.max.mem)

  # Key change: aim for the maximum safe proportion, capped at cap.prop
  desired <- min(prop.max, cap.prop)

  pick <- max(allowed[allowed <= desired], na.rm = TRUE)
  if (!is.finite(pick)) pick <- min(allowed[allowed > 0], na.rm = TRUE)

  pick
}#END choose_markers_subsample_prop

# write_vcf---------------------------------------------------------------------
# write a vcf file from a tidy data frame

# Legacy tidy implementation used by the public encoding-aware writer.

.write_vcf_tidy <- function(
    data,
    strata = FALSE,
    filename = NULL,
    source = NULL,
    empty = FALSE
) {
  file.date <- format(Sys.time(), "%Y%m%d@%H%M")

  if (empty) {
    output <- tibble::tibble(
      '#CHROM' = character(0),
      POS = integer(0),
      ID = integer(0),
      REF = character(0),
      ALT = character(0),
      QUAL = character(0),
      FILTER = character(0),
      INFO = character(0),
      FORMAT = character(0)
    )
  } else {
    # Import data ---------------------------------------------------------------
    if (is.vector(data)) data <- genometranslator::read_genome(data = data, import.metadata = TRUE)

    # REF/ALT Alleles and VCF genotype format ------------------------------------
    if (!tibble::has_name(data, "GT_VCF")) {
      data %<>% calibrate_alleles(data = ., gt.vcf = TRUE, gt.vcf.nuc = TRUE) %$% input
    }

    # Include CHROM, LOCUS, POS --------------------------------------------------
    if (!tibble::has_name(data, "CHROM")) {
      data %<>%
        dplyr::mutate(
          CHROM = rep("1", n()),
          LOCUS = MARKERS,
          POS = MARKERS
        )
    }

    # Order/sort by pop and ind --------------------------------------------------
    if (tibble::has_name(data, "POP_ID")) {
      data %<>% dplyr::arrange(POP_ID, INDIVIDUALS)
    } else {
      data %<>% dplyr::arrange(INDIVIDUALS)
    }

    id.string <- unique(data$INDIVIDUALS)# keep to sort vcf columns
    # Remove the POP_ID column ---------------------------------------------------
    if (tibble::has_name(data, "POP_ID") && (!strata)) data %<>% dplyr::select(-POP_ID)

    # Info field -----------------------------------------------------------------
    info.field <- suppressWarnings(
      dplyr::select(.data = data, MARKERS, GT_VCF) %>%
        dplyr::filter(GT_VCF != "./.") %>%
        dplyr::count(x = ., MARKERS) %>%
        dplyr::mutate(INFO = stringi::stri_join("NS=", n, sep = "")) %>%
        dplyr::select(-n)
    )

    # VCF body  ------------------------------------------------------------------
    GT_VCF_POP_ID <- NULL
    if (strata) {
      output <- suppressWarnings(
        dplyr::left_join(data, info.field, by = "MARKERS") %>%
          dplyr::select(MARKERS, CHROM, LOCUS, POS, REF, ALT, INFO, INDIVIDUALS, GT_VCF, POP_ID) %>%
          dplyr::mutate(GT_VCF_POP_ID = stringi::stri_join(GT_VCF, POP_ID, sep = ":")) %>%
          dplyr::select(-c(GT_VCF, POP_ID)) %>%
          tgbase::trans_wide(
            x = .,
            formula = "MARKERS + CHROM + LOCUS + POS + INFO + REF + ALT ~ INDIVIDUALS",
            names_from = "GT_VCF_POP_ID") %>%
          dplyr::mutate(
            QUAL = rep(".", n()),
            FILTER = rep("PASS", n()),
            FORMAT = rep("GT:POP", n())
          )
      )

    } else {
      output <- suppressWarnings(
        dplyr::left_join(data, info.field, by = "MARKERS") %>%
          dplyr::select(MARKERS, CHROM, LOCUS, POS, REF, ALT, INDIVIDUALS, GT_VCF, INFO) %>%
          tgbase::trans_wide(x = ., formula = "MARKERS + CHROM + LOCUS + POS + INFO + REF + ALT ~ INDIVIDUALS", values_from = "GT_VCF") %>%
          dplyr::mutate(
            QUAL = rep(".", n()),
            FILTER = rep("PASS", n()),
            FORMAT = rep("GT", n())
          )
      )
    }

    # Transform the REF/ALT format back to A/C/G/T if 001, 002, etc is found
    ref.change <- TRUE %in% unique(c("001", "002", "003", "004") %in% unique(output$REF))

    if (ref.change) {
      output %<>%
        dplyr::mutate(
          REF = dplyr::recode(REF, "001" = "A", "002" = "C", "003" = "G", "004" = "T"),
          ALT = dplyr::recode(ALT, "001" = "A", "002" = "C", "003" = "G", "004" = "T")
        )
    }

    if (tibble::has_name(output, "COL")) {
      output %<>% dplyr::mutate(LOCUS = stringi::stri_join(LOCUS, COL, sep = "_"))
    } else {
      output %<>% dplyr::mutate(LOCUS = stringi::stri_join(LOCUS, as.numeric(POS) - 1, sep = "_"))
    }

    # Keep the required columns
    output %<>%
      dplyr::arrange(CHROM, LOCUS, POS) %>%
      dplyr::select(-MARKERS) %>%
      dplyr::select('#CHROM' = CHROM, POS, ID = LOCUS, REF, ALT, QUAL, FILTER, INFO, FORMAT, dplyr::all_of(id.string))
  }

  # Filename ------------------------------------------------------------------
  if (is.null(filename)) {
    # Get date and time to have unique filenaming
    filename <- stringi::stri_join("radiator_vcf_file_", file.date, ".vcf")
  } else {
    filename <- stringi::stri_join(filename, ".vcf")
  }

  # File format ----------------------------------------------------------------
  readr::write_delim(
    x = tibble::tibble("##fileformat=VCFv4.3"),
    file = filename,
    delim = " ",
    append = FALSE,
    col_names = FALSE
  )

  # File date ------------------------------------------------------------------
  x <- paste0("##fileDate=", file.date)
  readr::write_delim(
    x = tibble::tibble(x),
    file = filename,
    delim = " ",
    append = TRUE,
    col_names = FALSE
  )

  # Source ---------------------------------------------------------------------
  if (is.null(source)) {
    source <- stringi::stri_join(
      "##source=genometranslator_v.",
      as.character(utils::packageVersion("genometranslator"))
    )
    readr::write_delim(
      x = tibble::tibble(source),
      file = filename,
      delim = " ",
      append = TRUE,
      col_names = FALSE)
  } else {
    readr::write_delim(
      x = tibble::tibble(
        stringi::stri_join('##source=', rlang::quo_name(source))
      ),
      file = filename,
      delim = " ",
      append = TRUE,
      col_names = FALSE
    )
  }


  # BCF requires contigs to be declared in the header.
  if (!empty) {
    contigs <- unique(as.character(output[["#CHROM"]]))
    if (anyNA(contigs) || any(grepl("[[:space:],<>]", contigs)))
      stop("Invalid VCF contig identifiers in tidy input.")
    cat(paste0("##contig=<ID=", contigs, ">\n"), file = filename,
      append = TRUE, sep = "")
  }
  # Info field 1 ---------------------------------------------------------------
  info1 <- as.data.frame('##INFO=<ID=NS,Number=1,Type=Integer,Description=\"Number of Samples With Data\">')
  utils::write.table(x = info1, file = filename, sep = " ", append = TRUE, col.names = FALSE, row.names = FALSE, quote = FALSE)


  # Format field 1 -------------------------------------------------------------
  format1 <- '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
  format1 <- as.data.frame(format1)
  utils::write.table(x = format1, file = filename, sep = " ", append = TRUE, col.names = FALSE, row.names = FALSE, quote = FALSE)

  # Format field 2 ---------------------------------------------------------------
  if (strata && !empty) {
    format2 <- as.data.frame('##FORMAT=<ID=POP,Number=1,Type=String,Description="Population identification of Sample">')
    utils::write.table(x = format2, file = filename, sep = " ", append = TRUE, col.names = FALSE, row.names = FALSE, quote = FALSE)
  }

  # Write the prunned vcf to the file ------------------------------------------
  suppressWarnings(readr::write_tsv(x = output, file = filename, append = TRUE, col_names = TRUE))

}# end write_vcf


# extract_individuals_vcf-------------------------------------------------------
#' @title Extract individuals from vcf file
#' @description Function that returns the individuals present in a vcf file.
#' Useful to create a strata file or
#' to make sure you have the right individuals in your VCF. Only the VCF header
#' and first variant record are read; variants are not counted or imported. The
#' fixed VCF columns and record width are validated before sample IDs are
#' returned.
#' @param vcf (character, path) The path to the vcf file.
#' @rdname extract_individuals_vcf
#' @export
#' @return A tibble with a column: \code{INDIVIDUALS}.
#' @seealso \pkg{genometranslator} \code{\link{read_strata}}
#' @author Thierry Gosselin \email{thierrygosselin@icloud.com}
#'
#' @examples
#' \dontrun{
#' # Built a strata file:
#' strata <- genometranslator::extract_individuals_vcf("my.vcf") %>%
#'     dplyr::mutate(STRATA = "fill this") %>%
#'     readr::write_tsv(x = ., file = "my.new.vcf.strata.tsv")
#' }

extract_individuals_vcf <- function(vcf) {
  if (!is.character(vcf) || length(vcf) != 1L || !file.exists(vcf)) {
    rlang::abort("`vcf` must be the path to an existing VCF file.")
  }
  connection <- if (grepl("\\.gz$", vcf, ignore.case = TRUE)) {
    gzfile(vcf, open = "rt")
  } else {
    file(vcf, open = "rt")
  }
  on.exit(close(connection), add = TRUE)
  chrom.header <- NULL
  first.record <- NULL
  repeat {
    lines <- readLines(connection, n = 1000L, warn = FALSE)
    if (!length(lines)) break
    candidate.lines <- lines
    if (is.null(chrom.header)) {
      hit <- which(startsWith(lines, "#CHROM"))
      if (!length(hit)) next
      header.index <- hit[[1]]
      chrom.header <- lines[[header.index]]
      candidate.lines <- if (header.index < length(lines)) {
        lines[(header.index + 1L):length(lines)]
      } else {
        character()
      }
    }
    candidate.lines <- candidate.lines[
      nzchar(candidate.lines) & !startsWith(candidate.lines, "#")
    ]
    if (length(candidate.lines)) {
      first.record <- candidate.lines[[1]]
      break
    }
  }
  if (is.null(chrom.header)) {
    rlang::abort("The VCF `#CHROM` header line could not be found.")
  }
  fields <- strsplit(chrom.header, "\t", fixed = TRUE)[[1]]
  fixed.fields <- c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
  if (length(fields) < 8L || !identical(fields[seq_along(fixed.fields)], fixed.fields)) {
    rlang::abort(paste0(
      "The VCF `#CHROM` header does not contain the eight required fixed ",
      "columns in their standard order."
    ))
  }
  if (length(fields) > 8L && fields[[9]] != "FORMAT") {
    rlang::abort(paste0(
      "Unexpected ninth VCF column `", fields[[9]], "`; `FORMAT` is required ",
      "before sample columns."
    ))
  }
  if (!is.null(first.record)) {
    record.width <- length(strsplit(first.record, "\t", fixed = TRUE)[[1]])
    if (record.width != length(fields)) {
      rlang::abort(paste0(
        "The VCF header contains ", length(fields), " columns but the first ",
        "variant record contains ", record.width, ". The file may be malformed."
      ))
    }
  }
  sample.id <- if (length(fields) > 9L) fields[10:length(fields)] else character()
  if (any(!nzchar(sample.id))) {
    rlang::abort("The VCF contains an empty sample identifier.")
  }
  if (anyDuplicated(sample.id)) {
    rlang::abort("The VCF contains duplicated sample identifiers.")
  }
  id <- tibble::tibble(
    INDIVIDUALS = sample.id
  )
  return(id)
}#End extract_individuals_vcf


# extract_info_vcf-------------------------------------------------------
#' @title extract_info_vcf
#' @description Extract vcf information
#' @rdname extract_info_vcf
#' @keywords internal
#' @export
extract_info_vcf <- function(vcf) {
  if (!is.character(vcf) || length(vcf) != 1L || !file.exists(vcf)) {
    rlang::abort("`vcf` must be the path to an existing VCF file.")
  }
  vcf.info <- suppressMessages({
    requireNamespace("SeqArray", quietly = TRUE)
    SeqArray::seqVCF_Header(
      vcf.fn = vcf,
      getnum = TRUE,
      verbose = FALSE
    )
  })
  res <- list(
    vcf.source = vcf.info$header$value[2],
    n.ind = vcf.info$num.sample,
    n.markers = vcf.info$num.variant,
    sample.id = vcf.info$sample.id
  )
  return(res)
}#End extract_info_vcf


# check_header_source_vcf-------------------------------------------------------
#' @title Check a VCF header and detect its source (caller)
#'
#' @description
#' Inspect the VCF header (via \code{SeqArray::seqVCF_Header()}) to:
#' \itemize{
#'   \item fix known FORMAT/INFO inconsistencies (Stacks, samtools/freebayes-style),
#'   \item detect the variant caller / pipeline (Stacks, freebayes, bcftools, GATK, etc.),
#'   \item flag whether the VCF comes from Stacks,
#'   \item suggest reasonable INFO/FORMAT subsets for import,
#'   \item return a cleaned header object for safe import into GDS.
#' }
#'
#' The function preserves the original \code{##source=} line (if present)
#' and returns it as \code{vcf.source.raw}.
#' Classification into a standardised descriptor is returned as \code{data.source}.
#'
#' @param vcf (character) Path to a VCF file (optionally bgzipped).
#'
#' @param markers.info (optional, character)
#' Names of INFO fields to import. If \code{NULL}, caller-specific defaults are
#' used when available; if those are also \code{NULL}, all INFO fields are
#' imported. Any values not present in the header are silently dropped.
#'
#' Default: \code{markers.info = NULL}.
#' @param vcf.metadata (optional)
#' Controls which FORMAT fields are imported:
#' \itemize{
#'   \item \code{NULL}: use caller-specific defaults (if any), otherwise import
#'         all FORMAT fields;
#'   \item logical: \code{TRUE} = import all FORMAT fields,
#'                  \code{FALSE} = import only \code{GT};
#'   \item character: explicit list of FORMAT field IDs to import; \code{GT} is
#'         always added if missing. Any fields not present in the header are
#'         silently dropped.
#' }
#'
#' Default: \code{vcf.metadata = NULL}.
#' @return A list with:
#' \itemize{
#'   \item \code{data.source} - inferred caller (e.g. "bcftools", "freebayes", etc.);
#'   \item \code{vcf.source.raw} - exact raw \code{##source=} string or \code{NA};
#'   \item \code{stacks.check} - whether this is a Stacks VCF (TRUE/FALSE);
#'   \item \code{check.header} - cleaned \code{SeqArray::seqVCF_Header()} object;
#'   \item \code{markers.info} - final INFO fields to import (or \code{NULL} = all);
#'   \item \code{overwrite.metadata} - final FORMAT fields to import
#'         (or \code{NULL} = all).
#' }
#'
#' @rdname check_header_source_vcf
#' @keywords internal
#' @export
check_header_source_vcf <- function(
    vcf,
    markers.info = NULL,
    vcf.metadata = NULL
) {

  # read VCF header
  check.header <- SeqArray::seqVCF_Header(vcf.fn = vcf)

  # Preserve declared FORMAT cardinalities (including R and G). Do not
  # weaken valid headers merely because some callers have emitted bad ones.

  # DArT / Stacks GT type fix
  probl.dart <- check.header$format[check.header$format$ID == "GT", "Type"] == "Integer"
  if (length(probl.dart) > 0 && isTRUE(probl.dart)) {
    check.header$format[check.header$format$ID == "GT", "Type"] <- "String"
  }

  # extract raw source line
  source.lines <- check.header$header$value[check.header$header$id == "source"]
  vcf.source.raw <- if (length(source.lines) > 0L) source.lines[[1]] else NA_character_
  source.lower <- tolower(vcf.source.raw %||% "")

  # helper to search any meta-information line
  header_has <- function(pattern) {
    any(grepl(pattern, check.header$header$id,    ignore.case = TRUE)) ||
      any(grepl(pattern, check.header$header$value, ignore.case = TRUE))
  }

  # initialise
  data.source  <- "unknown"
  stacks.check <- FALSE

  # Stacks
  if (grepl("stacks", source.lower) || header_has("stacks v2")) {
    data.source  <- "stacks"
    stacks.check <- TRUE
  }

  # freebayes + dirty build
  if (grepl("freebayes", source.lower)) {
    if (grepl("dirty", source.lower)) {
      data.source <- "freebayes_dirty"
    } else {
      data.source <- "freebayes"
    }
  }

  # bcftools (bcftools rarely sets source=)
  if (data.source == "unknown" &&
      (header_has("bcftoolsVersion") ||
       header_has("bcftools_callVersion") ||
       header_has("bcftools_viewVersion") ||
       header_has("bcftoolsCommand"))) {
    data.source <- "bcftools"
  }

  # GATK
  if (data.source == "unknown" &&
      (header_has("GATKCommandLine") ||
       grepl("gatk", source.lower) ||
       grepl("haplotypecaller", source.lower))) {
    data.source <- "gatk"
  }

  # DeepVariant
  if (data.source == "unknown" &&
      (header_has("DeepVariant") || grepl("deepvariant", source.lower))) {
    data.source <- "deepvariant"
  }

  # DRAGEN
  if (data.source == "unknown" &&
      (header_has("DRAGEN") || grepl("dragen", source.lower))) {
    data.source <- "dragen"
  }

  # GLnexus
  if (data.source == "unknown" &&
      (header_has("GLnexus") || grepl("glnexus", source.lower))) {
    data.source <- "glnexus"
  }

  # vcftools
  if (data.source == "unknown" && header_has("^vcftools_")) {
    data.source <- "vcftools"
  }

  # samtools
  if (data.source == "unknown" &&
      (header_has("samtoolsVersion") || header_has("samtoolsCommand"))) {
    data.source <- "samtools"
  }

  # special handling for freebayes_dirty
  if (identical(data.source, "freebayes_dirty")) {
    message(
      "\nDetected freeBayes 'dirty' build - restricting FORMAT to GT/DP ",
      "and setting problematic INFO Number fields to '.'.\n"
    )

    # retain only GT + DP
    check.header$format <- dplyr::filter(
      check.header$format,
      .data$ID %in% c("GT", "DP")
    )

    # problematic INFO tags known from dirty builds
    prob.info <- c(
      "AN","DP","DPB","EPPR","GTI","MQMR","NS","NUMALT","ODDS","PAIREDR",
      "PQR","PRO","QR","RO","RPPR","SRF","SRP","SRR"
    )
    prob.info <- purrr::keep(prob.info, prob.info %in% check.header$info$ID)
    for (p in prob.info) {
      check.header$info[check.header$info$ID == p, "Number"] <- "."
    }
  }

  # caller-aware suggestions for INFO / FORMAT import

  info.ids <- check.header$info$ID
  fmt.ids  <- check.header$format$ID

  default_info <- NULL
  default_fmt  <- NULL

  if (identical(data.source, "stacks")) {
    default_fmt  <- c("GT", "DP", "AD", "GL", "GQ")
    default_info <- c("NS", "AF", "MAF", "HWE", "FIS", "DP")

  } else if (identical(data.source, "freebayes") || identical(data.source, "freebayes_dirty")) {
    default_fmt  <- c("GT", "DP", "AD", "GQ", "GL")
    default_info <- c(
      "DP", "AC", "AN", "NS",
      "AB", "ABP", "AO", "RO", "QR", "QA",
      "SRF", "SRR", "SRP", "SAF", "SAR", "SAP",
      "ODDS"
    )

  } else if (identical(data.source, "bcftools")) {
    default_fmt  <- c("GT", "AD", "DP", "PL", "GQ")
    default_info <- c(
      "DP", "AC", "AN", "NS",
      "MQ", "MQ0F", "DP4", "VDB", "F_MISSING"
    )

  } else if (identical(data.source, "gatk")) {
    default_fmt  <- c("GT", "AD", "DP", "GQ", "PL")
    default_info <- c(
      "DP", "AC", "AN", "MQ", "QD", "FS", "SOR",
      "MQRankSum", "ReadPosRankSum"
    )

  } else if (identical(data.source, "deepvariant")) {
    default_fmt  <- c("GT", "DP", "GQ", "AD")
    default_info <- c("DP", "AC", "AN", "VAF")

  } else if (identical(data.source, "samtools")) {
    default_fmt  <- c("GT", "DP", "GQ")
    default_info <- c("DP", "AC", "AN", "MQ", "MQ0F", "DP4")

  } else if (identical(data.source, "vcftools")) {
    default_fmt  <- NULL
    default_info <- c("DP", "AC", "AN", "NS")

  } else if (identical(data.source, "glnexus") || identical(data.source, "dragen")) {
    default_fmt  <- c("GT", "DP", "GQ", "AD")
    default_info <- c("DP", "AC", "AN", "MQ", "QD")

  } else {
    # unknown/other: import everything
    default_fmt  <- NULL
    default_info <- NULL
  }

  # INFO fields import control (markers.info)
  if (is.null(markers.info)) {
    markers.info.import <- if (is.null(default_info)) NULL else intersect(default_info, info.ids)
  } else {
    markers.info.import <- intersect(markers.info, info.ids)
  }
  if (!is.null(markers.info.import) && !length(markers.info.import)) {
    markers.info.import <- NULL
  }

  # FORMAT fields import control (vcf.metadata / overwrite.metadata)
  if (is.logical(vcf.metadata)) {
    if (vcf.metadata) {
      overwrite.metadata <- NULL       # import all FORMAT fields
    } else {
      overwrite.metadata <- "GT"       # only genotype
    }
  } else {
    if (is.null(vcf.metadata)) {
      overwrite.metadata <- default_fmt
    } else {
      overwrite.metadata <- vcf.metadata
      if (!"GT" %in% overwrite.metadata) {
        message("GT field always included in vcf.metadata")
        overwrite.metadata <- c("GT", overwrite.metadata)
      }
      vcf.metadata <- TRUE
    }
  }

  if (!is.null(overwrite.metadata)) {
    overwrite.metadata <- intersect(overwrite.metadata, fmt.ids)
    if (!length(overwrite.metadata)) {
      overwrite.metadata <- NULL
    }
  }

  # Preserve common structural-variant descriptors regardless of caller-specific
  # SNP defaults. These fields remain annotations; no structural variant is
  # reduced automatically to an alternate-allele dosage.
  sv.info <- intersect(
    c("SVTYPE", "END", "SVLEN", "CIPOS", "CIEND", "IMPRECISE",
      "MATEID", "EVENT"),
    info.ids
  )
  if (length(sv.info) && !is.null(markers.info.import)) {
    markers.info.import <- unique(c(markers.info.import, sv.info))
  }

  list(
    data.source        = data.source,
    vcf.source.raw     = vcf.source.raw,
    stacks.check       = stacks.check,
    check.header       = check.header,
    markers.info       = markers.info.import,
    overwrite.metadata = overwrite.metadata
  )
} # END check_header_source_vcf

.vcf_provenance_table <- function(
    file, data.source, source.raw, header, info.import, format.import
) {
  file.info <- suppressWarnings(file.info(file))
  checksum <- tryCatch(
    unname(tools::md5sum(file)), error = function(e) NA_character_
  )
  header.table <- header$header
  keep <- grepl(
    "source|reference|contig|command|version|gatk|bcftools|stacks|freebayes",
    tolower(header.table$id)
  )
  header.values <- if (any(keep)) {
    paste(
      paste0(header.table$id[keep], "=", header.table$value[keep]),
      collapse = "\n"
    )
  } else {
    NA_character_
  }
  tibble::tibble(
    FIELD = c(
      "input_file", "input_basename", "input_size_bytes", "input_mtime",
      "input_md5", "imported_at", "detected_caller", "vcf_source_raw",
      "info_fields_imported", "format_fields_imported", "header_provenance"
    ),
    VALUE = c(
      normalizePath(file, mustWork = FALSE),
      basename(file),
      as.character(file.info$size[1L]),
      as.character(file.info$mtime[1L]),
      checksum,
      format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      data.source,
      source.raw,
      if (is.null(info.import)) "all" else paste(info.import, collapse = ";"),
      if (is.null(format.import)) "all" else paste(format.import, collapse = ";"),
      header.values
    )
  )
}


# indexing_vcf -------------------------------------------------------
# detect_indexing------------------------------------------------------
#' @title Check and ensure that a VCF is bgzipped and indexed
#'
#' @description
#' Internal helpers used by \code{read_vcf()} to work with VCF files that
#' are suitable for parallel reading with \pkg{SeqArray}, i.e. bgzip-
#' compressed and Tabix-indexed.
#'
#' \code{detect_indexing()} checks whether a VCF file:
#' \itemize{
#'   \item is bgzip-compressed (\code{.vcf.gz});
#'   \item has an existing Tabix index (\code{.tbi} or \code{.csi});
#'   \item and that the index can be opened without error.
#' }
#'
#' \code{indexing_vcf()} ensures that a VCF file is bgzip-compressed and
#' indexed with Tabix. If the file is not \code{.vcf.gz}, it is compressed
#' with \code{Rsamtools::bgzip()}; if no index is found, it is created via
#' \code{Rsamtools::indexTabix()}.
#'
#' The typical workflow is to first call \code{detect_indexing()} and, if it
#' returns \code{TRUE}, to run \code{indexing_vcf()} to make the VCF
#' compatible with parallel chunked reading.
#'
#' @details
#' These functions are designed for internal use and are not exported.
#' \code{indexing_vcf()} emits user-friendly progress messages via \pkg{cli}
#' when compression or indexing is required, but remains quiet when files
#' are already compliant.
#'
#' @param vcf (character) Path to a VCF file. Can be plain text (\code{.vcf})
#'   or bgzipped (\code{.vcf.gz}).
#'
#' @return
#' \itemize{
#'   \item \code{detect_indexing()}: (logical) \code{TRUE} if the VCF needs
#'     compression and/or indexing (i.e. is not ready for parallel reading),
#'     \code{FALSE} if it is already bgzipped and indexed with a readable
#'     Tabix index.
#'   \item \code{indexing_vcf()}: (character) The path to the bgzipped and
#'     Tabix-indexed VCF.
#' }
#'
#' @rdname indexing_vcf
#' @keywords internal
#' @export

#' @examples
#' \dontrun{
#' if (detect_indexing(vcf)) {
#'   vcf <- indexing_vcf(vcf)
#' }
#' }
detect_indexing <- function(vcf) {
  # Not bgzipped => needs compression + index
  if (!grepl("\\.vcf\\.gz$", vcf, ignore.case = TRUE)) {
    return(TRUE)
  }

  tbi <- paste0(vcf, ".tbi")
  csi <- sub("\\.vcf\\.gz$", ".csi", vcf, ignore.case = TRUE)

  # No index file exists => needs index
  if (!file.exists(tbi) && !file.exists(csi)) {
    return(TRUE)
  }

  # Deeper test: is index readable?
  out <- tryCatch({
    suppressWarnings({
      rs <- Rsamtools::TabixFile(vcf)
      Rsamtools::open.TabixFile(rs)
      Rsamtools::close.TabixFile(rs)
    })
    FALSE  # index is fine
  }, error = function(e) TRUE) # index exists but broken

  out
} # End detect_indexing


# indexing_vcf---------------------------------------------------------
#' @rdname indexing_vcf
#' @keywords internal
#' @param verbose
#' Default: \code{verbose = TRUE}.
#'
#' @param bcftools.path
#' Default: \code{bcftools.path = "bcftools"}.
#'
#' @export
indexing_vcf <- function(vcf, bcftools.path = "bcftools", verbose = TRUE) {

  # bcftools is needed for compression, pruning and merge/index
  bcftools_require(bcftools.path = bcftools.path)

  bcftools.path <- Sys.which(bcftools.path)
  if (!nzchar(bcftools.path)) rlang::abort("bcftools not found on PATH.")
  bcftools.path <- normalizePath(path = bcftools.path, winslash = "/", mustWork = TRUE)
  vcf <- normalizePath(vcf, winslash = "/", mustWork = TRUE)

  has.gz  <- grepl("\\.vcf\\.gz$", vcf, ignore.case = TRUE)
  has.vcf <- grepl("\\.vcf$", vcf, ignore.case = TRUE)

  if (has.gz) {
    tmp.sorted <- sub("\\.vcf\\.gz$", ".sorted.vcf.gz", vcf, ignore.case = TRUE)
  } else if (has.vcf) {
    tmp.sorted <- sub("\\.vcf$", ".sorted.vcf.gz", vcf, ignore.case = TRUE)
  } else {
    rlang::abort("VCF filename must end with .vcf or .vcf.gz")
  }

  # sort VCF
  if (verbose) message("Sorting ", basename(vcf))

  sort.log   <- paste0(vcf, ".sort.log")

  res.sort <- bcftools_exec(
    bcftools.path = bcftools.path,
    args = c("sort", "-Oz", "-o", tmp.sorted, vcf),
    log.file = sort.log,
    label = "bcftools sort",
    verbose = FALSE,
    fail_on_status = FALSE
  )
  # check sorting
  if (!identical(res.sort$status, 0L)) {
    rlang::abort(
      paste0("bcftools sort failed on: ", basename(tmp.sorted), "\nSee log: ", basename(sort.log))
    )
  }


  # Final index (optional)

  # index ---------------------------------------------------

  if (verbose) message("Indexing VCF with tabix for parallel reading")
  index.log <- paste0(vcf, ".index.log")
  res.index.final <- bcftools_exec(
    bcftools.path  = bcftools.path,
    args           = c("index", "-t", tmp.sorted),
    log.file       = index.log,
    label          = "index_final",
    verbose        = FALSE,
    fail_on_status = FALSE
  )
  if (!identical(res.index.final$status, 0L)) {
    warning("bcftools index failed on final VCF; see log: ", basename(index.log), call. = FALSE)
  } else if (verbose) {
    if (verbose) message("Final VCF indexed with tabix: ", basename(tmp.sorted), ".tbi")
  }
  tmp.sorted
} # End indexing_vcf


# clean_vcf_markers_meta--------------------------------------------------------
#' @name clean_vcf_markers_meta
#' @rdname clean_vcf_markers_meta
#' @title title Clean and normalise markers metadata from a VCF import
# Internal helper used by \code{read_vcf()} to harmonise the markers metadata
# (\code{markers.meta}) coming from different VCF-producing pipelines
# (Stacks, ipyrad, PLINK, DArT VCF, FreeBayes, GATK, etc.).
# The function:
# \itemize{
#   \item normalises \code{CHROM}, \code{LOCUS}, \code{POS}, \code{COL},
#     and (optionally) \code{STRANDS};
#   \item detects and adjusts special cases (Stacks, ipyrad, PLINK, DArT VCF);
#   \item generates a unique \code{MARKERS} identifier and a sequential
#     \code{M_SEQ} index;
#   \item attaches reference and alternate alleles from the GDS.
# }
# It is designed for internal use in \pkg{genometranslator} and is not exported.
#' @param markers.meta A tibble/data.frame of markers metadata containing at
#'   least \code{VARIANT_ID}, \code{CHROM}, \code{LOCUS}, \code{POS}.
#' @param gds A SeqArray GDS object with the VCF data already imported.
#' @param data.source (character) A short tag describing the originating
#'   pipeline (e.g. \code{"Stacks"}, \code{"PLINK"}, \code{"ipyrad"},
#'   \code{"freeBayes"}). May be updated inside the function (e.g. to
#'   \code{"dart.vcf"} if the structure matches DArT VCF).
#' @param ref.genome (logical) Output of \code{detect_ref_genome()}, indicating
#'   whether the data were produced with a reference genome.
#' @param stacks.checks (logical) Whether to apply additional Stacks-specific
#'   adjustments when \code{ref.genome = FALSE}.
#' Default: \code{stacks.checks = FALSE}.
#' @param verbose (logical) Display messages during cleaning.
#'   Default: \code{verbose = TRUE}.
#'
#' @return A list with:
#' \itemize{
#'   \item \code{markers.meta}: cleaned tibble with harmonised fields;
#'   \item \code{data.source}: (possibly updated) data source tag;
#'   \item \code{detect.strand}: logical flag indicating whether strand info
#'     was detected from the LOCUS field.
#' }
#'
#' @keywords internal
#' @export
clean_vcf_markers_meta <- function(
    markers.meta,
    gds,
    data.source,
    ref.genome,
    stacks.checks = FALSE,
    verbose = TRUE
) {

  if (verbose) cli::cli_alert_success("Cleaning and normalizing markers metadata")

  # Stacks specific adjustments -------------------------------------------------
  if (!ref.genome) {
    if (stacks.checks) {
      markers.meta %<>%
        dplyr::mutate(
          LOCUS = CHROM,
          CHROM = "1",
          COL   = as.integer(POS) - 1L
        )
    } else {
      markers.meta %<>% dplyr::mutate(CHROM = "1")
    }
  }

  # ipyrad VCF ------------------------------------------------------------------
  if (stringi::stri_detect_fixed(str = data.source, pattern = "ipyrad")) {
    markers.meta %<>%
      dplyr::mutate(
        LOCUS = stringi::stri_replace_all_fixed(
          str           = CHROM,
          pattern       = "locus_",
          replacement   = "",
          vectorize_all = FALSE
        ),
        COL = as.integer(POS)
      )
  }

  # PLINK VCF -------------------------------------------------------------------
  if (stringi::stri_detect_fixed(str = data.source, pattern = "PLINK")) {
    markers.meta %<>%
      dplyr::mutate(
        LOCUS = as.integer(factor(x = CHROM)),
        COL   = 1L
      )
  }

  # GATK, platypus, freebayes, samtools: weird LOCUS handling ------------------
  weird.locus <- length(unique(markers.meta$LOCUS)) <= 1L
  if (weird.locus && !stacks.checks) {
    if (verbose) cli::cli_alert_info("LOCUS field empty... adding unique id instead")
    markers.meta$LOCUS <- markers.meta$VARIANT_ID
  }

  # VCF: LOCUS cleaning and strands detection ----------------------------------
  # Use LOCUS by name instead of column index to avoid fragile [1,3] usage.
  locus.first <- markers.meta$LOCUS[1]

  if (!is.na(locus.first) && isTRUE(unique(stringi::stri_detect_fixed(
    str     = locus.first,
    pattern = c("|", "-", ":", ">")
  )))) {
    data.source <- "dart.vcf"
    update_genome_gds(gds = gds, node.name = "data.source", value = data.source)
  }

  if (data.source != "dart.vcf" &&
      !is.na(locus.first) &&
      stringi::stri_detect_regex(str = locus.first, pattern = "[^[:alnum:]]+")) {

    locus.sep <- unique(
      stringi::stri_extract_all_regex(
        str            = locus.first,
        pattern        = "[^a-zA-Z0-9-+-]",
        omit_no_match  = TRUE
      )[[1]]
    )

    markers.meta <- suppressWarnings(
      tidyr::separate(
        data   = markers.meta,
        col    = LOCUS,
        into   = c("LOCUS", "COL", "STRANDS"),
        sep    = locus.sep,
        extra  = "drop",
        fill   = "warn",
        remove = TRUE,
        convert = TRUE
      )
    )

    if (anyNA(markers.meta$STRANDS)) {
      markers.meta$STRANDS <- NA_character_
    }
    locus.sep <- NULL

    detect.strand <- any(stringi::stri_detect_fixed(
      str     = unique(markers.meta$STRANDS),
      pattern = "+"
    ))
    if (anyNA(detect.strand)) detect.strand <- FALSE

  } else {
    detect.strand <- FALSE
  }

  # VCF: DArT LOCUS cleaning ---------------------------------------------------
  if (identical(data.source, "dart.vcf")) {
    markers.meta %<>%
      dplyr::mutate(
        CHROM = stringi::stri_replace_all_fixed(
          str           = CHROM,
          pattern       = ".",
          replacement   = "denovo",
          vectorize_all = FALSE
        ),
        POS = stringi::stri_replace_na(str = POS, replacement = "50"),
        COL = stringi::stri_extract_first_regex(
          str     = LOCUS,
          pattern = "[-][0-9]+[\\:]"
        ),
        COL = stringi::stri_replace_all_fixed(
          str           = COL,
          pattern       = c("-", ":"),
          replacement   = c("", ""),
          vectorize_all = FALSE
        ),
        COL   = as.integer(COL),
        LOCUS = stringi::stri_extract_first_regex(
          str     = LOCUS,
          pattern = "^[0-9]+"
        ),
        LOCUS = stringi::stri_join(LOCUS, POS, sep = "_"),
        POS   = COL
      )
  }

  # Generate MARKERS column and fix types --------------------------------------
  markers.meta %<>%
    dplyr::mutate(
      dplyr::across(
        .cols = c(LOCUS, POS),
        .fns  = clean_markers_names
      )
    ) %>%
    dplyr::mutate(
      MARKERS = make_marker_id(CHROM, LOCUS, POS),
      REF     = SeqArray::seqGetData(gdsfile = gds, var.name = "$ref"),
      ALT     = SeqArray::seqGetData(gdsfile = gds, var.name = "$alt")
    )

  # PLINK file with duplicate MARKERS (ISOFORM-like tags) ----------------------
  dup.markers <- length(markers.meta$MARKERS) - length(unique(markers.meta$MARKERS))
  if (dup.markers > 0L) {
    cli::cli_alert_info("\nNumber of duplicate MARKERS id: {dup.markers}")
    cli::cli_alert_info("Adding integer to differentiate")

    markers.meta %<>%
      dplyr::arrange(MARKERS) %>%
      dplyr::mutate(MARKERS_NEW = MARKERS) %>%
      dplyr::group_by(MARKERS_NEW) %>%
      dplyr::mutate(
        MARKERS = stringi::stri_join(MARKERS, seq_len(dplyr::n()), sep = "_")
      ) %>%
      dplyr::ungroup() %>%
      dplyr::select(-MARKERS_NEW)
  }

  # strip markers meta, here we could think of using variant id but let's wait.
  markers.meta %<>%
    dplyr::mutate(
      M_SEQ = as.integer(factor(x = MARKERS, levels = unique(MARKERS)))
    )

  list(
    markers.meta   = markers.meta,
    data.source    = data.source,
    detect.strand  = detect.strand
  )
} # End clean_vcf_markers_meta

# filter_vcf_filter_column------------------------------------------------------
#' @title Filter markers based on the VCF FILTER column
#'
# Internal helper used by \code{read_vcf()} to synchronise radiator's
# \code{FILTERS} field with the VCF \code{FILTER} annotation.
#
# If the VCF contains more than one distinct FILTER value, markers with
# FILTER != "PASS" (e.g., low quality, failed filters, etc.) are tagged in
# radiator as:
# \itemize{
#   \item \code{"vcf filter column"} in \code{FILTERS}
# }
#
# The function updates both \code{markers.meta} inside the GDS and the
# \code{filters.parameters} tracking object.

#' @param gds A SeqArray GDS object containing the imported VCF.
#' @param markers.meta The current markers metadata tibble (from radiator).
#' @param filters.parameters The filters.parameters object to update.
#' @param path.folder Path to the filtering results folder.
#' @param file.date Character string used for naming result files.
#' @param verbose (logical) Verbosity.
#'
#' Default: \code{verbose = TRUE}.
#' @return A list with:
#' \itemize{
#'   \item \code{markers.meta}: updated tibble;
#'   \item \code{filters.parameters}: updated parameters object.
#' }
#' @name filter_vcf_filter_column
#' @rdname filter_vcf_filter_column
#' @keywords internal
#' @export
filter_vcf_filter_column <- function(
    gds,
    markers.meta,
    filters.parameters,
    path.folder,
    file.date,
    verbose = TRUE
) {

  # Extract FILTER column from VCF ---------------------------------------------
  filter.vcf <- tibble::tibble(
    FILTER_VCF = SeqArray::seqGetData(gds, "annotation/filter")
  ) %>%
    dplyr::bind_cols(
      markers.meta %>%
        dplyr::filter(FILTERS == "whitelist") %>%
        dplyr::select(VARIANT_ID)
    )

  filter.check.unique <- unique(filter.vcf$FILTER_VCF)

  # If all markers have same FILTER: nothing to do -----------------------------
  if (length(filter.check.unique) <= 1) {
    return(list(
      markers.meta = markers.meta,
      filters.parameters = filters.parameters
    ))
  }

  # Otherwise apply VCF FILTER --------------------------------------------------
  message("Filtering markers based on VCF FILTER column")

  filter.vcf %<>% dplyr::filter(FILTER_VCF != "PASS")

  markers.meta %<>%
    dplyr::mutate(
      FILTERS = dplyr::if_else(
        VARIANT_ID %in% filter.vcf$VARIANT_ID,
        "vcf filter column",
        FILTERS
      )
    )

  # Save updated markers.meta into GDS -----------------------------------------
  update_genome_gds(
    gds       = gds,
    node.name = "markers.meta",
    value     = markers.meta,
    sync      = TRUE
  )

  # Update filters.parameters ---------------------------------------------------
  filters.parameters <- genome_parameters(
    generate      = FALSE,
    initiate      = FALSE,
    update        = TRUE,
    parameter.obj = filters.parameters,
    data          = gds,
    filter.name   = "vcf filter column",
    param.name    = "PASS or not",
    path.folder   = path.folder,
    file.date     = file.date,
    verbose       = verbose
  )

  genome_results_message(
    rad.message = stringi::stri_join("\nFilter vcf filter column: PASS or not"),
    filters.parameters,
    internal = TRUE,
    verbose
  )

  # Cleanup + return -----------------------------------------------------------
  return(list(
    markers.meta = markers.meta,
    filters.parameters = filters.parameters
  ))
}#END filter_vcf_filter_column

# filter_duplicated_markers_strands---------------------------------------------
#' @title Filter duplicated SNPs on different strands (+/-)
#
# Internal helper used by \code{read_vcf()} to detect and optionally filter
# duplicated SNPs that appear on different strands (e.g. + / -) at the same
# genomic position.
#
# When \code{detect.strand = TRUE}, the function:
# \itemize{
#   \item identifies duplicated SNPs by \code{CHROM} and \code{POS};
#   \item depending on \code{filter.strands}, either keeps both, blacklists
#     all, or uses a "best.stats" rule based on missingness and minor allele
#     count (MAC);
#   \item updates \code{markers.meta\$FILTERS} for pruned markers;
#   \item writes blacklist/whitelist TSV files;
#   \item updates the GDS and \code{filters.parameters}.
# }
#'
#' @param gds A SeqArray GDS object.
#' @param markers.meta Tibble of markers metadata (must include \code{VARIANT_ID},
#'   \code{MARKERS}, \code{CHROM}, \code{LOCUS}, \code{POS}, \code{FILTERS}).
#' @param filters.parameters The filters.parameters tracking object.
#' @param path.folder Path to the main filtering folder.
#' @param file.date Character string used in filenames.
#' @param filter.strands (character) Strategy to handle duplicated strands:
#'   \itemize{
#'     \item \code{"keep.both"} - detect but do not filter;
#'     \item \code{"blacklist"} - blacklist all duplicated markers;
#'     \item \code{"best.stats"} - select markers based on missingness and MAC
#'       (see details in code) and blacklist them (current behaviour).
#'   }
#' Default: \code{filter.strands = c("keep.both", "blacklist", "best.stats")}.
#' @param detect.strand (logical) Whether strand information was detected in
#'   \code{LOCUS} / \code{STRANDS}. If \code{FALSE}, the function returns
#'   without modification.
#' Default: \code{detect.strand = FALSE}.
#' @param parallel.core (integer) Number of cores to use for
#'   \code{SeqArray::seqAlleleCount()} and \code{SeqArray::seqMissing()} when
#'   \code{filter.strands = "best.stats"}.
#' Default: \code{parallel.core = 1L}.
#' @param internal (logical) Passed to the internal results-message helper and
#'   \code{genome_parameters()}.
#' Default: \code{internal = TRUE}.
#' @param verbose (logical) Verbosity of messages.
#'
#' Default: \code{verbose = TRUE}.
#' @return A list with:
#' \itemize{
#'   \item \code{markers.meta}: updated tibble;
#'   \item \code{filters.parameters}: updated parameters object.
#' }
#'
#' @keywords internal
#' @name filter_duplicated_markers_strands
#' @rdname filter_duplicated_markers_strands
#' @export
filter_duplicated_markers_strands <- function(
    gds,
    markers.meta,
    filters.parameters,
    path.folder,
    file.date,
    filter.strands = c("keep.both", "blacklist", "best.stats"),
    detect.strand = FALSE,
    parallel.core = 1L,
    internal = TRUE,
    verbose = TRUE
) {

  filter.strands <- match.arg(filter.strands)

  # If no strand information, nothing to do ------------------------------------
  if (!detect.strand) {
    return(list(
      markers.meta       = markers.meta,
      filters.parameters = filters.parameters
    ))
  }

  # Identify duplicated SNPs on different strands ------------------------------
  blacklist.strands <- markers.meta %>%
    dplyr::distinct(VARIANT_ID, MARKERS, CHROM, LOCUS, POS) %>%
    dplyr::group_by(CHROM, POS) %>%
    dplyr::mutate(n = dplyr::n()) %>%
    dplyr::ungroup() %>%
    dplyr::filter(n > 1L) %>%
    dplyr::select(-n) %>%
    dplyr::distinct(CHROM, POS, .keep_all = TRUE)

  if (nrow(blacklist.strands) == 0L) {
    return(list(
      markers.meta       = markers.meta,
      filters.parameters = filters.parameters
    ))
  }

  if (verbose) {
    cli::cli_alert_warning("Detected {nrow(blacklist.strands)} duplicate SNPs on different strands (+/-)")
    cli::cli_alert_info("    By default radiator prunes those SNPs")
    cli::cli_alert_info("    To change this behavior, use argument: filter.strands")
  }

  if (filter.strands == "keep.both") {
    message("Keeping both duplicated markers")
    return(list(
      markers.meta       = markers.meta,
      filters.parameters = filters.parameters
    ))
  }

  # filter.strands == "best.stats" ---------------------------------------------
  if (filter.strands == "best.stats") {

    # backup full variant vector
    variant.bk <- markers.meta$VARIANT_ID

    # restrict GDS to duplicated variants
    sync_gds(gds = gds, variant.id = blacklist.strands$VARIANT_ID)

    blacklist.strands <- SeqArray::seqAlleleCount(
      gdsfile    = gds,
      ref.allele = NULL,
      parallel   = parallel.core
    ) %>%
      unlist() %>%
      matrix(
        data    = .,
        nrow    = nrow(blacklist.strands),
        ncol    = 2,
        byrow   = TRUE,
        dimnames = list(
          rownames = blacklist.strands$VARIANT_ID,
          colnames = c("REF_COUNT", "ALT_COUNT")
        )
      ) %>%
      tibble::as_tibble(rownames = "VARIANT_ID") %>%
      tibble::add_column(
        .data  = .,
        MARKERS = blacklist.strands$MARKERS,
        CHROM   = blacklist.strands$CHROM,
        POS     = blacklist.strands$POS,
        MISSING_PROP = SeqArray::seqMissing(
          gdsfile    = gds,
          per.variant = TRUE,
          parallel   = parallel.core
        ),
        .after = 1
      ) %>%
      dplyr::mutate(
        MAC = dplyr::if_else(ALT_COUNT < REF_COUNT, ALT_COUNT, REF_COUNT),
        ALT_COUNT = NULL,
        REF_COUNT = NULL
      ) %>%
      dplyr::group_by(CHROM, POS) %>%
      dplyr::filter(MISSING_PROP == max(MISSING_PROP)) %>%  # current behaviour
      dplyr::filter(MAC == min(MAC)) %>%                    # current behaviour
      dplyr::ungroup() %>%
      dplyr::arrange(CHROM, POS) %>%
      dplyr::distinct(CHROM, POS, .keep_all = TRUE) %>%
      dplyr::select(MARKERS)

    # restore original variant selection in GDS
    sync_gds(gds = gds, variant.id = variant.bk, verbose = FALSE)
  }

  # filter.strands == "blacklist" ----------------------------------------------
  if (filter.strands == "blacklist") {
    blacklist.strands %<>% dplyr::distinct(MARKERS)
  }

  # If we are here, we are blacklisting something -----------------------------
  if (nrow(blacklist.strands) == 0L) {
    return(list(
      markers.meta       = markers.meta,
      filters.parameters = filters.parameters
    ))
  }

  # Create folder for blacklist/whitelist --------------------------------------
  path.folder.strands <- tgbase::generate_folder(
    folder  = "filter_duplicated_markers",
    path.folder = path.folder,
    internal    = FALSE,
    file.date   = file.date,
    verbose     = verbose
  )

  # Save blacklist -------------------------------------------------------------
  blacklist.strands %<>%
    dplyr::mutate(FILTER = "filter.strands")

  tgbase::write_tgbase_tsv(
    data          = blacklist.strands,
    path.folder   = path.folder.strands,
    filename      = "blacklist.duplicated.markers.strands",
    date          = TRUE,
    internal      = FALSE,
    write.message = "standard",
    verbose       = FALSE
  )

  # Update markers.meta --------------------------------------------------------
  markers.meta %<>%
    dplyr::mutate(
      FILTERS = dplyr::if_else(
        MARKERS %in% blacklist.strands$MARKERS,
        "filter.strands",
        FILTERS
      )
    )

  tgbase::write_tgbase_tsv(
    data          = dplyr::filter(markers.meta, FILTERS == "whitelist"),
    path.folder   = path.folder.strands,
    filename      = "whitelist.duplicated.markers.strands",
    date          = TRUE,
    internal      = FALSE,
    write.message = "standard",
    verbose       = FALSE
  )

  # Update GDS ------------------------------------------------------------------
  update_genome_gds(
    gds       = gds,
    node.name = "markers.meta",
    value     = markers.meta,
    sync      = TRUE
  )

  # Update filters.parameters ---------------------------------------------------
  filters.parameters <- genome_parameters(
    generate      = FALSE,
    initiate      = FALSE,
    update        = TRUE,
    parameter.obj = filters.parameters,
    data          = gds,
    filter.name   = "filter duplicated markers on different strands",
    param.name    = "filter.strands",
    values        = filter.strands,
    path.folder   = path.folder,
    file.date     = file.date,
    internal      = internal,
    verbose       = verbose
  )

  # Results message ------------------------------------------------------------
  genome_results_message(
    rad.message = stringi::stri_join(
      "Filter duplicated markers on different strands: ",
      filter.strands
    ),
    filters.parameters,
    internal,
    verbose
  )

  list(
    markers.meta       = markers.meta,
    filters.parameters = filters.parameters
  )
} #END filter_duplicated_markers_strands

# filter_haplotype_format ------------------------------------------------------
#' @title Filter non-biallelic / haplotype-style variants in a radiator GDS
#'
# description
# Internal helper used by \code{read_vcf()} and related workflows to detect and
# blacklist variants that are not simple biallelic SNPs.
#
# The function:
# \itemize{
#   \item re-imports \code{markers.meta} from the radiator node;
#   \item identifies clean biallelic SNPs as:
#     \itemize{
#       \item \code{REF_LEN == 1},
#       \item \code{ALT_LEN == 1},
#       \item \code{ALT} has no comma (single ALT allele);
#     }
#   \item blacklists all variants that are \emph{not} biallelic SNPs
#     (haplotypes, INDELs, multi-ALT sites, etc.);
#   \item updates \code{markers.meta$FILTERS}, the GDS, a blacklist file, and a
#     whitelist of remaining biallelic markers;
#   \item updates \code{filters.parameters} with the \code{filter_haplotype_format}
#     step.
# }
#
# When \code{filter.haplotype.format = FALSE}, the function only re-imports
# and returns \code{markers.meta} and leaves \code{filters.parameters} untouched.

#' @param gds
#' A radiator GDS object (\code{SeqVarGDSClass}) with a \code{/radiator/markers.meta}
#' node containing at least \code{MARKERS}, \code{REF} and \code{ALT}.
#'
#' @param filters.parameters
#' The current filter-parameter object generated by \code{genome_parameters()}.
#'
#' @param path.folder (character)
#' Root folder used to store filter outputs.
#'
#' @param file.date (character)
#' Timestamp string (e.g. \code{"20251203@1919"}) used in filenames.
#'
#' @param filter.haplotype.format (logical)
#' Activate or deactivate this filter.
#' Default: \code{filter.haplotype.format = FALSE}.
#'
#' @param internal (logical)
#' Indicate if the function is called internally by other radiator functions,
#' used for controlling side-effect messages and paths.
#' Default: \code{internal = TRUE}.
#'
#' @param verbose (logical)
#' When \code{TRUE}, the function prints messages about detected haplotypes and
#' written files.
#' Default: \code{verbose = TRUE}.
#'
#' @return
#' A list with:
#' \itemize{
#'   \item \code{markers.meta} - updated markers metadata tibble;
#'   \item \code{filters.parameters} - updated filter-parameter object.
#' }
#'
#' @name filter_haplotype_format
#' @rdname filter_haplotype_format
#' @keywords internal
#' @export
filter_haplotype_format <- function(
    gds,
    filters.parameters,
    path.folder,
    file.date,
    filter.haplotype.format = FALSE,
    internal = TRUE,
    verbose = TRUE
) {

  # If filter is disabled, just return current markers.meta + filters.parameters
  if (!isTRUE(filter.haplotype.format)) {
    markers.meta <- genometranslator::extract_markers_metadata(gds = gds)
    return(list(
      markers.meta       = markers.meta,
      filters.parameters = filters.parameters
    ))
  }

  # Re-import full markers.meta from radiator node -----------------------------
  markers.meta <- genometranslator::extract_markers_metadata(gds = gds)

  # Identify non-biallelic / haplotype-style variants -------------------------
  # Logic for "true" biallelic SNP:
  #   - REF length == 1
  #   - ALT length == 1
  #   - ALT has no comma (single ALT allele)
  # Everything else is blacklisted.
  blacklist.multiallelic <- genometranslator::extract_markers_metadata(
    gds       = gds,
    whitelist = TRUE
  ) %>%
    dplyr::mutate(
      REF_LEN   = stringi::stri_length(str = REF),
      ALT_LEN   = stringi::stri_length(str = ALT),
      ALT_MULTI = stringi::stri_detect_fixed(ALT, ","), # multi-allelic ALT
      IS_SNP    = REF_LEN == 1L & ALT_LEN == 1L & !ALT_MULTI
    ) %>%
    dplyr::filter(!IS_SNP)

  n.snp.m <- nrow(blacklist.multiallelic)

  if (n.snp.m > 0L) {

    if (verbose) {
      message("\nDetected ", n.snp.m,
              " non-biallelic markers (haplotypes / multi-ALT / INDELs)")
      message("blacklisting non-biallelic variants")
    }

    # Folders ------------------------------------------------------------------
    path.folder.biallelic <- tgbase::generate_folder(
      folder  = "filter_haplotype_format",
      path.folder = path.folder,
      internal    = FALSE,
      file.date   = file.date,
      verbose     = verbose
    )

    # Blacklist table ----------------------------------------------------------
    blacklist.multiallelic %<>%
      dplyr::mutate(FILTER = "filter.haplotype.format")

    tgbase::write_tgbase_tsv(
      data          = blacklist.multiallelic,
      path.folder   = path.folder.biallelic,
      filename      = "blacklist.haplotype.markers",
      date          = TRUE,
      internal      = FALSE,
      write.message = "standard",
      verbose       = verbose
    )

    # Update markers.meta FILTERS ----------------------------------------------
    markers.meta %<>%
      dplyr::mutate(
        FILTERS = dplyr::if_else(
          MARKERS %in% blacklist.multiallelic$MARKERS,
          "filter.haplotype.format",
          FILTERS
        )
      )

    # Whitelist of remaining biallelic markers --------------------------------
    tgbase::write_tgbase_tsv(
      data          = dplyr::filter(markers.meta, FILTERS == "whitelist"),
      path.folder   = path.folder.biallelic,
      filename      = "whitelist.biallelic.markers",
      date          = TRUE,
      internal      = FALSE,
      write.message = "standard",
      verbose       = verbose
    )

    # Update GDS ---------------------------------------------------------------
    update_genome_gds(
      gds       = gds,
      node.name = "markers.meta",
      value     = markers.meta,
      sync      = TRUE
    )

    # Update filters.parameters ------------------------------------------------
    filters.parameters <- genome_parameters(
      generate      = FALSE,
      initiate      = FALSE,
      update        = TRUE,
      parameter.obj = filters.parameters,
      data          = gds,
      filter.name   = "filter_haplotype_format",
      param.name    = "filter.haplotype.format",
      values        = "TRUE",
      path.folder   = path.folder,
      file.date     = file.date,
      internal      = internal,
      verbose       = verbose
    )

    # Results message ----------------------------------------------------------
    genome_results_message(
      rad.message = stringi::stri_join(
        "\nFilter haplotype format: ",
        filter.haplotype.format
      ),
      filters.parameters,
      internal,
      verbose
    )
  } else {
    if (verbose) {
      message("\nNo non-biallelic / haplotype-style markers detected")
    }
  }

  # Return updated markers.meta and filters.parameters -------------------------
  list(
    markers.meta       = markers.meta,
    filters.parameters = filters.parameters
  )
} # End filter_haplotype_format

# vcf_strata -------------------------------------------------------------------
#' @name vcf_strata
#' @title Join stratification metadata to a VCF (population-aware VCF)
#' @description Include stratification metadata, e.g. population-level information,
#' to the \code{FORMAT} field of a VCF file.
#' @param data A VCF file

#' @param strata (optional) A tab delimited file at least 2 columns
#' with header:
#' \code{INDIVIDUALS} and \code{STRATA}.
#' The \code{STRATA} and any other columns can be any hierarchical grouping.
#' Supply a sample metadata table as described in [read_strata()].

#' @param filename (optional) The file name for the modifed VCF,
#' written to the working directory. Default: \code{filename = NULL} will make a
#' custom filename with data and time.

#' Default: \code{filename = NULL}.
#' @export
#' @rdname vcf_strata

#' @return A VCF file in the working directory with new \code{FORMAT} field(s)
#' correponding to the strata column(s).

#' @seealso
#' \href{https://vcftools.github.io}{VCF web page}
#'
#' \href{VCF specification page}{https://vcftools.github.io/specs.html}

#' @references Danecek P, Auton A, Abecasis G et al. (2011)
#' The variant call format and VCFtools.
#' Bioinformatics, 27, 2156-2158.

#' @author Thierry Gosselin \email{thierrygosselin@@icloud.com}
#' @keywords internal


vcf_strata <- function(data, strata, filename = NULL) {
  # data <- "batch_1.vcf"
  # strata <- "strata.sturgeon.12pop.tsv"
  # filename <- NULL
  # data <- "example_vcf2dadi_ferchaud_2015.vcf"
  # strata <- "strata.stickleback.tsv"

  cat("#######################################################################\n")
  cat("######################### radiator: vcf_strata ##########################\n")
  cat("#######################################################################\n")

  # Checking for missing and/or default arguments ******************************
  if (missing(data)) rlang::abort("Input file missing")
  if (missing(strata)) rlang::abort("Strata file missing")

  # import the first 50 lines
  quick.scan <- readr::read_lines(file = data, n_max = 75)

  # Function to detect where CHROM line starts
  detect_vcf_header <- function(x) {
    stringi::stri_detect_fixed(str = x, pattern = "CHROM", negate = FALSE)
  }

  # Detect the index
  max.vcf.header <- purrr::detect_index(.x = quick.scan, .p = detect_vcf_header) - 1

  # import VCF header and add a row containing the new format field
  vcf.header <- readr::read_delim(file = data, n_max = max.vcf.header, col_names = "VCF_HEADER", delim = "\n")

  # import the vcf file, no filters etc.
  message("Importing the VCF file")
  input <- data.table::fread(
    input = data,
    sep = "\t",
    stringsAsFactors = FALSE,
    header = TRUE,
    skip = "CHROM",
    showProgress = TRUE,
    verbose = FALSE
  ) %>%
    tibble::as_tibble()

  # transform in long format
  input  %<>%
    tgbase::trans_long(
      x = .,
      cols = c("#CHROM", "POS", "ID",  "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"),
      names_to = "INDIVIDUALS",
      values_to = "FORMAT_ID",
      variable_factor = FALSE
    ) %>%
    dplyr::mutate(
      INDIVIDUALS = stringi::stri_replace_all_fixed(
        str = INDIVIDUALS,
        pattern = c("_", ":"),
        replacement = c("-", "-"),
        vectorize_all = FALSE)
    )

  # population levels and strata  ---------------------------------------------
  message("Importing the strata file")
  if (is.vector(strata)) {
    # message("strata file: yes")
    number.columns.strata <- max(utils::count.fields(strata, sep = "\t"))
    col.types <- stringi::stri_join(rep("c", number.columns.strata), collapse = "")
    strata.df <- readr::read_tsv(file = strata, col_names = TRUE, col_types = col.types) %>%
      dplyr::rename(POP_ID = STRATA)
  } else {
    # message("strata object: yes")
    colnames(strata) <- stringi::stri_replace_all_fixed(
      str = colnames(strata),
      pattern = "STRATA",
      replacement = "POP_ID",
      vectorize_all = FALSE
    )
    strata.df <- strata
  }

  strata.number <- length(strata.df) - 1
  strata.colnames <- purrr::discard(.x = colnames(strata.df), .p = colnames(strata.df) %in% "INDIVIDUALS")

  # Replace unwanted whitespace pattern in the strata
  strata.df <- strata.df %>%
    dplyr::mutate(
      INDIVIDUALS = stringi::stri_replace_all_fixed(
        str = INDIVIDUALS,
        pattern = c("_", ":"),
        replacement = c("-", "-"),
        vectorize_all = FALSE
      ),
      POP_ID = stringi::stri_replace_all_fixed(
        str = POP_ID,
        pattern = " ",
        replacement = "_",
        vectorize_all = FALSE
      )
    )


  # Join strata to input and merge strata column to FORMAT field
  message("Joining the strata to the VCF into new field format...")
  input <- input %>%
    dplyr::left_join(strata.df, by = "INDIVIDUALS") %>%
    tidyr::unite_(
      data = .,
      col = "FORMAT_ID",
      from = c("FORMAT_ID", strata.colnames),
      sep = ":",
      remove = TRUE
    ) %>%
    tgbase::trans_wide(
      x = .,
      formula = "`#CHROM` + POS + ID +  REF + ALT + QUAL + FILTER + INFO + FORMAT ~ INDIVIDUALS",
      values_from = "FORMAT_ID") %>%
    dplyr::mutate(
      FORMAT = stringi::stri_join(
        FORMAT,
        stringi::stri_join(strata.colnames, collapse = ":"),
        sep = ":",
        collapse = NULL
      )
    )

  # Filename ------------------------------------------------------------------
  message("Writing to the working directory...")
  if (is.null(filename)) {
    # Get date and time to have unique filenaming
    file.date <- stringi::stri_replace_all_fixed(Sys.time(), pattern = " EDT", replacement = "", vectorize_all = FALSE)
    file.date <- stringi::stri_replace_all_fixed(file.date, pattern = c("-", " ", ":"), replacement = c("", "@", ""), vectorize_all = FALSE)
    file.date <- stringi::stri_sub(file.date, from = 1, to = 13)
    filename <- stringi::stri_join("radiator_vcf_file_", file.date, ".vcf")
  } else {
    filename <- stringi::stri_join(filename, ".vcf")
  }
  # File format ----------------------------------------------------------------
  # write_delim(x = data_frame("##fileformat=VCFv4.2"), file = filename, delim = " ", append = FALSE, col_names = FALSE)
  vcf.header[1,] <- "##fileformat=VCFv4.3"

  # File date ------------------------------------------------------------------
  file.date <- stringi::stri_replace_all_fixed(Sys.Date(), pattern = "-", replacement = "")
  file.date <- stringi::stri_join("##fileDate=", file.date, sep = "")
  # write_delim(x = data_frame(file.date), file = filename, delim = " ", append = TRUE, col_names = FALSE)
  vcf.header[2,] <- file.date

  # Source ---------------------------------------------------------------------
  # write_delim(x = data_frame(stringi::stri_join("##source=radiator_v.", utils::packageVersion("radiator"))), file = filename, delim = " ", append = TRUE, col_names = FALSE)
  # vcf.header[3,] <- stringi::stri_replace_all_fixed(str = vcf.header[3,], pattern = '"', replacement = "", vectorize_all = FALSE)
  # vcf.header[3,]<- stringi::stri_join(vcf.header[3,], "and radiator v.", utils::packageVersion("radiator"))

  # New FORMAT -----------------------------------------------------------------
  for (i in strata.colnames) {
    vcf.header <- tibble::add_row(
      .data = vcf.header,
      VCF_HEADER = stringi::stri_join(
        "##FORMAT=<ID=", i, ',Number=1,Type=Character,Description="New strata",Source="genometranslator",Version="', utils::packageVersion("genometranslator"), '">')
    )
  }
  # VCF HEADER  ------------------------------------------------------------------
  utils::write.table(x = vcf.header, file = filename, sep = " ", append = FALSE, col.names = FALSE, quote = FALSE, row.names = FALSE)

  # Write the data   -------------------------------------------------------------
  suppressWarnings(readr::write_tsv(x = input, file = filename, append = TRUE, col_names = TRUE))

  cat("############################## completed ##############################\n")
}#vcf_strata



# bcftools helpers -------------------------------------------------------------

#' @title Check that bcftools is available
#' @description
#' Internal helper that checks whether \code{bcftools} can be executed.
#' It runs \code{bcftools.path --version} and errors if the command fails.
#'
#' @param bcftools.path (character)
#' Path or name of the \code{bcftools} executable.
#' Default: \code{bcftools.path = "bcftools"}.
#'
#' @export
#' @keywords internal
bcftools_require <- function(bcftools.path = "bcftools") {
  ok <- tryCatch(
    {
      res <- sys::exec_internal(bcftools.path, "--version")
      identical(res$status, 0L)
    },
    error = function(e) FALSE
  )

  if (!ok) {
    rlang::abort(
      stringi::stri_join(
        "bcftools not found or not executable. Check `bcftools.path` (\"",
        bcftools.path, "\")."
      )
    )
  }

  invisible(TRUE)
} # end bcftools_require


#' @title Run a bcftools command and log stderr
#' @description
#' Internal helper around \code{sys::exec_internal()} that:
#' \itemize{
#'   \item runs \code{bcftools.path} with the supplied \code{args},
#'   \item appends stderr to a log file (if provided),
#'   \item optionally aborts on non-zero exit status.
#' }
#'
#' @param bcftools.path (character) Path or name of the \code{bcftools} executable.
#' @param args (character) Vector of arguments passed to bcftools.
#' @param log.file (optional, character) Path to a log file. If not \code{NULL},
#' stderr is appended to this file with a small header.
#' Default: \code{log.file = NULL}.
#' @param label (optional, character) Short label used in the log header.
#' Default: \code{label = NULL}.
#' @param verbose (logical) If \code{TRUE}, the constructed command line is printed.
#' Default: \code{verbose = TRUE}.
#' @param fail_on_status (logical) If \code{TRUE} (default), a non-zero exit
#' status triggers an error. If \code{FALSE}, the status is returned invisibly.
#'
#' Default: \code{fail_on_status = TRUE}.
#' @return
#' Invisibly returns a list with:
#' \itemize{
#'   \item \code{status} - exit status (integer),
#'   \item \code{stdout} - character scalar with STDOUT,
#'   \item \code{stderr} - character scalar with STDERR.
#' }
#' @export
#' @keywords internal
bcftools_exec <- function(
    bcftools.path,
    args,
    log.file       = NULL,
    label          = NULL,
    verbose        = TRUE,
    fail_on_status = TRUE
) {
  if (verbose) {
    cmd.pretty <- paste(c(bcftools.path, args), collapse = " ")
    message("bcftools cmd", if (!is.null(label)) paste0(" [", label, "]"), ":\n  ", cmd.pretty)
    if (!is.null(log.file)) message("Log \u2192 ", log.file)
  }

  res <- sys::exec_internal(bcftools.path, args)

  stdout_txt <- rawToChar(res$stdout)
  stderr_txt <- rawToChar(res$stderr)

  if (!is.null(log.file) && nzchar(stderr_txt)) {
    cat(
      "## ", if (!is.null(label)) label else "bcftools",
      " @ ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n",
      stderr_txt, "\n",
      file   = log.file,
      append = TRUE,
      sep    = ""
    )
  }

  if (fail_on_status && !identical(res$status, 0L)) {
    msg <- paste0(
      "bcftools command failed",
      if (!is.null(label)) paste0(" [", label, "]") else "",
      ".",
      if (!is.null(log.file)) paste0(" See log: ", log.file) else "",
      if (nzchar(stderr_txt)) paste0("\n\nbcftools stderr:\n", stderr_txt) else ""
    )
    rlang::abort(msg)
  }

  invisible(list(
    status = res$status,
    stdout = stdout_txt,
    stderr = stderr_txt
  ))
} # end bcftools_exec

# internal ---------------------------------------------------------------------

# Record classification is independent of allele frequencies in selected samples.
# An ALT-bearing record may become monomorphic after sample selection.
.vcf_site_types <- function(alleles) {
  vapply(strsplit(alleles, ",", fixed = TRUE), function(a) {
    if (any(a %in% c("<NON_REF>", "<*>"))) return("GVCF_REFERENCE")
    if (any(grepl("<|>|\\*|\\[|\\]", a))) return("SYMBOLIC")
    if (length(a) >= 1L && a[1L] %in% c("A", "C", "G", "T") &&
        (length(a) == 1L || all(a[-1L] %in% c("", "."))))
      return("INVARIANT_RECORD")
    if (length(a) >= 2L && all(a %in% c("A", "C", "G", "T")))
      return("SNP")
    "OTHER"
  }, character(1), USE.NAMES = FALSE)
}

#' Write VCF or BCF
#'
#' @description Export selected GDS genotypes as VCF text, BGZF-compressed VCF,
#' or binary BCF. The filename extension selects the encoding. Legacy tidy
#' genotype tables remain supported through the existing GT-only translator.
#' @param data An open SeqVarGDSClass, GDS filepath, or legacy tidy genotype table.
#' @param strata Legacy tidy-table option to include population information.
#' Not supported for GDS input; population metadata are not VCF genotype fields.
#' @param filename Output path ending in `.vcf`, `.vcf.gz`, or `.bcf`.
#' A basename without an extension receives `.vcf`. Default is timestamped.
#' @param source Legacy tidy-table source label. For GDS, existing annotations
#' are used; leave NULL.
#' @param empty Write a legacy empty VCF template; default FALSE.
#' @param index NULL (default) creates a CSI index for compressed VCF and BCF.
#' FALSE disables indexing. Plain VCF cannot be indexed.
#' @param overwrite Replace existing output; default FALSE. Existing sidecars
#' must also be handled safely: export refuses to leave an obsolete index.
#' @param bcftools.path Path or command name of bcftools, required for compressed
#' VCF and BCF. These outputs are coordinate-sorted before indexing.
#' @param verbose Print progress messages.
#' @details GDS export uses SeqArray::seqGDS2VCF and preserves available VCF
#' INFO/FORMAT annotations, genotype allele indices and missing calls, including
#' invariant and multiallelic records. Active selections and metadata whitelists
#' are respected and restored. No genotype filtering or imputation is performed.
#' Annotations not retained on import cannot be recovered. Original site-level
#' INFO summaries (such as AF, AC, AN, NS or DP) are not recalculated after sample
#' selection; recalculate these with downstream tools before interpreting them.
#' Package-specific GDS metadata are not automatically VCF header annotations.
#'
#' BCF is a binary encoding, not a different genotype model or blocked gVCF.
#' Temporary output is created before publication; a failed conversion does not
#' replace the destination. Plain VCF preserves GDS record order; compressed
#' outputs are sorted with bcftools. The legacy tidy path only exports fields
#' constructed by the old translator, not GDS depth or likelihood information.
#' @return Invisibly, a named character vector with the output file and, when
#' requested, its CSI index.
#' @references Danecek P, Auton A, Abecasis G et al. (2011). The variant call
#' format and VCFtools. Bioinformatics 27:2156-2158.
#' \url{https://samtools.github.io/hts-specs/VCFv4.3.pdf}
#' \url{https://samtools.github.io/bcftools/bcftools}
#' @author Thierry Gosselin \email{thierrygosselin@@icloud.com}
#' @export
#' @examples
#' \dontrun{
#' write_vcf(genome, filename = "study.vcf")
#' write_vcf(genome, filename = "study.vcf.gz")
#' write_vcf(genome, filename = "study.bcf")
#' }
write_vcf <- function(data, strata = FALSE, filename = NULL, source = NULL,
                      empty = FALSE, index = NULL, overwrite = FALSE,
                      bcftools.path = "bcftools", verbose = TRUE) {
  .export_flag(empty, "empty")
  .export_flag(overwrite, "overwrite")
  .export_flag(verbose, "verbose")
  if (is.null(filename)) filename <- paste0("genometranslator_",
                                            format(Sys.time(), "%Y%m%d_%H%M%S"), ".vcf")
  if (!is.character(filename) || length(filename) != 1L || is.na(filename) ||
      !nzchar(filename)) stop("filename must be one output path.")
  compressed <- grepl("\\.(bcf|vcf\\.gz)$", filename, ignore.case = TRUE)
  bcf <- grepl("\\.bcf$", filename, ignore.case = TRUE)
  if (!compressed && !grepl("\\.vcf$", filename, ignore.case = TRUE))
    filename <- paste0(filename, ".vcf")
  if (is.null(index)) index <- compressed
  .export_flag(index, "index")
  if (index && !compressed) stop("Indexing requires .vcf.gz or .bcf output.")
  folder <- dirname(filename)
  if (!dir.exists(folder)) stop("Output directory does not exist.")
  filename <- file.path(normalizePath(folder), basename(filename))
  sidecars <- paste0(filename, c(".csi", ".tbi"))
  if (!overwrite && any(file.exists(c(filename, sidecars))))
    stop("Output exists; choose another filename or set overwrite = TRUE.")
  # Do not silently leave an old alternate index when replacing data.
  if (any(file.exists(sidecars[if (index) 2L else 1:2])))
    stop("An existing index would become stale; choose a new output filename.")
  exe <- NULL
  if (compressed) {
    exe <- Sys.which(bcftools.path)
    if (!nzchar(exe) && file.exists(bcftools.path)) exe <- bcftools.path
    if (!nzchar(exe)) stop("bcftools is required; supply bcftools.path.")
  }
  start <- tgbase::startup(package = "genometranslator", f.name = "write_vcf",
                           verbose = verbose)
  on.exit(tgbase::teardown(start), add = TRUE)
  stage <- tempfile("vcf-export-"); dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  raw <- file.path(stage, "calls.vcf")
  gds.input <- !empty && (inherits(data, "SeqVarGDSClass") ||
                            (is.character(data) && length(data) == 1L &&
                               grepl("\\.gds(\\.rad)?$", data, ignore.case = TRUE)))
  if (gds.input) {
    if (!identical(strata, FALSE) || !is.null(source))
      stop("strata and source overrides apply only to legacy tidy input.")
    context <- .export_gds(data)
    on.exit(.export_close(context), add = TRUE)
    SeqArray::seqGDS2VCF(context$gds, vcf.fn = raw, verbose = FALSE)
  } else {
    .write_vcf_tidy(data = if (empty) NULL else data, strata = strata,
                    filename = file.path(stage, "calls"), source = source, empty = empty)
  }
  staged <- raw
  if (compressed) {
    staged <- file.path(stage, if (bcf) "calls.bcf" else "calls.vcf.gz")
    genometranslator::bcftools_exec(exe,
                                    c("sort", if (bcf) "-Ob" else "-Oz", "-o", staged,
                                      "-T", file.path(stage, "sort"), raw), verbose = FALSE)
  }
  paths <- c(file = filename)
  if (index) {
    genometranslator::bcftools_exec(exe, c("index", "--csi", staged),
                                    verbose = FALSE)
    staged <- c(staged, paste0(staged, ".csi"))
    paths <- c(paths, index = paste0(filename, ".csi"))
  }
  .export_publish(staged, paths, overwrite)
  if (verbose) .export_message("Output written: ", filename)
  invisible(paths)
}

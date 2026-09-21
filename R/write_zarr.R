#' Write VCF Zarr
#'
#' Convert the active variants and samples in a SeqArray GDS dataset to a
#' standards-based VCF Zarr store using the reference \command{vcf2zarr}
#' converter from \pkg{bio2zarr}.
#'
#' @param data An open SeqArray GDS object or the path to a GDS file. Active
#'   sample and variant whitelists are respected.
#' @param filename Output store name or path. The conventional \file{.vcz}
#'   extension is added when neither \file{.vcz} nor \file{.zarr} is present.
#' @param path.folder Output directory used when \code{filename} is a basename.
#' @param variants.chunk.size Optional positive number of variants per chunk.
#' @param samples.chunk.size Optional positive number of samples per chunk.
#' @param parallel.core Number of worker processes used by \command{vcf2zarr}.
#'   The default uses all detected cores except one, or one worker when the
#'   available core count cannot be determined.
#' @param zarr.version Zarr storage format version, either 2 or 3. Version 2 is
#'   the default of the current VCF Zarr specification and \command{vcf2zarr}.
#' @param local.alleles Logical; use local-allele fields to reduce storage.
#' @param overwrite Logical; replace an existing output store after successful
#'   creation of its replacement.
#' @param vcf2zarr.path Name or path of the \command{vcf2zarr} executable.
#' @param verbose Logical; display conversion progress.
#'
#' @details
#' This function first creates a temporary VCF containing the active GDS
#' selection, then asks \command{vcf2zarr convert} to create a VCF Zarr store.
#' The temporary VCF is removed on exit. No variants or samples are silently
#' filtered and no missing genotypes are imputed.
#'
#' Install the external converter from Bioconda, preferably with
#' \code{mamba install -n genomics -c conda-forge -c bioconda bio2zarr}; the
#' equivalent \command{conda} command is also supported. If Conda-compatible
#' environments are unavailable, use
#' \code{python -m pip install "bio2zarr[vcf]"}. Ensure \command{vcf2zarr} is
#' on \code{PATH}, or supply its full path.
#'
#' @return Invisibly returns the normalized path to the created VCF Zarr store.
#' @references White S, et al. Analysis-ready VCF at Biobank scale using Zarr.
#'   GigaScience. 2025;14:giaf049. doi:10.1093/gigascience/giaf049
#' @examples
#' \dontrun{
#' write_zarr("study.gds", filename = "study.vcz")
#' write_genome("study.gds", output = "zarr", filename = "study.zarr")
#' }
#' @export
write_zarr <- function(
    data,
    filename = NULL,
    path.folder = getwd(),
    variants.chunk.size = NULL,
    samples.chunk.size = NULL,
    parallel.core = NULL,
    zarr.version = 2L,
    local.alleles = FALSE,
    overwrite = FALSE,
    vcf2zarr.path = "vcf2zarr",
    verbose = TRUE
) {
  .export_flag(local.alleles, "local.alleles")
  .export_flag(overwrite, "overwrite")
  .export_flag(verbose, "verbose")
  if (is.null(parallel.core) ||
      (is.numeric(parallel.core) && length(parallel.core) == 1L &&
       is.na(parallel.core))) {
    detected.cores <- parallel::detectCores()
    parallel.core <- if (is.na(detected.cores)) 1L else max(1L, detected.cores - 1L)
  }
  .export_count(parallel.core, "parallel.core", minimum = 0L)
  if (!is.null(variants.chunk.size))
    .export_count(variants.chunk.size, "variants.chunk.size", minimum = 1L)
  if (!is.null(samples.chunk.size))
    .export_count(samples.chunk.size, "samples.chunk.size", minimum = 1L)
  if (!is.numeric(zarr.version) || length(zarr.version) != 1L ||
      is.na(zarr.version) || !zarr.version %in% c(2L, 3L))
    rlang::abort("`zarr.version` must be 2 or 3.")

  executable <- Sys.which(vcf2zarr.path)
  if (!nzchar(executable) && file.exists(vcf2zarr.path))
    executable <- normalizePath(vcf2zarr.path)
  if (!nzchar(executable)) {
    rlang::abort(c(
      "vcf2zarr is required to write a VCF Zarr store.",
      "i" = paste0(
        "Install bio2zarr with Mamba/Conda from Bioconda (preferred), or ",
        "use `python -m pip install \"bio2zarr[vcf]\"`; then put ",
        "vcf2zarr on PATH, or supply `vcf2zarr.path`."
      )
    ))
  }

  if (is.null(filename)) {
    filename <- paste0(
      "genometranslator_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".vcz"
    )
  }
  if (!is.character(filename) || length(filename) != 1L || is.na(filename) ||
      !nzchar(filename))
    rlang::abort("`filename` must be one output path.")
  if (!grepl("\\.(?:vcz|zarr)$", filename, ignore.case = TRUE))
    filename <- paste0(filename, ".vcz")

  if (dirname(filename) == ".") filename <- file.path(path.folder, filename)
  parent <- dirname(filename)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE)
  parent <- normalizePath(parent, mustWork = TRUE)
  output <- file.path(parent, basename(filename))
  if (file.exists(output) && !overwrite)
    rlang::abort("Output exists. Choose another filename or set `overwrite = TRUE`.")

  stage <- tempfile(pattern = ".genometranslator-zarr-", tmpdir = parent)
  temporary.vcf <- tempfile(pattern = "genometranslator-zarr-", fileext = ".vcf")
  on.exit(unlink(c(stage, temporary.vcf), recursive = TRUE, force = TRUE), add = TRUE)

  genometranslator::write_vcf(
    data = data,
    filename = temporary.vcf,
    overwrite = TRUE,
    verbose = FALSE
  )

  args <- c("convert")
  if (!verbose) args <- c(args, "--no-progress")
  if (!is.null(variants.chunk.size))
    args <- c(args, "--variants-chunk-size", as.character(variants.chunk.size))
  if (!is.null(samples.chunk.size))
    args <- c(args, "--samples-chunk-size", as.character(samples.chunk.size))
  args <- c(
    args,
    "--worker-processes", as.character(parallel.core),
    if (local.alleles) "--local-alleles",
    "--zarr-format", as.character(as.integer(zarr.version)),
    temporary.vcf,
    stage
  )

  if (verbose) .export_message("Writing VCF Zarr store: ", output)
  result <- tryCatch(
    sys::exec_internal(executable, args),
    error = function(e) rlang::abort(c(
      "vcf2zarr could not be started.", "i" = conditionMessage(e)
    ))
  )
  if (!identical(result$status, 0L)) {
    details <- trimws(rawToChar(result$stderr))
    if (!nzchar(details)) details <- trimws(rawToChar(result$stdout))
    rlang::abort(c(
      "vcf2zarr conversion failed.",
      if (nzchar(details)) "i" = details
    ))
  }
  if (!dir.exists(stage) && !file.exists(stage))
    rlang::abort("vcf2zarr completed without creating the expected store.")

  if (file.exists(output)) unlink(output, recursive = TRUE, force = TRUE)
  if (!file.rename(stage, output))
    rlang::abort("VCF Zarr was created but could not be moved to its output path.")
  if (verbose) .export_message("Output written: ", output)
  invisible(normalizePath(output, mustWork = TRUE))
}

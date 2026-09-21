#' Read a VCF Zarr store
#'
#' Convert a standards-based VCF Zarr (VCZ) store to a temporary VCF with
#' \command{vcztools}, then import it through the validated \code{read_vcf()}
#' path. \code{read_zarr()} is a convenience alias for \code{read_vcz()}.
#'
#' @param data Path or supported URL to a VCF Zarr store ending in
#'   \file{.vcz} or \file{.zarr}.
#' @param strata Optional sample metadata passed to \code{read_vcf()}.
#' @param filename Optional output GDS filename or prefix passed to
#'   \code{read_vcf()}.
#' @param vcf.stats Logical; generate VCF statistics during import.
#' @param parallel.core Number of processor cores used by the VCF importer.
#' @param verbose Logical; display progress messages.
#' @param all.sites Whether invariant and reference-block records should be
#'   retained; passed to \code{read_vcf()}.
#' @param vcztools.path Name or path of the \command{vcztools} executable.
#' @param ... Additional arguments passed to \code{read_vcf()}.
#'
#' @details
#' The initial implementation uses \command{vcztools view} as the reference VCZ
#' decoder. Its output is written directly to a temporary file rather than
#' captured in R memory. The temporary VCF is removed on exit. The resulting
#' GDS contains a \code{vcz.provenance} node recording the original store and
#' converter version.
#'
#' Install \command{vcztools} inside the activated \code{genomics} environment.
#' If it is unavailable from the configured Conda-compatible channels, use the
#' necessary PyPI fallback: \code{python -m pip install vcztools}. Start R or
#' RStudio from that activated environment so the executable is on \code{PATH}.
#'
#' This reader accepts VCF Zarr stores, not arbitrary Zarr datasets.
#'
#' @return An open SeqArray GDS object returned by \code{read_vcf()}.
#' @references White S, et al. Analysis-ready VCF at Biobank scale using Zarr.
#'   GigaScience. 2025;14:giaf049. doi:10.1093/gigascience/giaf049
#' @examples
#' \dontrun{
#' genome <- read_vcz("tuna.vcz", strata = "tuna_strata.tsv")
#' genome <- read_zarr("tuna.zarr")
#' genome <- read_genome("tuna.vcz")
#' }
#' @export
read_vcz <- function(
    data,
    strata = NULL,
    filename = NULL,
    vcf.stats = FALSE,
    parallel.core = parallel::detectCores() - 1,
    verbose = TRUE,
    all.sites = NULL,
    vcztools.path = "vcztools",
    ...
) {
  if (!is.character(data) || length(data) != 1L || is.na(data) ||
      !nzchar(data))
    rlang::abort("`data` must be one VCF Zarr path or URL.")
  if (!grepl("\\.(?:vcz|zarr)$", data, ignore.case = TRUE))
    rlang::abort("VCF Zarr input must end in `.vcz` or `.zarr`.")
  remote <- grepl("^(?:https?|s3|gs|az|abfs|abfss)://", data,
                  ignore.case = TRUE)
  if (!remote && !file.exists(data))
    rlang::abort("The VCF Zarr store does not exist.")
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose))
    rlang::abort("`verbose` must be TRUE or FALSE.")

  executable <- Sys.which(vcztools.path)
  if (!nzchar(executable) && file.exists(vcztools.path))
    executable <- normalizePath(vcztools.path)
  if (!nzchar(executable)) {
    rlang::abort(c(
      "vcztools is required to read a VCF Zarr store.",
      "i" = paste0(
        "Install vcztools in the active genomics environment, then put it ",
        "on PATH or supply `vcztools.path`."
      )
    ))
  }

  temporary.vcf <- tempfile(pattern = "genometranslator-vcz-", fileext = ".vcf")
  error.log <- tempfile(pattern = "genometranslator-vcz-", fileext = ".log")
  on.exit(unlink(c(temporary.vcf, error.log), force = TRUE), add = TRUE)

  if (verbose) .export_message("Reading VCF Zarr store: ", data)
  result <- tryCatch(
    system2(
      command = executable,
      args = c("view", shQuote(data)),
      stdout = temporary.vcf,
      stderr = error.log
    ),
    error = function(e) rlang::abort(c(
      "vcztools could not be started.", "i" = conditionMessage(e)
    ))
  )
  status <- attr(result, "status")
  if (is.null(status) && is.numeric(result) && length(result)) status <- result[[1L]]
  if (is.null(status)) status <- 0L
  if (!identical(as.integer(status), 0L) || !file.exists(temporary.vcf) ||
      file.size(temporary.vcf) == 0) {
    details <- if (file.exists(error.log)) {
      paste(readLines(error.log, warn = FALSE), collapse = "\n")
    } else ""
    rlang::abort(c(
      "vcztools could not decode the VCF Zarr store.",
      if (nzchar(details)) "i" = details
    ))
  }

  version <- tryCatch(
    system2(executable, "--version", stdout = TRUE, stderr = TRUE),
    error = function(e) NA_character_
  )
  genome <- read_vcf(
    data = temporary.vcf,
    strata = strata,
    filename = filename,
    vcf.stats = vcf.stats,
    parallel.core = parallel.core,
    verbose = verbose,
    all.sites = all.sites,
    ...
  )
  provenance <- tibble::tibble(
    FIELD = c("input_vcz", "imported_at", "vcztools_version"),
    VALUE = c(
      data,
      format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
      if (length(version) && !all(is.na(version))) paste(version, collapse = " ")
      else NA_character_
    )
  )
  update_genome_gds(genome, node.name = "vcz.provenance", value = provenance)
  genome
}

#' @rdname read_vcz
#' @export
read_zarr <- function(...) read_vcz(...)

testthat::test_that("write_zarr creates a VCF Zarr store through vcf2zarr", {
  testthat::skip_on_os("windows")
  fixture <- export_fixture()
  on.exit(SeqArray::seqClose(fixture$gds), add = TRUE)
  on.exit(unlink(fixture$path), add = TRUE)

  folder <- tempfile("zarr-output-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  executable <- file.path(folder, "vcf2zarr")
  writeLines(c(
    "#!/bin/sh",
    "for last_arg do :; done",
    "mkdir -p \"$last_arg\"",
    "printf '%s\\n' \"$@\" > \"$last_arg/arguments.txt\""
  ), executable)
  Sys.chmod(executable, "0755")

  output <- write_zarr(
    fixture$gds,
    filename = "cohort",
    path.folder = folder,
    variants.chunk.size = 17L,
    samples.chunk.size = 3L,
    parallel.core = 2L,
    zarr.version = 3L,
    local.alleles = TRUE,
    vcf2zarr.path = executable,
    verbose = FALSE
  )
  testthat::expect_identical(output, normalizePath(file.path(folder, "cohort.vcz")))
  args <- readLines(file.path(output, "arguments.txt"))
  testthat::expect_true(all(c(
    "convert", "--no-progress", "--variants-chunk-size", "17",
    "--samples-chunk-size", "3", "--worker-processes", "2",
    "--local-alleles", "--zarr-format", "3"
  ) %in% args))
})

testthat::test_that("write_zarr validates options before conversion", {
  testthat::expect_error(
    write_zarr("missing.gds", zarr.version = 4L, verbose = FALSE),
    "must be 2 or 3"
  )
  testthat::expect_error(
    write_zarr("missing.gds", variants.chunk.size = 0L, verbose = FALSE),
    "whole number"
  )
})

testthat::test_that("generic output inference recognizes VCF Zarr extensions", {
  body.text <- paste(deparse(body(write_genome)), collapse = "\n")
  testthat::expect_match(body.text, "vcz\\|zarr")
  testthat::expect_true(exists("write_zarr", mode = "function"))
})

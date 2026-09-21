testthat::test_that("every supported external format has an explicit test", {
  external.io <- c(
    "read_dart", "read_fstat", "read_genepop", "read_genind",
    "read_genlight", "read_gtypes", "read_plink", "read_vcf", "read_vcz",
    "write_arlequin", "write_bayescan", "write_colony", "write_dadi",
    "write_fastsimcoal", "write_genepop", "write_gsi_sim", "write_hapmap",
    "write_hierfstat", "write_hzar", "write_kinference", "write_ldna",
    "write_lepmap3", "write_outflank", "write_pcadapt", "write_plink",
    "write_rubias", "write_snprelate", "write_stockr", "write_structure",
    "write_vcf", "write_zarr"
  )
  test.files <- list.files(
    testthat::test_path(),
    pattern = "^test-.*\\.[Rr]$",
    full.names = TRUE
  )
  test.files <- test.files[basename(test.files) !=
    "test-external-format-coverage.R"]
  test.code <- paste(
    unlist(lapply(test.files, readLines, warn = FALSE)),
    collapse = "\n"
  )
  represented <- vapply(
    external.io,
    function(fun) grepl(paste0("\\b", fun, "\\s*\\("), test.code),
    logical(1)
  )

  testthat::expect_true(
    all(represented),
    info = paste(
      "Missing explicit tests for:",
      paste(external.io[!represented], collapse = ", ")
    )
  )
})

make_silicodart_fixture <- function(path) {
  writeLines(c(
    "*,*,*,*,*,*,*,*,*,*,*,*,*,*,A1,A2",
    "*,*,*,*,*,*,*,*,*,*,*,*,*,*,1,1",
    "*,*,*,*,*,*,*,*,*,*,*,*,*,*,1,1",
    "*,*,*,*,*,*,*,*,*,*,*,*,*,*,sample_one,sample_two",
    "*,*,*,*,*,*,*,*,*,*,*,*,*,*,826720,826638",
    paste(
      c(
        "CloneID", "AlleleSequence", "TrimmedSequence", "Chrom", "ChromPos",
        "AlnCnt", "AlnEvalue", "CallRate", "OneRatio", "PIC",
        "AvgReadDepth", "StDevReadDepth", "Qpmr", "Reproducibility",
        "826720", "826638"
      ),
      collapse = ","
    ),
    "12857434,ACGT,ACGT,1,10,1,0,1,0.5,0.5,10,1,1,1,26,12",
    "12857468,TGCA,TGCA,1,20,1,0,1,0.5,0.5,10,1,1,1,0,9"
  ), path)
  path
}

testthat::test_that("read_dart imports a minimal SilicoDArT count file", {
  output <- tempfile("read_dart_")
  dir.create(output)
  old <- setwd(output)
  on.exit(setwd(old), add = TRUE)
  data <- make_silicodart_fixture(file.path(output, "silicodart.csv"))
  strata <- data.frame(
    TARGET_ID = c("826720", "826638"),
    INDIVIDUALS = c("sample_one", "sample_two"),
    STRATA = c("A", "B")
  )

  result <- genometranslator::read_dart(
    data = data,
    strata = strata,
    path.folder = output,
    parallel.core = 1,
    verbose = FALSE
  )
  on.exit(SeqArray::seqClose(result), add = TRUE)

  testthat::expect_equal(
    SeqArray::seqGetData(result, "sample.id"),
    c("sample-one", "sample-two")
  )
  testthat::expect_equal(length(SeqArray::seqGetData(result, "variant.id")), 2L)
  # The template's empty chromosome cache must not survive DArT conversion.
  cache.absent <- vapply(c("@chrom_rle_val", "@chrom_rle_len"), function(name)
    is.null(gdsfmt::index.gdsn(result, name, silent = TRUE)), logical(1))
  testthat::expect_true(all(cache.absent))
  if (all(cache.absent)) {
    chromosome <- gdsfmt::read.gdsn(gdsfmt::index.gdsn(result, "chromosome"))
    testthat::expect_identical(SeqArray::seqGetData(result, "chromosome"), chromosome)
  }
  testthat::expect_match(
    extract_data_source(result),
    "dart.silicodart.counts"
  )
  dictionaries <- list.files(
    output,
    pattern = "^genometranslator_dictionary_synonyms_.*\\.tsv$",
    recursive = TRUE,
    full.names = TRUE
  )
  testthat::expect_true(length(dictionaries) >= 1L)
})

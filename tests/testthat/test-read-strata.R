testthat::test_that("read_strata prepares sample metadata", {
  output <- tempfile("strata_dictionary_")
  dir.create(output)
  metadata <- data.frame(
    INDIVIDUALS = c("sample_1", "sample 2"),
    POP_ID = c("South East", "South East"),
    SEX = c("F", "M"),
    stringsAsFactors = FALSE
  )

  result <- genometranslator::read_strata(metadata, path.folder = output)

  testthat::expect_named(
    result,
    c(
      "strata", "pop.levels", "pop.labels", "pop.select", "blacklist.id",
      "identifier.dictionary", "identifier.dictionary.file"
    )
  )
  testthat::expect_equal(
    as.character(result$strata$INDIVIDUALS),
    c("sample-1", "sample2")
  )
  testthat::expect_equal(as.character(result$strata$STRATA), rep("South_East", 2))
  testthat::expect_equal(result$strata$SEX, c("F", "M"))
  testthat::expect_true(is.factor(result$strata$STRATA))
  testthat::expect_false("POP_ID" %in% names(result$strata))
  testthat::expect_false("pop.id" %in% names(formals(genometranslator::read_strata)))
  testthat::expect_equal(
    result$identifier.dictionary$ENTITY,
    c("SAMPLE", "SAMPLE", "POPULATION")
  )
  testthat::expect_true(file.exists(result$identifier.dictionary.file))
  written <- readr::read_tsv(
    result$identifier.dictionary.file,
    show_col_types = FALSE
  )
  testthat::expect_named(written, c(
    "ENTITY", "SOURCE_FORMAT", "ORIGINAL_ID", "STANDARDIZED_ID", "REASON"
  ))
})

testthat::test_that("read_strata validates its metadata contract", {
  testthat::expect_error(
    genometranslator::read_strata(data.frame(INDIVIDUALS = "sample-1")),
    "missing required column.*STRATA"
  )
  testthat::expect_error(
    genometranslator::read_strata(data.frame(
      INDIVIDUALS = "",
      STRATA = "population"
    )),
    "INDIVIDUALS.*missing or empty"
  )
  testthat::expect_error(
    genometranslator::read_strata(data.frame(
      INDIVIDUALS = "sample-1",
      STRATA = NA_character_
    )),
    "STRATA.*missing or empty"
  )
})

testthat::test_that("read_strata checks population labelling arguments", {
  metadata <- data.frame(
    INDIVIDUALS = c("sample-1", "sample-2"),
    STRATA = c("A", "B")
  )

  testthat::expect_error(
    genometranslator::read_strata(metadata, pop.labels = c("one", "two")),
    "pop.levels is required"
  )
  testthat::expect_error(
    genometranslator::read_strata(
      metadata,
      pop.levels = c("A", "B"),
      pop.labels = "one"
    ),
    "different length"
  )
})

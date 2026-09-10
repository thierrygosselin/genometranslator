test_that("update_gds_strata joins metadata to GDS samples by identifier", {
  f <- export_fixture()
  SeqArray::seqClose(f$gds)
  g <- SeqArray::seqOpen(f$path, readonly = FALSE)
  on.exit({ SeqArray::seqClose(g); unlink(f$path) }, add = TRUE)

  # Deliberately provide metadata in a different order and omit one sample.
  metadata <- data.frame(
    INDIVIDUALS = c("s3", "s1", "s2"),
    STRATA = c("B", "A", "A"),
    SITE = c("south", "north", "north")
  )
  out <- genometranslator::update_gds_strata(g, strata = metadata, verbose = FALSE)
  expect_identical(out, g)
  expect_identical(SeqArray::seqGetData(g, "sample.id"), c("s1", "s2", "s3"))
  joined <- extract_individuals_metadata(g, whitelist = FALSE, verbose = FALSE)
  expect_equal(as.character(joined$STRATA), c("A", "A", "B", NA))
  expect_equal(joined$SITE, c("north", "north", "south", ""))
  expect_equal(joined$FILTERS, c("whitelist", "whitelist", "whitelist", "blacklist"))
  expect_equal(SeqArray::seqGetFilter(g)$sample.sel, c(TRUE, TRUE, TRUE, FALSE))
})

test_that("update_gds_strata retains the data-frame behaviour", {
  x <- data.frame(INDIVIDUALS = c("s2", "s1", "extra"), VALUE = 1:3)
  metadata <- data.frame(INDIVIDUALS = c("s1", "s2"), STRATA = c("A", "B"))
  out <- genometranslator::update_gds_strata(x, strata = metadata, verbose = FALSE)
  expect_equal(out$INDIVIDUALS, c("s2", "s1"))
  expect_equal(as.character(out$STRATA), c("B", "A"))
  expect_error(genometranslator::update_gds_strata(x, strata = data.frame(INDIVIDUALS = "none", STRATA = "A"),
    verbose = FALSE), "No more individuals|No data individuals")
})

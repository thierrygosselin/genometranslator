test_that("GDS writer discards empty-template chromosome indexes", {
  folder <- tempfile("chromosome-index-")
  dir.create(folder)
  original.wd <- getwd()
  on.exit({setwd(original.wd); unlink(folder, recursive = TRUE)}, add = TRUE)
  setwd(folder)
  strata <- tibble::tibble(INDIVIDUALS = c("001", "002"),
    STRATA = c("North", "South"))
  for (chromosomes in list(rep("0", 100), c("LG1", "LG1", "LG2", "LG1"))) {
    n <- length(chromosomes)
    markers <- tibble::tibble(VARIANT_ID = seq_len(n),
      MARKERS = paste0("m", seq_len(n)), LOCUS = paste0("m", seq_len(n)),
      CHROM = chromosomes, POS = seq_len(n), REF = "A", ALT = "G")
    codes <- rep(c(0L, 1L, 1L, 1L), n)
    path <- genome_gds(genotypes = codes, strata = strata,
      markers.meta = markers, filename = file.path(folder, paste0("case", n, ".gds")),
      data.source = "simulation", open = FALSE, verbose = FALSE)
    # Check safely before calling the native reader: old code can abort R.
    raw <- gdsfmt::openfn.gds(path)
    cache.absent <- vapply(c("@chrom_rle_val", "@chrom_rle_len"), function(name)
      is.null(gdsfmt::index.gdsn(raw, name, silent = TRUE)), logical(1))
    gdsfmt::closefn.gds(raw)
    expect_true(all(cache.absent))
    if (!all(cache.absent)) next
    g <- SeqArray::seqOpen(path)
    tryCatch({
      expect_identical(SeqArray::seqGetData(g, "chromosome"), chromosomes)
      expect_identical(SeqArray::seqGetData(g, "sample.id"), strata$INDIVIDUALS)
      expect_identical(as.integer(SeqArray::seqGetData(g, "genotype")), codes)
      SeqArray::seqSetFilter(g, variant.id = c(1L, as.integer(n)), verbose = FALSE)
      expect_identical(SeqArray::seqGetData(g, "chromosome"), chromosomes[c(1, n)])
      SeqArray::seqResetFilter(g, verbose = FALSE)
      SeqArray::seqSetFilterChrom(g, include = unique(chromosomes)[1], verbose = FALSE)
      expect_identical(SeqArray::seqGetData(g, "variant.id"),
        which(chromosomes == chromosomes[1]))
    }, finally = SeqArray::seqClose(g))
  }
})

testthat::test_that("VCF Zarr extensions are detected before directory reads", {
  store <- tempfile(fileext = ".vcz")
  dir.create(store)
  on.exit(unlink(store, recursive = TRUE), add = TRUE)
  testthat::expect_identical(detect_genomic_format(store), "vcz.file")

  store2 <- tempfile(fileext = ".zarr")
  dir.create(store2)
  on.exit(unlink(store2, recursive = TRUE), add = TRUE)
  testthat::expect_identical(detect_genomic_format(store2), "vcz.file")
})

testthat::test_that("read_vcz imports through the VCF path and records provenance", {
  testthat::skip_on_os("windows")
  folder <- tempfile("read-vcz-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  store <- file.path(folder, "cohort.vcz")
  dir.create(store)
  executable <- file.path(folder, "vcztools")
  writeLines(c(
    "#!/bin/sh",
    "if [ \"$1\" = \"--version\" ]; then echo 'vcztools test'; exit 0; fi",
    "cat <<'EOF'",
    "##fileformat=VCFv4.2",
    "##contig=<ID=1,length=1000>",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2",
    "1\t10\tm1\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1",
    "EOF"
  ), executable)
  Sys.chmod(executable, "0755")

  genome <- read_vcz(
    store,
    filename = "cohort",
    path.folder = folder,
    internal = TRUE,
    vcztools.path = executable,
    parallel.core = 1L,
    verbose = FALSE
  )
  on.exit(SeqArray::seqClose(genome), add = TRUE)
  testthat::expect_true(inherits(genome, "SeqVarGDSClass"))
  provenance <- gdsfmt::read.gdsn(gdsfmt::index.gdsn(
    genome,
    genome_metadata_path(genome, "vcz.provenance")
  ))
  testthat::expect_true(any(provenance$VALUE == store))
})

testthat::test_that("read_vcf redirects users of VCF Zarr", {
  testthat::expect_error(read_vcf("cohort.vcz", verbose = FALSE), "read_vcz")
})

canonicalize <- function(value) {
  if (!is.list(value)) {
    return(value)
  }
  if (!is.null(names(value))) {
    value <- value[order(names(value))]
  }
  lapply(value, canonicalize)
}

test_that("R output matches the shared Python golden output", {
  vcf <- system.file("extdata", "parity", "parity.vcf", package = "mycoamr")
  database <- system.file("extdata", "parity", "parity.tsv", package = "mycoamr")
  expected_path <- system.file(
    "extdata", "parity", "expected.json", package = "mycoamr"
  )

  expect_true(nzchar(vcf))
  expect_true(nzchar(database))
  expect_true(nzchar(expected_path))

  expected <- jsonlite::fromJSON(expected_path, simplifyVector = FALSE)
  actual <- annotate_vcf(
    vcf,
    species = "Candida albicans",
    declared_ploidy = 2L,
    database_path = database,
    database_name = "parity-fixture",
    sample = "PARITY"
  )
  actual$provenance$vcf <- "<VCF>"

  expect_equal(canonicalize(actual), canonicalize(expected), ignore_attr = TRUE)
})

test_that("R exposes LOH, coverage provenance and compound phase analysis", {
  vcf <- system.file(
    "extdata", "parity", "analysis.vcf", package = "mycoamr"
  )
  database <- system.file("extdata", "parity", "parity.tsv", package = "mycoamr")
  coverage <- system.file("extdata", "parity", "coverage.bed", package = "mycoamr")
  expected_path <- system.file(
    "extdata", "parity", "analysis-expected.json", package = "mycoamr"
  )

  expected <- jsonlite::fromJSON(expected_path, simplifyVector = FALSE)
  actual <- annotate_vcf(
    vcf,
    species = "Candida albicans",
    database_path = database,
    database_name = "parity-fixture",
    sample = "PARITY",
    loh = TRUE,
    coverage_path = coverage,
    coverage_format = "bed",
    loh_window = 100L,
    phase = TRUE
  )
  actual$provenance$vcf <- "<VCF>"
  actual$provenance$coverage <- "<COVERAGE>"

  expect_equal(canonicalize(actual), canonicalize(expected), ignore_attr = TRUE)
  expect_true(actual$loh$usable)
  expect_equal(actual$compound_heterozygosity$genes[[1]]$phase, "cis")
})

test_that("R output matches the posterior golden output", {
  vcf <- system.file("extdata", "parity", "parity.vcf", package = "mycoamr")
  database <- system.file("extdata", "parity", "parity.tsv", package = "mycoamr")
  expected_path <- system.file(
    "extdata", "parity", "posterior-expected.json", package = "mycoamr"
  )

  expect_true(nzchar(vcf))
  expect_true(nzchar(database))
  expect_true(nzchar(expected_path))

  expected <- jsonlite::fromJSON(expected_path, simplifyVector = FALSE)
  actual <- annotate_vcf(
    vcf,
    species = "Candida albicans",
    declared_ploidy = 2L,
    database_path = database,
    database_name = "parity-fixture",
    sample = "PARITY",
    zygosity_posterior = TRUE,
    loh_posterior = TRUE
  )
  actual$provenance$vcf <- "<VCF>"

  expect_equal(canonicalize(actual), canonicalize(expected), ignore_attr = TRUE)
  expect_true(actual$calls[[1]]$zygosity_posterior$Aa > 0.99)
  expect_true(is.null(actual$calls[[1]]$loh_posterior))
  expect_equal(actual$provenance$zygosity_posterior$priors$Aa, 0.3)
  expect_false(actual$provenance$loh_posterior$usable)
})

test_that("declared ploidy is not applied as a genotype override", {
  vcf <- system.file("extdata", "parity", "parity.vcf", package = "mycoamr")
  database <- system.file("extdata", "parity", "parity.tsv", package = "mycoamr")

  diploid <- annotate_vcf(
    vcf, "Candida albicans", declared_ploidy = 2L,
    database_path = database, sample = "PARITY"
  )
  haploid <- annotate_vcf(
    vcf, "Candida albicans", declared_ploidy = 1L,
    database_path = database, sample = "PARITY"
  )

  expect_equal(diploid$calls, haploid$calls)
  expect_equal(diploid$vcf_summary, haploid$vcf_summary)
  expect_identical(diploid$declared_ploidy, 2L)
  expect_identical(haploid$declared_ploidy, 1L)
})

test_that("invalid declared ploidy is rejected", {
  vcf <- system.file("extdata", "parity", "parity.vcf", package = "mycoamr")
  expect_error(
    annotate_vcf(vcf, "Candida albicans", declared_ploidy = 3L),
    "declared_ploidy"
  )
})

test_that("coverage and LOH parameters cannot be silently ignored", {
  vcf <- system.file("extdata", "parity", "analysis.vcf", package = "mycoamr")
  coverage <- system.file("extdata", "parity", "coverage.bed", package = "mycoamr")
  expect_error(
    annotate_vcf(vcf, "Candida albicans", coverage_path = coverage),
    "coverage_path requires loh"
  )
  expect_error(
    annotate_vcf(vcf, "Candida albicans", loh = TRUE, loh_window = 0L),
    "loh_window must be a positive integer"
  )
})

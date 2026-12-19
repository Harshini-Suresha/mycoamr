# Tests for the zygosity primitive, simulation and benchmark wrappers.

skip_without_python <- function() {
  testthat::skip_if_not(
    reticulate::py_available(initialize = TRUE),
    "Python not available to reticulate"
  )
}

test_that("posterior arguments are validated in R", {
  expect_error(zygosity_posterior_from_counts(-1, 10),
               "single non-negative count")
  expect_error(zygosity_posterior_from_counts(10, 10, priors = c(0.5, 0.5)),
               "three non-negative values")
  expect_error(zygosity_posterior_from_counts(10, 10, priors = c(1, 1, 1)),
               "must sum to 1")
})

test_that("simulation arguments are validated in R", {
  expect_error(simulate_zygosity_counts(c("a", "b"), 30, 5),
               "single scenario name")
  expect_error(simulate_zygosity_counts("well_specified", 0, 5),
               "single positive depth")
  expect_error(simulate_zygosity_counts("well_specified", 30, 0),
               "single positive count")
  expect_error(synthetic_calibration_grid(depths = numeric(0)),
               "one or more positive depths")
  expect_error(simulate_loh_vcf("x.vcf", tract = c(5e6, 3e6)),
               "start before end")
})

test_that("wilson_interval arguments are validated in R", {
  expect_error(wilson_interval(5, 0), "single positive count")
  expect_error(wilson_interval(11, 10), "cannot exceed")
  expect_error(wilson_interval(-1, 10), "single non-negative count")
})

test_that("a balanced site is called heterozygous", {
  skip_without_python()
  posterior <- zygosity_posterior_from_counts(20, 20)
  expect_equal(posterior$most_likely, "het")
  expect_gt(posterior$het, 0.9)
  expect_equal(
    posterior$hom_ref + posterior$het + posterior$hom_alt, 1,
    tolerance = 1e-6
  )
})

test_that("a pure-alt site is called homozygous alternate", {
  skip_without_python()
  posterior <- zygosity_posterior_from_counts(0, 40)
  expect_equal(posterior$most_likely, "hom_alt")
  expect_gt(posterior$hom_alt, 0.9)
})

test_that("depth sharpens the posterior", {
  skip_without_python()
  shallow <- zygosity_posterior_from_counts(2, 2)
  deep <- zygosity_posterior_from_counts(50, 50)
  expect_gt(deep$het, shallow$het)
})

test_that("scenarios are available and include a misspecified one", {
  skip_without_python()
  scenarios <- benchmark_scenarios()
  expect_true(length(scenarios) > 1L)
  expect_true("well_specified" %in% scenarios)
  expect_true(any(scenarios != "well_specified"))
})

test_that("simulated counts respect depth and are reproducible", {
  skip_without_python()
  first <- simulate_zygosity_counts("well_specified", depth = 30, reps = 25)
  second <- simulate_zygosity_counts("well_specified", depth = 30, reps = 25)
  expect_s3_class(first, "data.frame")
  expect_equal(nrow(first), 25L)
  expect_true(all(c("truth", "ref_depth", "alt_depth") %in% names(first)))
  expect_true(all(first$truth %in% c(0L, 1L, 2L)))
  expect_true(all(first$ref_depth + first$alt_depth == 30L))
  expect_equal(first, second)
})

test_that("a different seed gives different draws", {
  skip_without_python()
  a <- simulate_zygosity_counts("well_specified", 30, 40, seed = 1)
  b <- simulate_zygosity_counts("well_specified", 30, 40, seed = 2)
  expect_false(identical(a$truth, b$truth) && identical(a$ref_depth, b$ref_depth))
})

test_that("simulated truth can be scored by the calibration wrappers", {
  skip_without_python()
  counts <- simulate_zygosity_counts("well_specified", depth = 60, reps = 120)
  posteriors <- t(vapply(seq_len(nrow(counts)), function(i) {
    p <- zygosity_posterior_from_counts(counts$ref_depth[i], counts$alt_depth[i])
    c(p$hom_ref, p$het, p$hom_alt)
  }, numeric(3)))
  scores <- calibration_scores(posteriors, counts$truth)
  expect_equal(scores$n, nrow(counts))
  # Well-specified data scored by the matching model should beat a coin flip.
  expect_lt(scores$brier_score, 0.5)
})

test_that("the calibration grid runs and is keyed by scenario", {
  skip_without_python()
  grid <- synthetic_calibration_grid(
    depths = 30L, reps = 20, scenarios = "well_specified"
  )
  expect_true("well_specified" %in% names(grid))
})

test_that("simulate_loh_vcf writes a VCF with a header", {
  skip_without_python()
  path <- tempfile(fileext = ".vcf")
  on.exit(unlink(path), add = TRUE)
  returned <- simulate_loh_vcf(path, length = 200000,
                               tract = c(50000, 100000))
  expect_equal(returned, path)
  expect_true(file.exists(path))
  lines <- readLines(path, warn = FALSE)
  expect_true(any(grepl("^##fileformat=VCF", lines)))
  expect_true(any(grepl("^#CHROM", lines)))
  expect_gt(sum(!startsWith(lines, "#")), 0L)
})

test_that("wilson_interval brackets the point estimate", {
  skip_without_python()
  interval <- wilson_interval(8, 10)
  expect_length(interval, 2L)
  expect_lt(interval[1], 0.8)
  expect_gt(interval[2], 0.8)
  wide <- wilson_interval(4, 5)
  narrow <- wilson_interval(80, 100)
  expect_gt(diff(wide), diff(narrow))
})

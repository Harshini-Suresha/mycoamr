# Every argument that crosses into Python as a sequence, exercised with
# exactly one element.
#
# A length-1 R vector is converted to a bare Python scalar, not a
# one-element sequence, so any Python function that iterates or calls len()
# on it fails. The failure is invisible for two or more elements, which
# makes it exactly the kind of bug that ships: the single-value call is both
# the first thing a user tries and the only thing that breaks. Three of
# these were live before these tests existed -- `depths`, `scenarios` and
# `truths` -- so each sequence argument now has a one-element case here.

skip_without_python <- function() {
  skip_if_no_basilisk()
}

single_posterior <- matrix(c(0.9, 0.05, 0.05), nrow = 1)

test_that("calibration_scores accepts a single site", {
  skip_without_python()
  scores <- calibration_scores(single_posterior, 0L)
  expect_equal(scores$n, 1L)
  expect_gte(scores$brier_score, 0)
  expect_gte(scores$log_loss, 0)
})

test_that("reliability_table accepts a single site", {
  skip_without_python()
  table <- reliability_table(single_posterior, 0L, bin_width = 0.5)
  expect_s3_class(table, "data.frame")
  expect_gte(nrow(table), 1L)
})

test_that("a single site and two sites agree on the confident case", {
  skip_without_python()
  one <- calibration_scores(single_posterior, 0L)
  two <- calibration_scores(
    rbind(single_posterior, single_posterior), c(0L, 0L)
  )
  # Identical sites, so the per-site scores must match; only n differs.
  expect_equal(one$brier_score, two$brier_score, tolerance = 1e-9)
  expect_equal(one$log_loss, two$log_loss, tolerance = 1e-9)
  expect_equal(two$n, 2L)
})

test_that("synthetic_calibration_grid accepts a single depth", {
  skip_without_python()
  grid <- synthetic_calibration_grid(
    depths = 30L, reps = 10, scenarios = "well_specified"
  )
  expect_true("well_specified" %in% names(grid))
})

test_that("synthetic_calibration_grid accepts a single scenario name", {
  skip_without_python()
  grid <- synthetic_calibration_grid(
    depths = c(30L, 60L), reps = 10, scenarios = "binomial"
  )
  expect_equal(names(grid), "binomial")
})

test_that("simulate_zygosity_counts accepts a single rep", {
  skip_without_python()
  counts <- simulate_zygosity_counts("well_specified", depth = 30, reps = 1)
  expect_equal(nrow(counts), 1L)
  expect_equal(counts$ref_depth + counts$alt_depth, 30L)
})

test_that("cohort_report passes a single results directory through", {
  skip_without_python()
  # A real run needs VCFs the fixtures do not carry, so this asserts only
  # that one directory survives coercion and the call fails on the missing
  # manifest -- a Python-side error about the file -- rather than on the
  # directory having been flattened to a bare string.
  #
  # database_path is the local parity fixture, as every other test in this
  # suite passes it. Left NULL, cohort_report fetches the FungAMR release over
  # the network, and a transient failure there raises a download error from
  # fungamr$load() instead of the FileNotFound this expects -- so the test went
  # red on a commit that touched only ANALYSIS_PLAN.md and the multiplicity
  # table, nothing reachable from R. The assertion was about argument coercion
  # and should not have been able to fail because a release server was busy.
  database <- system.file("extdata", "parity", "parity.tsv", package = "mycoamr")
  skip_if(database == "", "parity fixture not installed")
  expect_error(
    cohort_report(
      manifest_path = file.path(tempdir(), "absent-manifest.tsv"),
      results = file.path(tempdir(), "one-directory"),
      species = "Candida albicans",
      database_path = database
    ),
    regexp = "absent-manifest|No such file|not exist|FileNotFound"
  )
})

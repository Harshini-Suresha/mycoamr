# Tests for the cohort and calibration wrappers added to the R interface.
#
# These cover argument validation in R (which runs without Python) and the
# round trip through reticulate (which is skipped where Python is absent,
# as the existing suites do).

skip_without_python <- function() {
  testthat::skip_if_not(
    reticulate::py_available(initialize = TRUE),
    "Python not available to reticulate"
  )
}

test_that("cohort_load_manifest rejects a bad path argument", {
  expect_error(cohort_load_manifest(c("a", "b")), "single file path")
  expect_error(cohort_load_manifest(1L), "single file path")
})

test_that("cohort_report validates its arguments before touching Python", {
  expect_error(cohort_report(c("a", "b"), "r", "Candida albicans"),
               "single file path")
  expect_error(cohort_report("m.tsv", character(0), "Candida albicans"),
               "one or more directory paths")
  expect_error(cohort_report("m.tsv", "r", c("a", "b")),
               "single species name")
  expect_error(
    cohort_report("m.tsv", "r", "Candida albicans", min_coverage = 1.5),
    "in \\[0, 1\\]"
  )
})

test_that("posterior shape is validated", {
  two_col <- rbind(c(0.5, 0.5), c(0.5, 0.5))
  expect_error(calibration_scores(two_col, c(0L, 1L)), "three columns")

  three_col <- rbind(c(0.9, 0.05, 0.05), c(0.1, 0.8, 0.1))
  expect_error(calibration_scores(three_col, c(0L)), "same number of sites")
  expect_error(calibration_scores(three_col, c(0L, 5L)),
               "genotype indices 0, 1 or 2")
  expect_error(reliability_table(three_col, c(0L, 1L), bin_width = 0),
               "in \\(0, 1\\)")
  expect_error(reliability_table(three_col, c(0L, 1L), bin_width = 1),
               "in \\(0, 1\\)")
})

test_that("calibration scores reward a confident correct posterior", {
  skip_without_python()
  confident <- rbind(c(0.99, 0.005, 0.005), c(0.005, 0.99, 0.005))
  hedged <- rbind(c(0.34, 0.33, 0.33), c(0.33, 0.34, 0.33))
  truths <- c(0L, 1L)

  good <- calibration_scores(confident, truths)
  poor <- calibration_scores(hedged, truths)

  expect_equal(good$n, 2L)
  expect_lt(good$brier_score, poor$brier_score)
  expect_lt(good$log_loss, poor$log_loss)
})

test_that("calibration scores punish a confident wrong posterior", {
  skip_without_python()
  wrong <- rbind(c(0.005, 0.005, 0.99), c(0.99, 0.005, 0.005))
  right <- rbind(c(0.99, 0.005, 0.005), c(0.005, 0.99, 0.005))
  truths <- c(0L, 1L)
  expect_gt(
    calibration_scores(wrong, truths)$log_loss,
    calibration_scores(right, truths)$log_loss
  )
})

test_that("reliability_table returns one row per occupied bin", {
  skip_without_python()
  posteriors <- rbind(
    c(0.9, 0.05, 0.05),
    c(0.9, 0.05, 0.05),
    c(0.1, 0.8, 0.1)
  )
  table <- reliability_table(posteriors, c(0L, 0L, 1L), bin_width = 0.5)
  expect_s3_class(table, "data.frame")
  expect_gt(nrow(table), 0L)
  expect_true(all(vapply(table, is.numeric, logical(1))))
})

test_that("cohort_load_manifest returns the documented columns", {
  skip_without_python()
  manifest <- tempfile(fileext = ".tsv")
  on.exit(unlink(manifest), add = TRUE)
  # The manifest's own column names, not the parsed field names: the loader
  # requires run_accession and fluconazole_mic_ug_ml and rejects anything else.
  writeLines(
    c(
      "run_accession\tisolate\tpatient\tfluconazole_mic_ug_ml",
      "RUN1\tISO1\tP1\t0.5",
      "RUN2\tISO2\tP1\t16"
    ),
    manifest
  )
  frame <- cohort_load_manifest(manifest)
  expect_s3_class(frame, "data.frame")
  expect_equal(nrow(frame), 2L)
  expect_true(all(c("run", "isolate", "patient", "mic", "mic_raw",
                    "mic_source", "caution") %in% names(frame)))
  expect_equal(frame$run, c("RUN1", "RUN2"))
  expect_equal(frame$mic, c(0.5, 16))
})

test_that("dosage_p_no_wild_type_copy generalises the diploid path", {
  skip_if_no_basilisk()

  # Two copies must reproduce the three-state path: the dosage model is a
  # generalisation, not a second model, and a drift between them would make
  # the R surface report a different number from the Python one.
  diploid <- dosage_p_no_wild_type_copy(
    57, 296, copy_numbers = 2L, include_subclonal = FALSE,
    priors = c(0.6, 0.3, 0.1)
  )
  three_state <- zygosity_posterior_from_counts(57, 296)
  expect_equal(diploid$probability, three_state$hom_alt, tolerance = 1e-9)

  # Eight copies with reference reads still present: the three-state reading
  # has to treat all 52 as error and report ~1, the dosage reading keeps the
  # surviving wild-type copy and reports ~0.09.
  amplified <- dosage_p_no_wild_type_copy(
    52, 766, copy_numbers = 8L, include_subclonal = FALSE
  )
  expect_equal(amplified$most_likely, "7/8")
  expect_lt(amplified$probability, 0.2)
  expect_gt(zygosity_posterior_from_counts(52, 766)$hom_alt, 0.99)

  # LOH is diploid-specific and must not be applied above two copies
  with_loh <- dosage_p_no_wild_type_copy(
    57, 296, copy_numbers = 4L, include_subclonal = FALSE, p_loh = 0.3
  )
  expect_true(any(grepl("LOH not applied", with_loh$caveats, fixed = TRUE)))
})

test_that("dosage_p_no_wild_type_copy validates its arguments", {
  expect_error(dosage_p_no_wild_type_copy(-1, 10), "non-negative")
  expect_error(dosage_p_no_wild_type_copy(10, 10, copy_numbers = 0L), "positive whole")
  expect_error(dosage_p_no_wild_type_copy(10, 10, p_loh = 2), "probability")
  expect_error(dosage_p_no_wild_type_copy(10, 10, priors = c(0.5, 0.2)), "summing to 1")
})

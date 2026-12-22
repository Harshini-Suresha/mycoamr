test_that("package namespace is loadable", {
  expect_true(exists("annotate_vcf"))
  expect_true(exists("mycoamr_python_version"))
})

test_that("Python bridge reports the package version", {
  skip_if_not(reticulate::py_available(initialize = TRUE))
  module <- reticulate::import("mycoamr", delay_load = FALSE)
  expect_false(is.null(module))
  # Compare against what Python itself reports, not a literal. This asserted
  # "0.1.0" and broke the moment the package released 1.0.0 -- the same
  # mistake the version-floor test below was written to warn about.
  expect_equal(mycoamr_python_version(), module$`__version__`)
  expect_match(mycoamr_python_version(), "^[0-9]+[.][0-9]+[.][0-9]+")
})

test_that("a compatible Python package version is declared", {
  # A floor, not an equality: the R package wraps the Python API rather than
  # reimplementing it, so a newer Python mycoamr is fine. This test asserted
  # `==` and so encoded a pin that rejected any Python release ahead of the
  # R package.
  requirements <- reticulate::py_require()
  expect_true("mycoamr>=0.1.0" %in% requirements$packages)
  expect_false("mycoamr==0.1.0" %in% requirements$packages)
})

test_that("package namespace is loadable", {
  expect_true(exists("annotate_vcf"))
  expect_true(exists("mycoamr_python_version"))
})

test_that("Python bridge reports the package version", {
  skip_if_no_basilisk()
  # Compare against what Python itself reports, not a literal. This asserted
  # "0.1.0" and broke the moment the package released 1.0.0.
  reported <- in_python(function() {
    as.character(reticulate::import("mycoamr")$`__version__`)
  })
  expect_equal(mycoamr_python_version(), reported)
  expect_match(mycoamr_python_version(), "^[0-9]+[.][0-9]+[.][0-9]+")
})

test_that("the Python half is pinned by the basilisk environment", {
  # There is no version floor to negotiate any more. The Python package is
  # vendored into inst/mycoamr-python and pip-installed into a basilisk
  # environment, so the two halves ship together and cannot drift: what used
  # to be a `mycoamr>=x` requirement handed to reticulate is now a property
  # of the environment definition. Bioconductor requires this, because it
  # accepts dependencies only from CRAN or Bioconductor and the Python
  # package is on neither.
  expect_s4_class(mycoamr:::mycoamr_env, "BasiliskEnvironment")

  # The vendored tree must actually be installed, since that is what pip
  # builds the Python package from. Checked through system.file rather than
  # basilisk's internals: reaching into another package's unexported
  # accessors is what BiocCheck exists to catch.
  vendored <- system.file("mycoamr-python", package = "mycoamr")
  expect_true(nzchar(vendored))
  expect_true(file.exists(file.path(vendored, "pyproject.toml")))
  expect_true(file.exists(file.path(vendored, "src", "mycoamr", "__init__.py")))

  # And the version pinned in the vendored metadata must be the version the
  # running interpreter reports. If the vendored copy ever went stale this is
  # where it shows, rather than in a wrong number from a cohort report.
  skip_if_no_basilisk()
  declared <- sub(
    '^version *= *"([^"]+)".*$', "\\1",
    grep("^version *=",
         readLines(file.path(vendored, "pyproject.toml")),
         value = TRUE)[1]
  )
  expect_identical(declared, mycoamr_python_version())
})

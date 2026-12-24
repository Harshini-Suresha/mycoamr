# Python reaches this package through basilisk, not through whatever
# interpreter reticulate finds. `reticulate::py_available(initialize = TRUE)`
# was the old guard; it initialises reticulate's own Python, which under
# basilisk is the wrong interpreter and, on a machine with no build
# toolchain, provokes an attempt to compile one. The honest question is
# whether this package's own environment can start, so that is what is asked.
skip_if_no_basilisk <- function() {
  ok <- tryCatch(
    {
      mycoamr_python_version()
      TRUE
    },
    error = function(e) FALSE
  )
  testthat::skip_if_not(ok, "the package's basilisk environment is unavailable")
}

# Run a snippet in the package's environment, for tests that need to ask
# Python something directly rather than through an exported function.
in_python <- function(fun, ...) {
  mycoamr:::py_run(fun, ...)
}

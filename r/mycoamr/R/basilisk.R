# The Python environment this package runs against.
#
# Bioconductor accepts dependencies only from CRAN or Bioconductor, so this
# package cannot ask pip for a library that lives on neither. basilisk's
# `paths=` argument is the sanctioned way round that: the Python half of
# mycoamr is vendored into `inst/mycoamr-python` and pip-installed into a
# pinned conda environment that Bioconductor's own machinery manages, rather
# than into whatever interpreter reticulate happens to find.
#
# The two runtime dependencies are pinned exactly, as basilisk expects, so
# that the environment is reproducible: a result computed here is computed
# against known versions, not against whatever resolved on the day.
#
# The vendored tree is written by tools/vendor_python_for_r.py and checked by
# tests/test_vendored_python_matches.py. Never edit it by hand.

#' @importFrom basilisk BasiliskEnvironment
mycoamr_env <- basilisk::BasiliskEnvironment(
  envname = "mycoamr_env",
  pkgname = "mycoamr",
  packages = c(
    "pandas=3.1.2",
    "platformdirs=4.15.0"
  ),
  channels = "conda-forge",
  paths = "mycoamr-python"
)

#' Run a function inside the package's Python environment
#'
#' Every call that crosses into Python goes through here, so the environment
#' is started and stopped in one place rather than at each call site. The
#' function is handed its inputs as named arguments and imports what it needs
#' itself: basilisk may evaluate it in a separate process, where a closure
#' over this package's internals would not survive the trip.
#'
#' @param fun A function whose arguments are supplied through `...`.
#' @param ... Named arguments passed to `fun`.
#'
#' @return Whatever `fun` returns, converted to R.
#' @keywords internal
#' @noRd
py_run <- function(fun, ...) {
  proc <- basilisk::basiliskStart(mycoamr_env, testload = "mycoamr")
  on.exit(basilisk::basiliskStop(proc), add = TRUE)
  basilisk::basiliskRun(proc, fun = fun, ...)
}

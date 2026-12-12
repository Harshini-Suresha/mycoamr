# Clean-environment installation check

Run this in a fresh virtual environment before a release.

```bash
python -m venv /tmp/mycoamr-clean
source /tmp/mycoamr-clean/bin/activate
python -m pip install --upgrade pip
python -m pip install ".[dev]"
pytest -q
python -m build
twine check dist/*
python -m pip check
```

The GitHub Actions matrix also installs the built Python package (not an
editable checkout) on Linux and macOS with Python 3.10, 3.11 and 3.12.

For R:

```r
install.packages(c("reticulate", "testthat", "jsonlite"))
reticulate::use_python("/absolute/path/to/clean/python", required = TRUE)
install.packages("r/mycoamr", repos = NULL, type = "source")
```

The selected Python environment must have the local `mycoamr` project installed
(`python -m pip install .`) before R starts. Then verify the built R package:

```bash
R CMD build r/mycoamr
RETICULATE_PYTHON=/absolute/path/to/clean/python \
  R CMD check --no-manual mycoamr_0.1.0.tar.gz
```

`R CMD check` runs the shared Python/R golden-output fixture. The clean-install
record should be attached to the release checklist.

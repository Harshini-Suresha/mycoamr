# Validation environment

The local release checks were run on macOS 27.2.1 (Apple Silicon) with:

- Python 3.13.2
- `mycoamr` 0.1.0
- pandas 3.1.2 and platformdirs 4.14.10
- statsmodels 0.15.0, scipy 1.18.1 and patsy 1.0.3 (cohort mixed-effects
  model)
- pytest 9.2.0, pytest-cov 7.1.0, Ruff 0.17.6, mypy 2.4.1
- build 1.6.1 and Twine 7.0.0
- R 4.6.2, reticulate 1.47.0, testthat 3.3.2 and jsonlite 2.0.0
- GATK 4.6.2.0 (HTSJDK 4.2.0) with OpenJDK 27.0.1.1 for the orthogonal
  caller check; GATK is a validation-only dependency and is not required by
  the package

`requirements-validation.txt` records the exact Python environment snapshot.
It is for reproducing this Python 3.13.2 validation environment; the supported
Python 3.10–3.12 CI matrix installs from `pyproject.toml` instead.

From the repository root, recreate and run the Python checks with:

```bash
python3.13 -m venv .venv-validation
source .venv-validation/bin/activate
python -m pip install -r requirements-validation.txt
python -m pip install --no-deps .
pytest -q
ruff check .
mypy src
python -m build --wheel --sdist
twine check dist/*
python -m pip check
```

For R, install the source package into a clean R library after installing the
Python project into the Python environment that reticulate will use:

```bash
R CMD build r/mycoamr
RETICULATE_PYTHON=/absolute/path/to/python \
  R CMD check --no-manual mycoamr_0.1.0.tar.gz
```

The check runs the same shared fixtures for annotation, LOH with coverage, and
compound-heterozygosity phase output.

## Latest local verification

- Fresh Python 3.13 environment: package install succeeded from both the
  built wheel and sdist. The current tree passes **614 tests locally**; the
  earlier 599- and 607-test snapshots predate the atlas negative-control,
  GATK/atlas-merge and related checks.
- The pre-registered cohort mixed-effects model was fitted with statsmodels
  0.15.0 (37 isolates, 10 patients, converged); earlier saved reports were
  generated without statsmodels and recorded it as unavailable.
- Wheel and sdist built; `twine check` and `pip check` passed.
- Ruff and mypy passed on the working environment.
- R 4.6.2 source-package build and `R CMD check --no-manual`: **Status: OK**.
- Installed R package matched the shared annotation, LOH and phase golden
  outputs using the installed Python package.

The hosted CI run on the private verification branch passed all six
Linux/macOS × Python 3.10–3.12 jobs and the R package check. See
<https://github.com/Harshini-Suresha/mycoamr/actions/runs/49039713889>.
The package remains version `0.1.0`.

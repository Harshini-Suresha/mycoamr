# Release checklist — verified state and remaining gated steps

Status as of 2026-12-15. Public release is **deferred by author
decision** (see `manuscript/bioinformatics_draft.md` §Data/code
availability); nothing below uploads or publishes anything. This file
records what was verified locally so the eventual release is mechanical.

## Verified locally (2026-12-15)

- [x] Wheel + sdist build from a clean tree (`python -m build`):
  `dist/mycoamr-0.1.0-py3-none-any.whl`, `dist/mycoamr-0.1.0.tar.gz`.
- [x] `twine check` passes on both distributions.
- [x] Clean-venv install of the wheel (`python3 -m venv`, pip install,
  `pip check` clean), import + `__all__` exports present.
- [x] Clean-venv end-to-end smoke: `annotate_vcf` on
  `data/batch4/vcf/SRR1542425.csq.vcf.gz` returns calls + provenance
  (database release `FungAMR_070425`).
- [x] Full test suite, ruff, mypy clean (counts in README badge).
- [x] R package: `R CMD check --no-manual` → `Status: OK`.
- [x] Version consistency: `pyproject.toml`, `src/mycoamr/__init__.py`
  (`__version__`), `CITATION.cff`, `.zenodo.json` all `0.1.0`;
  CHANGELOG `[Unreleased]` matches.

## Remaining gated steps (require the author, in order)

1. Merge the working branch to `main` and push (`main` currently trails
   the CI-validation branch; do not tag from the side branch).
2. Decide the public-release version tag (`v0.1.0` for a first public
   release while the API moves, per `ROADMAP.md` §2 — `v1.0.0` only when
   the validation programme in `ROADMAP.md` Phase 3 is complete).
3. Make the GitHub repository public (currently private) — irreversible
   in effect, hence gated on the author.
4. Enable Zenodo–GitHub integration, then push the tag to mint the DOI;
   cite the DOI in `CITATION.cff` before PyPI.
5. TestPyPI upload + clean install from TestPyPI, then PyPI
   (`twine upload dist/*`). PyPI version numbers are permanent.
6. R distribution (r-universe/CRAN) from the verified source package.
7. Bioconda recipe (optional, not a blocker).

## Before tagging

- Re-read `CHANGELOG.md` "Known limits" against the tagged tree.
- Confirm test-count badge and STRATEGY/ROADMAP counts match the tree.
- Confirm no `first`-priority language remains (search: `first ever`,
  `no existing tool`, `none is an importable` — bounded contribution
  wording only, per `notes/prior-art-search.md`).

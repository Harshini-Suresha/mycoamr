# Distribution channels

Where mycoamr is published, and what each remaining channel needs.
Checked 2026-12-23.

## Live

### PyPI — DONE
`pip install mycoamr` installs 1.0.0 (wheel + sdist, MIT, requires-python
>= 3.10). Published 2026-12-23. Verified by installing from the index into
a clean virtual environment, not from the local wheel: the package imports,
reports 1.0.0, reproduces manuscript Listing 1 exactly at 2.11e-05, and the
`mycoamr` CLI entry point runs.

### Zenodo — DONE
Concept DOI 10.5281/zenodo.25265235.

## CRAN — WRONG TARGET, do not submit

The R package cannot go to CRAN as it stands, and this is not a matter of
polish.

`r/mycoamr/DESCRIPTION` declares `Imports: basilisk`. basilisk is a
**Bioconductor** package, not a CRAN one, confirmed three ways on
2026-12-23:

- `https://cran.r-project.org/package=basilisk` -> 404 after redirects
- `https://crandb.r-pkg.org/basilisk` -> `{"error":"not_found"}`
- `https://bioconductor.org/packages/basilisk/` -> 200

CRAN requires a package's dependencies to be on CRAN or in base R. A
package importing a Bioconductor-only package is not acceptable there.

The DESCRIPTION also carries a `biocViews:` field (`Software, Genetics,
VariantAnnotation, Sequencing`). biocViews is Bioconductor's own metadata
and has no meaning on CRAN. Its presence means the package was deliberately
configured for Bioconductor.

So the R package already has a target, and it is not CRAN. Earlier notes in
this project suggesting CRAN were wrong.

## Bioconductor — the correct R target, BLOCKED

The right home for the R package, and it fits: Bioconductor is where this
field looks for R genomics packages, and the biocViews terms are already
declared.

Blocked on two things, in order:

1. **The basilisk integration is unfinished.** As of 2026-12-23 the `r/`
   tree has uncommitted work in progress: `R/basilisk.R`,
   `inst/mycoamr-python/` and `tests/testthat/helper-basilisk.R` are
   untracked, and DESCRIPTION, NAMESPACE, `R/mycoamr.R`, five test files
   and the vignette are modified. Submitting against a half-finished
   Python-provisioning layer would fail review.
2. **The repository is not pushed.** Bioconductor review works from a
   public git repository.

Submission is by opening an issue on `Bioconductor/Contributions`, not a
pull request. The package must pass `R CMD check` and `R CMD BiocCheck`.
Review is by a human and takes weeks, and packages are only added at a
release cycle, so this is not a same-day channel.

## Bioconda — recipe ready

Recipe at `packaging/bioconda/mycoamr/meta.yaml`, built from the published
PyPI sdist.

- `noarch: python`, built with pip from the sdist
- sha256 `efde637321ac0cf1628bc0758d8c463de85b843c8835dfcbef0e8e40029fdf1e`,
  verified by downloading the sdist and hashing it, not taken on trust from
  the API
- source URL verified to resolve (HTTP 200, 314588 bytes)
- run requirements mirror the published metadata exactly: python >= 3.10,
  pandas >= 2.0, platformdirs >= 4.0. The `bcf`, `dev` and `stats` extras
  are deliberately not run dependencies.
- tests import `mycoamr` and `mycoamr.zygosity` and run the CLI
- `conda render` succeeds (`final: true`)
- **`conda build` succeeds.** Run 2026-12-23 against conda-forge and
  bioconda with conda-build 25.5.0. Produced
  `mycoamr-1.0.0-py_0.conda` (162368 bytes, noarch). The recipe's own test
  stage ran and passed: `import mycoamr` and `import mycoamr.zygosity`
  both succeeded, `mycoamr --help` printed the subcommands, and
  `mycoamr --version` printed `mycoamr 1.0.0`. No errors or tracebacks in
  the log. Nothing was uploaded: `anaconda_upload is not set`.

Submission is a pull request to `bioconda/bioconda-recipes` adding
`recipes/mycoamr/meta.yaml`. That is a public contribution to someone
else's repository, so it is the user's call to make, not an automatic step.

Note that Bioconda builds from the PyPI sdist, so the recipe pins what is
already published and does not depend on the local commits being pushed.

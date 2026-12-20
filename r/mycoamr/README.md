# mycoamr R package

`mycoamr` exposes the Python `mycoamr` library as an R interface. On load, the
R package declares the matching Python package version through reticulate.
With a clean R session, reticulate can provision a managed Python environment
automatically. To select a specific Python environment, configure it before
loading `mycoamr` and install the matching Python package there:

```sh
python -m pip install "mycoamr==0.1.0"
```

```r
install.packages("reticulate")
install.packages("r/mycoamr", repos = NULL, type = "source")

# Optional: set this before loading mycoamr if using a specific interpreter.
reticulate::use_python("/path/to/python", required = TRUE)
library(mycoamr)
mycoamr_python_version()
calls <- annotate_vcf(
  "isolate.vcf",
  species = "Candida albicans",
  declared_ploidy = 2,
  phase = TRUE,
  loh = TRUE,
  coverage_path = "isolate.coverage.bed",
  coverage_format = "bed"
)
str(calls)
```

The R package is a bridge, not a separate algorithm implementation. Python
remains the reference implementation. `declared_ploidy` is recorded as
provenance only; genotypes and allele fractions drive interpretation. This
function supports the same optional LOH scan, coverage input, compound
heterozygosity analysis, and Bayesian zygosity/LOH posteriors
(`zygosity_posterior` / `loh_posterior`, with parameters recorded in
provenance) as the Python API. LOH needs a genome-wide VCF;
coverage is recommended to distinguish an LOH tract from a region with no
mapped reads. Phasing uses VCF phase when available and reports unresolved
results otherwise. With a local database file, its SHA-256 digest is recorded
unless `database_release` is provided explicitly.

## Cohort analysis and calibration

Beyond per-variant annotation, the R interface exposes the cohort layer and
the calibration scorers:

```r
report <- cohort_report(
  manifest_path = "data/ford2015_cohort.tsv",
  results = c("data/validation/kaggle_batch1/vcf", "data/batch4/vcf"),
  species = "Candida albicans",
  plan_path = "ANALYSIS_PLAN.md",
  markdown_path = "cohort.md"
)
report$primary$rho

isolates <- cohort_load_manifest("data/ford2015_cohort.tsv")

posteriors <- rbind(c(0.9, 0.05, 0.05), c(0.1, 0.8, 0.1))
calibration_scores(posteriors, c(0L, 1L))
reliability_table(posteriors, c(0L, 1L), bin_width = 0.5)
```

`cohort_report` runs the same analysis as `python -m mycoamr.cohort` and
returns the report structure the JSON output records, including the
pre-registration plan SHA-256.

The LOH atlas is not exposed here. It has no Python library API either,
existing only as scripts under `examples/`, so there is nothing to wrap.
This is the deliberate scope boundary of the R package — annotation and
reporting, cohort analysis and calibration (16 exports), not a mirror of
the full Python top-level surface — pinned by
`tests/test_r_scope_boundary.py` in the repository root.

## Primitives, simulation and benchmarking

The per-site posterior, the synthetic generators and the benchmark helpers
are exposed too, so a calibration claim can be reproduced entirely from R:

```r
zygosity_posterior_from_counts(20, 20)          # balanced site -> het

benchmark_scenarios()                            # including misspecified ones

counts <- simulate_zygosity_counts("well_specified", depth = 60, reps = 500)
posteriors <- t(vapply(seq_len(nrow(counts)), function(i) {
  p <- zygosity_posterior_from_counts(counts$ref_depth[i], counts$alt_depth[i])
  c(p$hom_ref, p$het, p$hom_alt)
}, numeric(3)))
calibration_scores(posteriors, counts$truth)

synthetic_calibration_grid(depths = c(30L, 100L), reps = 500)
simulate_loh_vcf("loh.vcf")
wilson_interval(8, 10)
```

What remains Python-only is the command-line pipelines, which have no
meaning as R calls, and the LOH atlas, which has no Python library API
either.

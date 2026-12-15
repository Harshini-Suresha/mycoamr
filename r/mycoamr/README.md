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

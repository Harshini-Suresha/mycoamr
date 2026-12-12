# mycoamr R package

`mycoamr` exposes the Python `mycoamr` library as an R interface. Install the
Python package into a known environment first, then select that environment
before loading the R package:

```sh
# Run from the repository root.
python -m pip install .
```

```r
install.packages("reticulate")
reticulate::use_python("/path/to/python", required = TRUE)
install.packages("r/mycoamr", repos = NULL, type = "source")

library(mycoamr)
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
function supports the same optional LOH scan, coverage input, and compound
heterozygosity analysis as the Python API. LOH needs a genome-wide VCF;
coverage is recommended to distinguish an LOH tract from a region with no
mapped reads. Phasing uses VCF phase when available and reports unresolved
results otherwise. With a local database file, its SHA-256 digest is recorded
unless `database_release` is provided explicitly.

library(mycoamr)

canonicalize <- function(value) {
  if (!is.list(value)) {
    return(value)
  }
  if (!is.null(names(value))) {
    value <- value[order(names(value))]
  }
  lapply(value, canonicalize)
}

database <- system.file("extdata", "parity", "parity.tsv", package = "mycoamr")
compare_golden <- function(actual, expected_path, coverage = NULL) {
  actual$provenance$vcf <- "<VCF>"
  if (!is.null(coverage)) {
    actual$provenance$coverage <- "<COVERAGE>"
  }
  expected <- jsonlite::fromJSON(expected_path, simplifyVector = FALSE)
  if (!isTRUE(all.equal(
    canonicalize(actual),
    canonicalize(expected),
    check.attributes = FALSE
  ))) {
    stop("R output does not match the shared Python golden output")
  }
}

fixture <- function(name) {
  system.file("extdata", "parity", name, package = "mycoamr")
}

vcf <- fixture("parity.vcf")
expected <- fixture("expected.json")
if (!nzchar(vcf) || !nzchar(database) || !nzchar(expected)) {
  stop("The installed mycoamr package is missing its annotation parity fixtures")
}
compare_golden(
  annotate_vcf(
    vcf, "Candida albicans", declared_ploidy = 2L,
    database_path = database, database_name = "parity-fixture",
    sample = "PARITY"
  ),
  expected
)

analysis_vcf <- fixture("analysis.vcf")
coverage <- fixture("coverage.bed")
analysis_expected <- fixture("analysis-expected.json")
if (!nzchar(analysis_vcf) || !nzchar(coverage) || !nzchar(analysis_expected)) {
  stop("The installed mycoamr package is missing its LOH/phase parity fixtures")
}
compare_golden(
  annotate_vcf(
    analysis_vcf, "Candida albicans",
    database_path = database, database_name = "parity-fixture",
    sample = "PARITY", loh = TRUE, coverage_path = coverage,
    coverage_format = "bed", loh_window = 100L, phase = TRUE
  ),
  analysis_expected,
  coverage = coverage
)

message("R/Python annotation, LOH and phase outputs match the shared fixtures")

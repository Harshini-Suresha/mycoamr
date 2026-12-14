.onLoad <- function(libname, pkgname) {
  version <- utils::packageVersion(pkgname)
  reticulate::py_require(sprintf("mycoamr==%s", version))
}

mycoamr_module <- function() {
  reticulate::import("mycoamr", delay_load = TRUE)
}

#' Return the installed Python mycoamr version
#'
#' @return Character string.
#' @export
mycoamr_python_version <- function() {
  as.character(mycoamr_module()$`__version__`)
}

#' Annotate a fungal AMR VCF
#'
#' Requires the Python `mycoamr` package to be installed and available to
#' reticulate. Alignment, VCF calling and protein consequence annotation
#' remain upstream responsibilities.
#'
#' @param vcf_path Path to a VCF or VCF.gz file.
#' @param species Canonical fungal species name.
#' @param declared_ploidy 1 for haploid or 2 for diploid. Recorded as
#'   provenance only; it does not change genotype or allele-fraction
#'   interpretation.
#' @param database_path Optional local FungAMR TSV path.
#' @param database_name Database label used in the report.
#' @param database_release Optional database release label. Local files
#'   otherwise receive a SHA-256 digest in the report.
#' @param sample Optional isolate identifier.
#' @param isolate Optional report identifier. Defaults to the selected VCF
#'   sample name, then the VCF filename.
#' @param thresholds Optional zygosity preset name.
#' @param pass_only Drop variants that fail VCF filters.
#' @param allow_info_af Permit INFO/AF as a sample allele fraction.
#' @param all_genes Report all genes rather than only curated panel/database
#'   genes.
#' @param loh Run the genome-wide loss-of-heterozygosity scan.
#' @param coverage_path Optional BED or samtools-depth coverage file. Requires
#'   \code{loh = TRUE}.
#' @param coverage_format Coverage format: \code{"auto"}, \code{"bed"} or
#'   \code{"depth"}.
#' @param loh_window Optional LOH window size in bases.
#' @param phase Analyse compound heterozygosity using phase in the VCF.
#'
#' @return A named R list with calls, reports, and provenance. LOH and
#'   compound-heterozygosity sections are present when requested.
#' @export
annotate_vcf <- function(vcf_path,
                         species,
                         declared_ploidy = 2L,
                         database_path = NULL,
                         database_name = "fungamr",
                         database_release = NULL,
                         sample = NULL,
                         isolate = NULL,
                         thresholds = NULL,
                         pass_only = FALSE,
                         allow_info_af = FALSE,
                         all_genes = FALSE,
                         loh = FALSE,
                         coverage_path = NULL,
                         coverage_format = c("auto", "bed", "depth"),
                         loh_window = NULL,
                         phase = FALSE) {
  if (!file.exists(vcf_path)) {
    stop("vcf_path does not exist: ", vcf_path)
  }
  if (length(declared_ploidy) != 1L ||
      !is.numeric(declared_ploidy) ||
      is.na(declared_ploidy) ||
      !is.finite(declared_ploidy) ||
      declared_ploidy != as.integer(declared_ploidy) ||
      !declared_ploidy %in% c(1L, 2L)) {
    stop("declared_ploidy must be 1 (haploid) or 2 (diploid)")
  }
  if (!is.null(database_release) &&
      (!is.character(database_release) ||
       length(database_release) != 1L ||
       is.na(database_release) ||
       !nzchar(trimws(database_release)))) {
    stop("database_release must be one non-empty string when provided")
  }
  for (name in c("pass_only", "allow_info_af", "all_genes", "loh", "phase")) {
    value <- get(name)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      stop(name, " must be TRUE or FALSE")
    }
  }
  coverage_format <- match.arg(coverage_format)
  if (!is.null(coverage_path) && !file.exists(coverage_path)) {
    stop("coverage_path does not exist: ", coverage_path)
  }
  if (!is.null(coverage_path) && !loh) {
    stop("coverage_path requires loh = TRUE")
  }
  if (!is.null(loh_window) &&
      (!is.numeric(loh_window) ||
       length(loh_window) != 1L ||
       is.na(loh_window) ||
       !is.finite(loh_window) ||
       loh_window != as.integer(loh_window) ||
       loh_window <= 0)) {
    stop("loh_window must be a positive integer")
  }
  if (!is.null(loh_window) && !loh) {
    stop("loh_window requires loh = TRUE")
  }
  if (!is.null(thresholds) &&
      (!is.character(thresholds) ||
       length(thresholds) != 1L ||
       is.na(thresholds) ||
       !nzchar(trimws(thresholds)))) {
    stop("thresholds must be one non-empty preset name")
  }

  result <- mycoamr_module()$annotate_vcf(
    vcf_path = normalizePath(vcf_path, winslash = "/", mustWork = TRUE),
    species = species,
    declared_ploidy = as.integer(declared_ploidy),
    database_path = database_path,
    database_name = database_name,
    database_release = database_release,
    sample = sample,
    isolate = isolate,
    thresholds = thresholds,
    pass_only = pass_only,
    allow_info_af = allow_info_af,
    all_genes = all_genes,
    loh = loh,
    coverage_path = coverage_path,
    coverage_format = coverage_format,
    loh_window = loh_window,
    phase = phase
  )
  reticulate::py_to_r(result)
}

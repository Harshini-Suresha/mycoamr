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
#' @param zygosity_posterior Attach the beta-binomial zygosity posterior
#'   \code{P(AA), P(Aa), P(aa)} to every call, from retained read counts.
#' @param loh_posterior Attach the coverage-aware LOH HMM posterior
#'   \code{P(LOH)} to every call. \code{loh_window} and
#'   \code{coverage_path} may be supplied with this alone.
#' @param posterior_priors Zygosity posterior priors for (AA, Aa, aa).
#' @param posterior_error_rate Alt fraction expected at a hom site.
#' @param posterior_concentration Beta-binomial concentration.
#' @param loh_hmm_mean_tract LOH HMM prior mean tract length in bases.
#' @param loh_hmm_residual_rate LOH HMM heterozygosity rate relative to
#'   buffered state.
#' @param loh_hmm_posterior_threshold LOH HMM posterior needed to call
#'   a tract.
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
                         phase = FALSE,
                         zygosity_posterior = FALSE,
                         loh_posterior = FALSE,
                         posterior_priors = c(0.6, 0.3, 0.1),
                         posterior_error_rate = 0.01,
                         posterior_concentration = 20,
                         loh_hmm_mean_tract = 1000000L,
                         loh_hmm_residual_rate = 0.02,
                         loh_hmm_posterior_threshold = 0.8) {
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
  for (name in c("pass_only", "allow_info_af", "all_genes", "loh", "phase",
                 "zygosity_posterior", "loh_posterior")) {
    value <- get(name)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      stop(name, " must be TRUE or FALSE")
    }
  }
  coverage_format <- match.arg(coverage_format)
  if (!is.null(coverage_path) && !file.exists(coverage_path)) {
    stop("coverage_path does not exist: ", coverage_path)
  }
  if (!is.null(coverage_path) && !loh && !loh_posterior) {
    stop("coverage_path requires loh = TRUE or loh_posterior = TRUE")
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
  if (!is.null(loh_window) && !loh && !loh_posterior) {
    stop("loh_window requires loh = TRUE or loh_posterior = TRUE")
  }
  if (length(posterior_priors) != 3L ||
      !is.numeric(posterior_priors) ||
      any(is.na(posterior_priors)) ||
      any(!is.finite(posterior_priors)) ||
      any(posterior_priors < 0) ||
      sum(posterior_priors) <= 0) {
    stop("posterior_priors must be 3 finite non-negative numbers summing above zero")
  }
  if (length(posterior_error_rate) != 1L ||
      !is.numeric(posterior_error_rate) ||
      is.na(posterior_error_rate) ||
      !is.finite(posterior_error_rate) ||
      posterior_error_rate <= 0 || posterior_error_rate >= 0.5) {
    stop("posterior_error_rate must be in (0, 0.5)")
  }
  if (length(posterior_concentration) != 1L ||
      !is.numeric(posterior_concentration) ||
      is.na(posterior_concentration) ||
      !is.finite(posterior_concentration) ||
      posterior_concentration <= 0) {
    stop("posterior_concentration must be positive")
  }
  if (length(loh_hmm_mean_tract) != 1L ||
      !is.numeric(loh_hmm_mean_tract) ||
      is.na(loh_hmm_mean_tract) ||
      !is.finite(loh_hmm_mean_tract) ||
      loh_hmm_mean_tract != as.integer(loh_hmm_mean_tract) ||
      loh_hmm_mean_tract <= 0) {
    stop("loh_hmm_mean_tract must be a positive integer")
  }
  if (length(loh_hmm_residual_rate) != 1L ||
      !is.numeric(loh_hmm_residual_rate) ||
      is.na(loh_hmm_residual_rate) ||
      !is.finite(loh_hmm_residual_rate) ||
      loh_hmm_residual_rate < 0 || loh_hmm_residual_rate >= 1) {
    stop("loh_hmm_residual_rate must be in [0, 1)")
  }
  if (length(loh_hmm_posterior_threshold) != 1L ||
      !is.numeric(loh_hmm_posterior_threshold) ||
      is.na(loh_hmm_posterior_threshold) ||
      !is.finite(loh_hmm_posterior_threshold) ||
      loh_hmm_posterior_threshold <= 0 ||
      loh_hmm_posterior_threshold >= 1) {
    stop("loh_hmm_posterior_threshold must be in (0, 1)")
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
    phase = phase,
    zygosity_posterior = zygosity_posterior,
    loh_posterior = loh_posterior,
    posterior_priors = posterior_priors,
    posterior_error_rate = posterior_error_rate,
    posterior_concentration = posterior_concentration,
    loh_hmm_mean_tract = as.integer(loh_hmm_mean_tract),
    loh_hmm_residual_rate = loh_hmm_residual_rate,
    loh_hmm_posterior_threshold = loh_hmm_posterior_threshold
  )
  reticulate::py_to_r(result)
}

#' Species with a curated gene panel
#'
#' Thin reticulate wrapper over `mycoamr.panels.PANELS` in the Python
#' package: the panel definitions themselves are not reimplemented in R.
#'
#' @examples
#' panel_species()
#'
#' @return Character vector of canonical species names.
#' @export
panel_species <- function() {
  panels <- reticulate::import("mycoamr.panels", delay_load = TRUE)
  keys <- names(reticulate::py_to_r(panels$PANELS))
  vapply(keys, function(key) {
    as.character(panels$get_panel(key)$species)
  }, character(1), USE.NAMES = FALSE)
}

#' Genes in the curated panel for a species
#'
#' @param species Canonical fungal species name.
#'
#' @examples
#' panel_genes("Candida albicans")
#'
#' @return Character vector of gene names. Errors when no panel exists
#'   for the species rather than returning an empty vector.
#' @export
panel_genes <- function(species) {
  if (!is.character(species) || length(species) != 1L ||
      is.na(species) || !nzchar(trimws(species))) {
    stop("species must be one non-empty string")
  }
  panels <- reticulate::import("mycoamr.panels", delay_load = TRUE)
  panel <- panels$get_panel(species)
  if (is.null(reticulate::py_to_r(panel))) {
    stop("no panel for species: ", species,
         " (see panel_species())")
  }
  genes <- reticulate::py_to_r(panel$genes)
  vapply(genes, function(gene) as.character(gene$name), character(1),
         USE.NAMES = FALSE)
}

#' Zygosity threshold presets
#'
#' @examples
#' zygosity_presets()
#'
#' @return Named list of presets; each entry is a list of fields
#'   (het_min, het_max, hom_alt_min, hom_ref_max, source), exactly as
#'   defined in the Python package.
#' @export
zygosity_presets <- function() {
  thresholds <- reticulate::import(
    "mycoamr.zygosity.thresholds", delay_load = TRUE
  )
  reticulate::py_to_r(thresholds$PRESETS)
}

#' Annotate a VCF and return calls as a data frame
#'
#' Convenience wrapper around [annotate_vcf()]: identical arguments
#' (passed through `...`), but the call list is bound into a single
#' data frame with one row per call and a column per call field.
#' Fields present in some calls only (e.g. posteriors when requested)
#' become columns with `NA` where a call lacks them.
#'
#' @param ... Arguments to [annotate_vcf()].
#'
#' @examples
#' vcf <- system.file("extdata", "parity", "parity.vcf", package = "mycoamr")
#' database <- system.file("extdata", "parity", "parity.tsv", package = "mycoamr")
#' if (nzchar(vcf) && nzchar(database)) {
#'   calls <- annotate_calls_df(vcf, species = "Candida albicans",
#'                              database_path = database, sample = "PARITY")
#'   head(calls)
#' }
#'
#' @return A data frame of calls (zero rows when no calls are reported).
#' @export
annotate_calls_df <- function(...) {
  result <- annotate_vcf(...)
  calls <- result$calls
  if (is.null(calls) || length(calls) == 0L) {
    return(data.frame())
  }
  columns <- unique(unlist(lapply(calls, names), use.names = FALSE))
  rows <- lapply(calls, function(call) {
    row <- lapply(columns, function(name) {
      value <- call[[name]]
      if (is.null(value) || length(value) == 0L) NA else value
    })
    names(row) <- columns
    as.data.frame(row, stringsAsFactors = FALSE, check.names = FALSE)
  })
  do.call(rbind, rows)
}

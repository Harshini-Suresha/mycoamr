# The Python version is no longer a floor to be negotiated at load time. The
# interpreter and the Python mycoamr are both pinned by the basilisk
# environment in R/basilisk.R, and the vendored copy is built from this
# repository's own src/mycoamr, so the two halves cannot drift apart: a
# mismatch is a stale vendored tree, which the test suite fails on rather
# than discovering at runtime.

#' Return the Python mycoamr version backing this package
#'
#' Read from the vendored copy inside the package's own basilisk environment,
#' so it reports what this installation will actually run, not whatever
#' Python happens to be on the path.
#'
#' @return Character string.
#' @export
mycoamr_python_version <- function() {
  py_run(function() {
    mod <- reticulate::import("mycoamr")
    as.character(mod$`__version__`)
  })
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

  # normalizePath stays out here: it resolves against the caller's working
  # directory, which basilisk's worker process does not share. The arguments
  # travel as one list rather than twenty-five named ones.
  arguments <- list(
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
  py_run(function(arguments) {
    mod <- reticulate::import("mycoamr")
    reticulate::py_to_r(do.call(mod$annotate_vcf, arguments))
  }, arguments = arguments)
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
  py_run(function() {
    panels <- reticulate::import("mycoamr.panels")
    keys <- names(reticulate::py_to_r(panels$PANELS))
    vapply(keys, function(key) {
      as.character(panels$get_panel(key)$species)
    }, character(1), USE.NAMES = FALSE)
  })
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
  found <- py_run(function(species) {
    panels <- reticulate::import("mycoamr.panels")
    panel <- panels$get_panel(species)
    if (is.null(reticulate::py_to_r(panel))) {
      return(NULL)
    }
    genes <- reticulate::py_to_r(panel$genes)
    vapply(genes, function(gene) as.character(gene$name), character(1),
           USE.NAMES = FALSE)
  }, species = species)
  # Raised out here rather than inside the worker: an error thrown in the
  # basilisk process arrives wrapped, and the species name is worth keeping
  # in the message a caller actually sees.
  if (is.null(found)) {
    stop("no panel for species: ", species,
         " (see panel_species())")
  }
  found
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
  # Each preset is a Python dataclass. Handing the objects back would hand
  # back references into a process that has since stopped, so `$het_min` on
  # one would read NULL rather than a threshold; they are flattened to named
  # lists inside the worker, where the attributes can still be read. asdict()
  # is used rather than naming the fields, so a field added upstream appears
  # here without this function having to learn about it.
  py_run(function() {
    thresholds <- reticulate::import("mycoamr.zygosity.thresholds")
    dataclasses <- reticulate::import("dataclasses")
    lapply(
      reticulate::py_to_r(thresholds$PRESETS),
      function(preset) reticulate::py_to_r(dataclasses$asdict(preset))
    )
  })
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

# ---------------------------------------------------------------------------
# Cohort analysis
#
# The R side previously stopped at per-variant annotation. These wrappers
# expose the cohort layer, which is where the serial and cross-sectional
# endpoints are computed. The atlas is deliberately absent: it has no Python
# library API either, living only in the repository's example scripts, so
# there is nothing here to wrap and pretending otherwise would be worse than
# the gap.
# ---------------------------------------------------------------------------

# A ResistanceIndex is a live Python object, so it cannot be handed back
# across basilisk's process boundary -- it is only meaningful inside the
# interpreter that built it. It is therefore constructed where it is used,
# inside cohort_report's worker, rather than returned from a function of its
# own as it was when reticulate shared this process.

#' Read a cohort manifest
#'
#' @param path Path to the tab-separated cohort manifest.
#'
#' @return A data frame with one row per isolate and the columns `run`,
#'   `isolate`, `patient`, `mic`, `mic_raw`, `mic_source` and `caution`.
#'   `mic` is `NA` where the manifest records no usable MIC.
#' @export
cohort_load_manifest <- function(path) {
  if (!is.character(path) || length(path) != 1L) {
    stop("`path` must be a single file path", call. = FALSE)
  }
  # The whole frame is assembled inside the worker: the isolates are Python
  # objects, so each `field()` reads them where they live and only the
  # finished columns cross back.
  py_run(function(path) {
    cohort <- reticulate::import("mycoamr.cohort")
    isolates <- cohort$load_manifest(path)
    field <- function(name, mode) {
      vapply(isolates, function(i) {
        value <- reticulate::py_to_r(i[[name]])
        if (is.null(value)) {
          if (identical(mode, "character")) NA_character_ else NA_real_
        } else if (identical(mode, "character")) {
          as.character(value)
        } else {
          as.numeric(value)
        }
      }, if (identical(mode, "character")) character(1) else numeric(1),
      USE.NAMES = FALSE)
    }
    data.frame(
      run = field("run", "character"),
      isolate = field("isolate", "character"),
      patient = field("patient", "character"),
      mic = field("mic", "numeric"),
      mic_raw = field("mic_raw", "character"),
      mic_source = field("mic_source", "character"),
      caution = field("caution", "character"),
      stringsAsFactors = FALSE
    )
  }, path = path)
}

#' Build a cohort report
#'
#' Runs the same cohort analysis as the `python -m mycoamr.cohort`
#' command: per-isolate metrics, the registered serial and cross-sectional
#' endpoints, multiplicity correction and the pre-registration plan hash.
#'
#' @param manifest_path Path to the cohort manifest.
#' @param results One or more directories of called VCFs.
#' @param species Canonical fungal species name.
#' @param database_path Optional local FungAMR TSV path. When `NULL` the
#'   release is fetched and cached by the Python library.
#' @param depths_path Optional coverage directories, matching `results`.
#' @param min_coverage Minimum usable genome fraction for an isolate.
#' @param plan_path Optional path to `ANALYSIS_PLAN.md`, whose SHA-256 is
#'   recorded in the report so results name the plan they were run under.
#' @param markdown_path Optional path to write the Markdown report to.
#'
#' @return A list: the full report structure, as the JSON report records it.
#' @export
cohort_report <- function(manifest_path,
                          results,
                          species,
                          database_path = NULL,
                          depths_path = NULL,
                          min_coverage = 0.95,
                          plan_path = NULL,
                          markdown_path = NULL) {
  if (!is.character(manifest_path) || length(manifest_path) != 1L) {
    stop("`manifest_path` must be a single file path", call. = FALSE)
  }
  if (!is.character(results) || length(results) < 1L) {
    stop("`results` must be one or more directory paths", call. = FALSE)
  }
  if (!is.character(species) || length(species) != 1L) {
    stop("`species` must be a single species name", call. = FALSE)
  }
  if (!is.numeric(min_coverage) || length(min_coverage) != 1L ||
      min_coverage < 0 || min_coverage > 1) {
    stop("`min_coverage` must be a single value in [0, 1]", call. = FALSE)
  }
  # The markdown is rendered inside the worker, where the Python report object
  # lives, but written out here: a file path is resolved against the caller's
  # working directory, which the worker process does not share.
  built <- py_run(function(manifest_path, results, species, database_path,
                           depths_path, min_coverage, plan_path, want_markdown) {
    fungamr <- reticulate::import("mycoamr.databases.fungamr")
    annotate <- reticulate::import("mycoamr.annotate")
    cohort <- reticulate::import("mycoamr.cohort")
    loaded <- fungamr$load(database_path)
    index <- annotate$ResistanceIndex(loaded[[1]], species)
    report <- cohort$build_report(
      manifest_path = manifest_path,
      results = as.list(results),
      index = index,
      depths_path = if (is.null(depths_path)) NULL else as.list(depths_path),
      min_coverage = min_coverage,
      plan_path = plan_path
    )
    list(
      report = reticulate::py_to_r(report),
      markdown = if (want_markdown) {
        as.character(cohort$render_markdown(report))
      } else {
        NULL
      }
    )
  }, manifest_path = manifest_path, results = results, species = species,
     database_path = database_path, depths_path = depths_path,
     min_coverage = min_coverage, plan_path = plan_path,
     want_markdown = !is.null(markdown_path))

  if (!is.null(markdown_path)) {
    writeLines(built$markdown, markdown_path)
  }
  built$report
}

# ---------------------------------------------------------------------------
# Calibration
#
# Posteriors are supplied as a three-column matrix, one row per site, giving
# P(AA), P(Aa) and P(aa). Truths are the matching genotype index, 0, 1 or 2.
# ---------------------------------------------------------------------------

as_scoring_inputs <- function(posteriors, truths) {
  posteriors <- as.matrix(posteriors)
  if (ncol(posteriors) != 3L) {
    stop("`posteriors` must have three columns: P(AA), P(Aa), P(aa)",
         call. = FALSE)
  }
  if (nrow(posteriors) != length(truths)) {
    stop("`posteriors` and `truths` must describe the same number of sites",
         call. = FALSE)
  }
  if (!all(truths %in% c(0L, 1L, 2L))) {
    stop("`truths` must be genotype indices 0, 1 or 2", call. = FALSE)
  }
  # Both sides are coerced here, in one place, and both must stay lists.
  # A length-1 R vector crosses into Python as a bare scalar, so a single
  # site previously reached a function that calls len() on its argument and
  # failed with "object of type 'int' has no len()". The failure is silent
  # for two or more sites, so coercing at each call site invited exactly one
  # of them to be forgotten; returning both from one helper removes that.
  list(
    posteriors = lapply(
      seq_len(nrow(posteriors)),
      function(i) as.numeric(posteriors[i, ])
    ),
    truths = as.list(as.integer(truths))
  )
}

#' Calibration scores for zygosity posteriors
#'
#' @param posteriors A three-column matrix or data frame of posteriors,
#'   one row per site, giving P(AA), P(Aa) and P(aa).
#' @param truths Integer vector of true genotype indices, 0, 1 or 2.
#' @param bin_width Reliability-bin width used for the calibration error.
#'
#' @return A list with `brier_score`, `log_loss`,
#'   `expected_calibration_error` and `n`. Lower is better throughout.
#' @export
calibration_scores <- function(posteriors, truths, bin_width = 0.05) {
  inputs <- as_scoring_inputs(posteriors, truths)
  py_run(function(inputs, bin_width) {
    bench <- reticulate::import("mycoamr.benchmark")
    table <- bench$reliability_table(
      inputs$posteriors, inputs$truths, bin_width = bin_width
    )
    list(
      brier_score =
        as.numeric(bench$brier_score(inputs$posteriors, inputs$truths)),
      log_loss =
        as.numeric(bench$log_loss(inputs$posteriors, inputs$truths)),
      expected_calibration_error =
        as.numeric(bench$expected_calibration_error(table)),
      n = length(inputs$truths)
    )
  }, inputs = inputs, bin_width = bin_width)
}

#' Reliability table for zygosity posteriors
#'
#' Bins predicted probabilities and reports the observed frequency in each
#' bin, which is what a calibration plot draws.
#'
#' @param posteriors A three-column matrix or data frame of posteriors,
#'   one row per site, giving P(AA), P(Aa) and P(aa).
#' @param truths Integer vector of true genotype indices, 0, 1 or 2.
#' @param bin_width Bin width between 0 and 1.
#'
#' @return A data frame, one row per occupied bin.
#' @export
reliability_table <- function(posteriors, truths, bin_width = 0.05) {
  if (!is.numeric(bin_width) || length(bin_width) != 1L ||
      bin_width <= 0 || bin_width >= 1) {
    stop("`bin_width` must be a single value in (0, 1)", call. = FALSE)
  }
  inputs <- as_scoring_inputs(posteriors, truths)
  rows <- py_run(function(inputs, bin_width) {
    bench <- reticulate::import("mycoamr.benchmark")
    reticulate::py_to_r(
      bench$reliability_table(
        inputs$posteriors, inputs$truths, bin_width = bin_width
      )
    )
  }, inputs = inputs, bin_width = bin_width)
  if (length(rows) == 0L) {
    return(data.frame())
  }
  columns <- names(rows[[1]])
  frame <- lapply(columns, function(column) {
    vapply(rows, function(row) as.numeric(row[[column]]), numeric(1))
  })
  names(frame) <- columns
  as.data.frame(frame, stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------------------
# Zygosity primitives, simulation and benchmark helpers
#
# These close the remaining gap between the Python and R surfaces. What is
# still absent is absent for a reason, not an oversight: the command-line
# pipelines, which have no meaning as R calls, and the LOH atlas, which has
# no Python library API either and lives only in the repository's example
# scripts.
# ---------------------------------------------------------------------------

#' Beta-binomial zygosity posterior from read counts
#'
#' The per-site primitive the annotation is built on, exposed directly so a
#' posterior can be computed for counts that did not come from a VCF.
#'
#' @param ref_depth Reference-supporting read count.
#' @param alt_depth Alternate-supporting read count.
#' @param priors Length-3 numeric vector of priors over homozygous
#'   reference, heterozygous and homozygous alternate. Must sum to 1.
#' @param error_rate Per-base sequencing error rate.
#' @param concentration Beta-binomial concentration; larger is closer to a
#'   binomial, smaller allows more overdispersion.
#'
#' @return A list with `hom_ref`, `het`, `hom_alt` and `most_likely`.
#' @export
zygosity_posterior_from_counts <- function(ref_depth,
                                           alt_depth,
                                           priors = c(0.6, 0.3, 0.1),
                                           error_rate = 0.01,
                                           concentration = 80) {
  for (name in c("ref_depth", "alt_depth")) {
    value <- get(name)
    if (!is.numeric(value) || length(value) != 1L || value < 0) {
      stop(sprintf("`%s` must be a single non-negative count", name),
           call. = FALSE)
    }
  }
  if (!is.numeric(priors) || length(priors) != 3L || any(priors < 0)) {
    stop("`priors` must be three non-negative values", call. = FALSE)
  }
  if (abs(sum(priors) - 1) > 1e-6) {
    stop("`priors` must sum to 1", call. = FALSE)
  }
  py_run(function(ref_depth, alt_depth, priors, error_rate, concentration) {
    zyg <- reticulate::import("mycoamr.zygosity")
    posterior <- zyg$posterior_from_counts(
      as.integer(ref_depth),
      as.integer(alt_depth),
      priors = priors,
      error_rate = error_rate,
      concentration = concentration
    )
    list(
      hom_ref = as.numeric(posterior$hom_ref),
      het = as.numeric(posterior$het),
      hom_alt = as.numeric(posterior$hom_alt),
      most_likely = as.character(posterior$most_likely)
    )
  }, ref_depth = ref_depth, alt_depth = alt_depth, priors = priors,
     error_rate = error_rate, concentration = concentration)
}

#' P(no wild-type copy) at a locus whose copy number is not two
#'
#' Amplified resistance loci are common -- gene-level amplification of
#' `ERG11` is a reported mechanism of azole resistance, and chromosome
#' duplication is a documented route to functional homozygosity at `TAC1` and
#' `MRR1`. A three-state posterior cannot describe them: an isolate with seven
#' of eight copies mutant is neither heterozygous nor homozygous, and reading
#' it as homozygous means treating the reference reads as error.
#'
#' `copy_numbers = 2` reproduces [zygosity_posterior_from_counts()] followed by
#' the buffering step exactly, so this is a generalisation rather than a second
#' model.
#'
#' The LOH update describes one haplotype replacing the other in a diploid and
#' is not applied above two copies; `p_loh` is then recorded but does not
#' re-weight the posterior, and a caveat says so. Partner variants clear only
#' the mass with exactly one wild-type copy remaining, since a partner occupies
#' one copy.
#'
#' @param ref_depth Reference-supporting read count.
#' @param alt_depth Alternate-supporting read count.
#' @param copy_numbers Integer vector of copy numbers the locus may carry.
#' @param include_subclonal Whether to include subclonal states. Their mass
#'   describes a population mixture rather than a copy count and is excluded
#'   from the estimate, with a caveat, rather than assigned to a dosage.
#' @param p_loh P(LOH) at the locus, or NULL for genotype-only.
#' @param priors Numeric vector of state priors, aligned with the dosage
#'   states, or NULL for the Python default. To reproduce
#'   [zygosity_posterior_from_counts()] exactly, pass `copy_numbers = 2`,
#'   `include_subclonal = FALSE` and `priors = c(0.6, 0.3, 0.1)`; the dosage
#'   default is not the three-state default, so leaving this NULL gives a
#'   close but unequal answer.
#' @param error_rate Per-base sequencing error rate.
#' @param concentration Beta-binomial concentration.
#'
#' @return A list with `probability`, `hom_alt_component`, `trans_component`,
#'   `states` (named numeric vector of dosage-state probabilities),
#'   `most_likely` and `caveats`.
#' @export
dosage_p_no_wild_type_copy <- function(ref_depth,
                                       alt_depth,
                                       copy_numbers = c(2L, 3L),
                                       include_subclonal = TRUE,
                                       p_loh = NULL,
                                       priors = NULL,
                                       error_rate = 0.01,
                                       concentration = 80) {
  for (name in c("ref_depth", "alt_depth")) {
    value <- get(name)
    if (!is.numeric(value) || length(value) != 1L || value < 0) {
      stop(sprintf("`%s` must be a single non-negative count", name),
           call. = FALSE)
    }
  }
  if (!is.numeric(copy_numbers) || length(copy_numbers) < 1L ||
      any(copy_numbers < 1) || any(copy_numbers != as.integer(copy_numbers))) {
    stop("`copy_numbers` must be one or more positive whole numbers",
         call. = FALSE)
  }
  if (!is.null(p_loh) &&
      (!is.numeric(p_loh) || length(p_loh) != 1L || p_loh < 0 || p_loh > 1)) {
    stop("`p_loh` must be a single probability or NULL", call. = FALSE)
  }
  if (!is.null(priors) &&
      (!is.numeric(priors) || any(priors < 0) || abs(sum(priors) - 1) > 1e-6)) {
    stop("`priors` must be non-negative values summing to 1, or NULL",
         call. = FALSE)
  }
  py_run(function(ref_depth, alt_depth, copy_numbers, include_subclonal,
                  p_loh, priors, error_rate, concentration) {
    mycoamr <- reticulate::import("mycoamr")
    posterior <- mycoamr$posterior_from_counts_extended(
      as.integer(ref_depth),
      as.integer(alt_depth),
      # as.list, not as.integer: reticulate marshals a length-1 integer vector
      # to a Python scalar, and the Python side wants a sequence of copy
      # numbers. Passing `copy_numbers = 2L` without this raises
      # "'int' object is not iterable" -- that is, every single-value call,
      # which is the common one.
      copy_numbers = as.list(as.integer(copy_numbers)),
      include_subclonal = include_subclonal,
      priors = priors,
      error_rate = error_rate,
      concentration = concentration
    )
    estimate <- mycoamr$p_no_wild_type_copy(posterior, p_loh)
    probs <- posterior$as_dict()
    list(
      probability = if (is.null(estimate$probability)) NA_real_ else
        as.numeric(estimate$probability),
      hom_alt_component = if (is.null(estimate$hom_alt_component)) NA_real_ else
        as.numeric(estimate$hom_alt_component),
      trans_component = if (is.null(estimate$trans_component)) NA_real_ else
        as.numeric(estimate$trans_component),
      states = unlist(probs),
      most_likely = as.character(posterior$most_likely_label),
      caveats = as.character(estimate$caveats)
    )
  }, ref_depth = ref_depth, alt_depth = alt_depth, copy_numbers = copy_numbers,
     include_subclonal = include_subclonal, p_loh = p_loh, priors = priors,
     error_rate = error_rate, concentration = concentration)
}

#' Scenarios available to the synthetic generators
#'
#' @return Character vector of scenario names.
#' @export
benchmark_scenarios <- function() {
  py_run(function() {
    bench <- reticulate::import("mycoamr.benchmark")
    # SCENARIOS maps a scenario name to its generative parameters, so the
    # names are what callers pass, not the values.
    names(reticulate::py_to_r(bench$SCENARIOS))
  })
}

#' Simulate read counts with known zygosity
#'
#' Generates counts under a named generative scenario, including
#' misspecified ones, so a scorer can be tested against truth it did not
#' see.
#'
#' @param scenario Scenario name; see [benchmark_scenarios()].
#' @param depth Total read depth per site.
#' @param reps Number of sites to simulate.
#' @param seed Random seed.
#'
#' @return A data frame with `truth` (0, 1 or 2), `ref_depth` and
#'   `alt_depth`, one row per simulated site.
#' @export
simulate_zygosity_counts <- function(scenario, depth, reps, seed = 20261214) {
  if (!is.character(scenario) || length(scenario) != 1L) {
    stop("`scenario` must be a single scenario name", call. = FALSE)
  }
  if (!is.numeric(depth) || length(depth) != 1L || depth < 1) {
    stop("`depth` must be a single positive depth", call. = FALSE)
  }
  if (!is.numeric(reps) || length(reps) != 1L || reps < 1) {
    stop("`reps` must be a single positive count", call. = FALSE)
  }
  rows <- py_run(function(scenario, depth, reps, seed) {
    bench <- reticulate::import("mycoamr.benchmark")
    reticulate::py_to_r(
      bench$simulate_counts(scenario, as.integer(depth), as.integer(reps),
                            seed = as.integer(seed))
    )
  }, scenario = scenario, depth = depth, reps = reps, seed = seed)
  data.frame(
    truth = vapply(rows, function(r) as.integer(r[[1]]), integer(1)),
    ref_depth = vapply(rows, function(r) as.integer(r[[2]]), integer(1)),
    alt_depth = vapply(rows, function(r) as.integer(r[[3]]), integer(1))
  )
}

#' Run the synthetic calibration grid
#'
#' Scores the zygosity posterior across depths and generative scenarios,
#' which is how the package's calibration claims are produced.
#'
#' @param depths Integer vector of read depths.
#' @param reps Sites per depth and scenario.
#' @param scenarios Scenario names; defaults to all of them.
#' @param seed Random seed.
#'
#' @return A nested list keyed by scenario, then by depth.
#' @export
synthetic_calibration_grid <- function(depths = c(10L, 30L, 60L, 100L, 200L),
                                       reps = 2000,
                                       scenarios = NULL,
                                       seed = 20261214) {
  if (!is.numeric(depths) || length(depths) < 1L || any(depths < 1)) {
    stop("`depths` must be one or more positive depths", call. = FALSE)
  }
  if (!is.numeric(reps) || length(reps) != 1L || reps < 1) {
    stop("`reps` must be a single positive count", call. = FALSE)
  }
  arguments <- list(
    # as.list keeps a single depth a sequence; a length-1 integer vector
    # would otherwise arrive in Python as a bare int and fail to iterate.
    depths = as.list(as.integer(depths)),
    reps = as.integer(reps),
    seed = as.integer(seed)
  )
  if (!is.null(scenarios)) {
    # as.list again: a single scenario name would otherwise arrive in Python
    # as a bare string and be iterated character by character, so
    # "well_specified" became the unknown scenario "w".
    arguments$scenarios <- as.list(as.character(scenarios))
  }
  py_run(function(arguments) {
    bench <- reticulate::import("mycoamr.benchmark")
    reticulate::py_to_r(do.call(bench$run_synthetic_grid, arguments))
  }, arguments = arguments)
}

#' Write a synthetic VCF carrying a loss-of-heterozygosity tract
#'
#' @param path Destination VCF path.
#' @param contig Contig name.
#' @param length Contig length in bases.
#' @param tract Length-2 numeric vector giving the LOH tract start and end.
#' @param het_per_kb Heterozygous sites per kilobase outside the tract.
#'
#' @return The path, invisibly.
#' @export
simulate_loh_vcf <- function(path,
                             contig = "NC_032091.1",
                             length = 8000000,
                             tract = c(3000000, 5000000),
                             het_per_kb = 1.0) {
  if (!is.character(path) || base::length(path) != 1L) {
    stop("`path` must be a single file path", call. = FALSE)
  }
  if (!is.numeric(tract) || base::length(tract) != 2L || tract[1] >= tract[2]) {
    stop("`tract` must be two values, start before end", call. = FALSE)
  }
  # The file is written by Python, so the path is absolutised here, where the
  # caller's working directory applies, rather than inside the worker.
  py_run(function(path, contig, length, tract, het_per_kb) {
    bench <- reticulate::import("mycoamr.benchmark")
    bench$simulate_loh_vcf(
      path,
      contig = contig,
      length = as.integer(length),
      tract = reticulate::tuple(as.integer(tract[1]), as.integer(tract[2])),
      het_per_kb = het_per_kb
    )
    invisible(NULL)
  }, path = file.path(normalizePath(dirname(path), winslash = "/",
                                    mustWork = TRUE), basename(path)),
     contig = contig, length = length, tract = tract,
     het_per_kb = het_per_kb)
  invisible(path)
}

#' Wilson score interval for a binomial proportion
#'
#' @param successes Number of successes.
#' @param n Number of trials.
#' @param z Normal quantile; 1.96 for a 95% interval.
#'
#' @return Numeric vector of length 2: lower and upper bounds.
#' @export
wilson_interval <- function(successes, n, z = 1.96) {
  if (!is.numeric(successes) || length(successes) != 1L || successes < 0) {
    stop("`successes` must be a single non-negative count", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1L || n < 1) {
    stop("`n` must be a single positive count", call. = FALSE)
  }
  if (successes > n) {
    stop("`successes` cannot exceed `n`", call. = FALSE)
  }
  py_run(function(successes, n, z) {
    bench <- reticulate::import("mycoamr.benchmark")
    as.numeric(reticulate::py_to_r(
      bench$wilson_interval(as.integer(successes), as.integer(n), z = z)
    ))
  }, successes = successes, n = n, z = z)
}

\name{cohort_report}
\alias{cohort_report}
\title{Build a cohort report}
\usage{
cohort_report(
  manifest_path,
  results,
  species,
  database_path = NULL,
  depths_path = NULL,
  min_coverage = 0.95,
  plan_path = NULL,
  markdown_path = NULL
)
}
\arguments{
\item{manifest_path}{Path to the cohort manifest.}
\item{results}{One or more directories of called VCFs.}
\item{species}{Canonical fungal species name.}
\item{database_path}{Optional local FungAMR TSV path. When \code{NULL} the
release is fetched and cached by the Python library.}
\item{depths_path}{Optional coverage directories, matching \code{results}.}
\item{min_coverage}{Minimum usable genome fraction for an isolate.}
\item{plan_path}{Optional path to \code{ANALYSIS_PLAN.md}, whose SHA-256 is
recorded in the report so results name the plan they were run under.}
\item{markdown_path}{Optional path to write the Markdown report to.}
}
\value{
A list: the full report structure, as the JSON report records it.
}
\description{
Runs the same cohort analysis as the \code{python -m mycoamr.cohort}
command: per-isolate metrics, the registered serial and cross-sectional
endpoints, multiplicity correction and the pre-registration plan hash.
}

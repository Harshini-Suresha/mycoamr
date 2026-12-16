\name{annotate_vcf}
\alias{annotate_vcf}
\title{Annotate a fungal AMR VCF}
\usage{
annotate_vcf(vcf_path, species, declared_ploidy = 2L, database_path = NULL,
  database_name = "fungamr", database_release = NULL, sample = NULL,
  isolate = NULL, thresholds = NULL, pass_only = FALSE,
  allow_info_af = FALSE, all_genes = FALSE, loh = FALSE,
  coverage_path = NULL, coverage_format = c("auto", "bed", "depth"),
  loh_window = NULL, phase = FALSE, zygosity_posterior = FALSE,
  loh_posterior = FALSE, posterior_priors = c(0.6, 0.3, 0.1),
  posterior_error_rate = 0.01, posterior_concentration = 20,
  loh_hmm_mean_tract = 1000000L, loh_hmm_residual_rate = 0.02,
  loh_hmm_posterior_threshold = 0.8)
}
\arguments{
\item{vcf_path}{Path to a VCF or VCF.gz file.}
\item{species}{Canonical fungal species name.}
\item{declared_ploidy}{1 for haploid or 2 for diploid. Recorded as provenance only; it does not change genotype or allele-fraction interpretation.}
\item{database_path}{Optional local FungAMR TSV path.}
\item{database_name}{Database label used in the report.}
\item{database_release}{Optional database release label. Local files otherwise receive a SHA-256 digest in the report.}
\item{sample}{Optional isolate identifier.}
\item{isolate}{Optional report identifier. Defaults to the selected VCF sample name, then the VCF filename.}
\item{thresholds}{Optional zygosity preset name.}
\item{pass_only}{Drop variants that fail VCF filters.}
\item{allow_info_af}{Permit INFO/AF as a sample allele fraction.}
\item{all_genes}{Report all genes rather than only curated panel/database genes.}
\item{loh}{Run the genome-wide loss-of-heterozygosity scan.}
\item{coverage_path}{Optional BED or samtools-depth coverage file. Requires \code{loh = TRUE}.}
\item{coverage_format}{Coverage format: \code{"auto"}, \code{"bed"} or \code{"depth"}.}
\item{loh_window}{Optional LOH window size in bases.}
\item{phase}{Analyse compound heterozygosity using phase in the VCF.}
\item{zygosity_posterior}{Attach the beta-binomial zygosity posterior \code{P(AA), P(Aa), P(aa)} to every call, from retained read counts.}
\item{loh_posterior}{Attach the coverage-aware LOH HMM posterior \code{P(LOH)} to every call. \code{loh_window} and \code{coverage_path} may be supplied with this alone.}
\item{posterior_priors}{Zygosity posterior priors for (AA, Aa, aa).}
\item{posterior_error_rate}{Alt fraction expected at a hom site.}
\item{posterior_concentration}{Beta-binomial concentration.}
\item{loh_hmm_mean_tract}{LOH HMM prior mean tract length in bases.}
\item{loh_hmm_residual_rate}{LOH HMM heterozygosity rate relative to buffered state.}
\item{loh_hmm_posterior_threshold}{LOH HMM posterior needed to call a tract.}
}
\value{
A named R list with calls, reports, and provenance. LOH and compound-heterozygosity sections are present when requested.
}
\description{
Calls the Python mycoamr package through reticulate. Variant calling,
alignment and protein consequence annotation must be performed upstream.
LOH scanning and compound-heterozygosity analysis are optional.
}
\examples{
vcf <- system.file("extdata", "parity", "parity.vcf", package = "mycoamr")
database <- system.file("extdata", "parity", "parity.tsv", package = "mycoamr")
if (nzchar(vcf) && nzchar(database)) {
  result <- annotate_vcf(vcf, species = "Candida albicans",
                         database_path = database, sample = "PARITY")
  str(result$calls[[1]])
}
}

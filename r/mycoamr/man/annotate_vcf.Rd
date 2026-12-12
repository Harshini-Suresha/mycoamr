\name{annotate_vcf}
\alias{annotate_vcf}
\title{Annotate a fungal AMR VCF}
\usage{
annotate_vcf(vcf_path, species, declared_ploidy = 2L, database_path = NULL,
  database_name = "fungamr", database_release = NULL, sample = NULL,
  isolate = NULL, thresholds = NULL, pass_only = FALSE,
  allow_info_af = FALSE, all_genes = FALSE, loh = FALSE,
  coverage_path = NULL, coverage_format = c("auto", "bed", "depth"),
  loh_window = NULL, phase = FALSE)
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
}
\value{
A named R list with calls, reports, and provenance. LOH and compound-heterozygosity sections are present when requested.
}
\description{
Calls the Python mycoamr package through reticulate. Variant calling,
alignment and protein consequence annotation must be performed upstream.
LOH scanning and compound-heterozygosity analysis are optional.
}

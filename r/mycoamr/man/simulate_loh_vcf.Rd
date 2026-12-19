\name{simulate_loh_vcf}
\alias{simulate_loh_vcf}
\title{Write a synthetic VCF carrying a loss-of-heterozygosity tract}
\usage{
simulate_loh_vcf(
  path,
  contig = "NC_032091.1",
  length = 8000000,
  tract = c(3000000, 5000000),
  het_per_kb = 1
)
}
\arguments{
\item{path}{Destination VCF path.}
\item{contig}{Contig name.}
\item{length}{Contig length in bases.}
\item{tract}{Length-2 numeric vector giving the LOH tract start and end.}
\item{het_per_kb}{Heterozygous sites per kilobase outside the tract.}
}
\value{
The path, invisibly.
}
\description{
Writes a VCF with a known LOH tract, for exercising the LOH scan and HMM
against ground truth.
}

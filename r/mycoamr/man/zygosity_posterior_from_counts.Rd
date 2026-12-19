\name{zygosity_posterior_from_counts}
\alias{zygosity_posterior_from_counts}
\title{Beta-binomial zygosity posterior from read counts}
\usage{
zygosity_posterior_from_counts(
  ref_depth,
  alt_depth,
  priors = c(0.6, 0.3, 0.1),
  error_rate = 0.01,
  concentration = 80
)
}
\arguments{
\item{ref_depth}{Reference-supporting read count.}
\item{alt_depth}{Alternate-supporting read count.}
\item{priors}{Length-3 numeric vector of priors over homozygous reference,
heterozygous and homozygous alternate. Must sum to 1.}
\item{error_rate}{Per-base sequencing error rate.}
\item{concentration}{Beta-binomial concentration; larger is closer to a
binomial, smaller allows more overdispersion.}
}
\value{
A list with \code{hom_ref}, \code{het}, \code{hom_alt} and
\code{most_likely}.
}
\description{
The per-site primitive the annotation is built on, exposed directly so a
posterior can be computed for counts that did not come from a VCF.
}
\examples{
zygosity_posterior_from_counts(10, 10)
}

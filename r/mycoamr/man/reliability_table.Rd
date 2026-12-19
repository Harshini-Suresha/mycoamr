\name{reliability_table}
\alias{reliability_table}
\title{Reliability table for zygosity posteriors}
\usage{
reliability_table(posteriors, truths, bin_width = 0.05)
}
\arguments{
\item{posteriors}{A three-column matrix or data frame of posteriors, one row
per site, giving P(AA), P(Aa) and P(aa).}
\item{truths}{Integer vector of true genotype indices, 0, 1 or 2.}
\item{bin_width}{Bin width between 0 and 1.}
}
\value{
A data frame, one row per occupied bin.
}
\description{
Bins predicted probabilities and reports the observed frequency in each bin,
which is what a calibration plot draws.
}
\examples{
posteriors <- rbind(c(0.9, 0.05, 0.05), c(0.1, 0.8, 0.1))
reliability_table(posteriors, c(0L, 1L), bin_width = 0.5)
}

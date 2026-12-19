\name{calibration_scores}
\alias{calibration_scores}
\title{Calibration scores for zygosity posteriors}
\usage{
calibration_scores(posteriors, truths, bin_width = 0.05)
}
\arguments{
\item{posteriors}{A three-column matrix or data frame of posteriors, one row
per site, giving P(AA), P(Aa) and P(aa).}
\item{truths}{Integer vector of true genotype indices, 0, 1 or 2.}
\item{bin_width}{Reliability-bin width used for the calibration error.}
}
\value{
A list with \code{brier_score}, \code{log_loss},
\code{expected_calibration_error} and \code{n}. Lower is better throughout.
}
\description{
Brier score, log loss and expected calibration error for a set of zygosity
posteriors scored against known genotypes.
}
\examples{
posteriors <- rbind(c(0.9, 0.05, 0.05), c(0.1, 0.8, 0.1))
calibration_scores(posteriors, c(0L, 1L))
}

\name{wilson_interval}
\alias{wilson_interval}
\title{Wilson score interval for a binomial proportion}
\usage{
wilson_interval(successes, n, z = 1.96)
}
\arguments{
\item{successes}{Number of successes.}
\item{n}{Number of trials.}
\item{z}{Normal quantile; 1.96 for a 95\% interval.}
}
\value{
Numeric vector of length 2: lower and upper bounds.
}
\description{
The interval used for proportions throughout the package's reports.
}
\examples{
wilson_interval(8, 10)
}

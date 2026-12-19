\name{simulate_zygosity_counts}
\alias{simulate_zygosity_counts}
\title{Simulate read counts with known zygosity}
\usage{
simulate_zygosity_counts(scenario, depth, reps, seed = 20261214)
}
\arguments{
\item{scenario}{Scenario name; see \code{\link{benchmark_scenarios}}.}
\item{depth}{Total read depth per site.}
\item{reps}{Number of sites to simulate.}
\item{seed}{Random seed.}
}
\value{
A data frame with \code{truth} (0, 1 or 2), \code{ref_depth} and
\code{alt_depth}, one row per simulated site.
}
\description{
Generates counts under a named generative scenario, including misspecified
ones, so a scorer can be tested against truth it did not see.
}
\examples{
simulate_zygosity_counts("well_specified", depth = 30, reps = 5)
}

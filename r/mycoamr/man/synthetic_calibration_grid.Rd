\name{synthetic_calibration_grid}
\alias{synthetic_calibration_grid}
\title{Run the synthetic calibration grid}
\usage{
synthetic_calibration_grid(
  depths = c(10L, 30L, 60L, 100L, 200L),
  reps = 2000,
  scenarios = NULL,
  seed = 20261214
)
}
\arguments{
\item{depths}{Integer vector of read depths.}
\item{reps}{Sites per depth and scenario.}
\item{scenarios}{Scenario names; defaults to all of them.}
\item{seed}{Random seed.}
}
\value{
A nested list keyed by scenario, then by depth.
}
\description{
Scores the zygosity posterior across depths and generative scenarios, which
is how the package's calibration claims are produced.
}
\examples{
synthetic_calibration_grid(depths = 30L, reps = 20,
                           scenarios = "well_specified")
}

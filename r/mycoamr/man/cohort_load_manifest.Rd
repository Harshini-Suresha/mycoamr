\name{cohort_load_manifest}
\alias{cohort_load_manifest}
\title{Read a cohort manifest}
\usage{
cohort_load_manifest(path)
}
\arguments{
\item{path}{Path to the tab-separated cohort manifest.}
}
\value{
A data frame with one row per isolate and the columns \code{run},
\code{isolate}, \code{patient}, \code{mic}, \code{mic_raw},
\code{mic_source} and \code{caution}. \code{mic} is \code{NA} where the
manifest records no usable MIC.
}
\description{
Read a cohort manifest into a data frame.
}

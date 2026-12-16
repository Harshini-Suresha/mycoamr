\name{zygosity_presets}
\alias{zygosity_presets}
\title{Zygosity threshold presets}
\usage{
zygosity_presets()
}
\value{
Named list of presets; each entry is a list of fields (het_min,
het_max, hom_alt_min, hom_ref_max, source), exactly as defined in the
Python package.
}
\description{
Thin reticulate wrapper over \code{mycoamr.zygosity.thresholds.PRESETS}.
Preset names are the values accepted by the \code{thresholds} argument of
\code{\link{annotate_vcf}}.
}
\examples{
zygosity_presets()
}

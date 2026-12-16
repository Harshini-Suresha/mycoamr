\name{annotate_calls_df}
\alias{annotate_calls_df}
\title{Annotate a VCF and return calls as a data frame}
\usage{
annotate_calls_df(...)
}
\arguments{
\item{...}{Arguments to \code{\link{annotate_vcf}}.}
}
\value{
A data frame of calls (zero rows when no calls are reported), one row
per call and one column per call field. Fields present in some calls only
become columns with \code{NA} where a call lacks them.
}
\description{
Convenience wrapper around \code{\link{annotate_vcf}}: identical
arguments, but the call list is bound into a single data frame.
}
\examples{
vcf <- system.file("extdata", "parity", "parity.vcf", package = "mycoamr")
database <- system.file("extdata", "parity", "parity.tsv", package = "mycoamr")
if (nzchar(vcf) && nzchar(database)) {
  calls <- annotate_calls_df(vcf, species = "Candida albicans",
                             database_path = database, sample = "PARITY")
  head(calls)
}
}

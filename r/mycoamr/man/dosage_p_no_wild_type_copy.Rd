\name{dosage_p_no_wild_type_copy}
\alias{dosage_p_no_wild_type_copy}
\title{P(no wild-type copy) at a locus whose copy number is not two}
\usage{
dosage_p_no_wild_type_copy(
  ref_depth,
  alt_depth,
  copy_numbers = c(2L, 3L),
  include_subclonal = TRUE,
  p_loh = NULL,
  priors = NULL,
  error_rate = 0.01,
  concentration = 80
)
}
\arguments{
\item{ref_depth}{Reference-supporting read count.}

\item{alt_depth}{Alternate-supporting read count.}

\item{copy_numbers}{Integer vector of copy numbers the locus may carry.}

\item{include_subclonal}{Whether to include subclonal states. Their mass
describes a population mixture rather than a copy count and is excluded
from the estimate, with a caveat, rather than assigned to a dosage.}

\item{p_loh}{P(LOH) at the locus, or NULL for genotype-only.}

\item{priors}{Numeric vector of state priors, aligned with the dosage states,
or NULL for the Python default. To reproduce
\code{\link[=zygosity_posterior_from_counts]{zygosity_posterior_from_counts()}}
exactly, pass \code{copy_numbers = 2}, \code{include_subclonal = FALSE} and
\code{priors = c(0.6, 0.3, 0.1)}; the dosage default is not the three-state
default, so leaving this NULL gives a close but unequal answer.}

\item{error_rate}{Per-base sequencing error rate.}

\item{concentration}{Beta-binomial concentration.}
}
\value{
A list with \code{probability}, \code{hom_alt_component},
\code{trans_component}, \code{states} (named numeric vector of dosage-state
probabilities), \code{most_likely} and \code{caveats}.
}
\description{
Amplified resistance loci are common -- gene-level amplification of
\code{ERG11} is a reported mechanism of azole resistance, and chromosome
duplication is a documented route to functional homozygosity at \code{TAC1}
and \code{MRR1}. A three-state posterior cannot describe them: an isolate
with seven of eight copies mutant is neither heterozygous nor homozygous, and
reading it as homozygous means treating the reference reads as error.
}
\details{
\code{copy_numbers = 2} reproduces \code{\link[=zygosity_posterior_from_counts]{zygosity_posterior_from_counts()}}
followed by the buffering step exactly, so this is a generalisation rather
than a second model.

The LOH update describes one haplotype replacing the other in a diploid and
is not applied above two copies; \code{p_loh} is then recorded but does not
re-weight the posterior, and a caveat says so. Partner variants clear only
the mass with exactly one wild-type copy remaining, since a partner occupies
one copy.
}
\examples{
# At two copies with the three-state priors this reproduces
# zygosity_posterior_from_counts()'s hom_alt to within 1e-9.
dosage_p_no_wild_type_copy(57, 296, copy_numbers = 2L,
                           include_subclonal = FALSE,
                           priors = c(0.6, 0.3, 0.1))

# An amplified locus: eight copies, most of them mutant. The three-state
# reading cannot represent the surviving copy and returns 1.0 here.
dosage_p_no_wild_type_copy(52, 766, copy_numbers = 8L,
                           include_subclonal = FALSE)
}

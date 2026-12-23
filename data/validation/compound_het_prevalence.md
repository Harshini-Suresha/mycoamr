# How often the unresolved-trans prior is load-bearing

**Post hoc and descriptive. Not a registered endpoint, not a hypothesis
test, no p-value.** Produced by `examples/compound_het_prevalence.py`, which
calls the same `mycoamr.zygosity.analyse` path as `mycoamr annotate --phase`,
over every *C. albicans* VCF in the working tree. Reported as found.

## What was already established, and is not claimed here

The unresolved-trans prior is itself a measurement, not an assumption:
q = 0.0271 per heterozygous-site interval, fitted on **46,641 read-backed
resolved same-coding-gene pairs** across the four BAM-retained isolates, with
a genome-wide fit of q = 0.0375 over 872,382 pairs
(`DEFAULT_TRANS_SWITCH_Q`, `examples/measure_trans_prior.py`,
`data/validation/trans_prior/`). The manuscript already states that this
prior is load-bearing for het-het pairs.

## What was missing

How often it is invoked. That number did not exist anywhere in the tree.

| quantity | value |
|---|---|
| *C. albicans* run accessions annotated | 82 |
| isolates with compound heterozygosity in >=1 panel gene | **82 (100%)** |
| compound-heterozygous gene instances | **442** |
| instances with phase resolved from the input | **0** |
| VCFs carrying any phase set | 0 of 124 read |

By gene: CDR1 75, CDR2 59, TAC1 59, FCY2 58, MRR1 46, ERG251 40, FKS1 35,
FCY1 25, MDR1 22, ERG11 12, UPC2 7, ERG3 4. Per gene instance the commonest
configuration is the smallest — 132 instances carry exactly two
heterozygous variants — but the tail is long, up to 19.

## Why it matters, stated no more strongly than it supports

Every instance above falls to the prior rather than to a resolved cis/trans
verdict, because short-read bcftools output carries no phase set. A tool
that collapses a diploid genotype to a hard call does not merely lose
precision at these 442 sites: it silently commits to the benign branch, that
a wild-type copy remains. At the measured q that branch is usually right —
the trans fraction is 0.041 at one het-site step, rising to 0.15 at eight —
so the point is not that the field is routinely wrong. It is that the
assumption is made 442 times across 82 of 82 isolates without being stated,
and that its error rate is now a measured quantity rather than an unknown.

## What this does not establish

Nothing about MIC, resistance or phenotype. No compound-heterozygous
instance here is shown to be functionally homozygous: with no phase in the
input, none can be. Resolving them needs long reads, for which a plan and a
single-isolate SC5314 pilot already exist
(`docs/LONGREAD_VALIDATION_PLAN.md`, `data/validation/longread/`). The
prevalence is also conditioned on this working tree's cohorts, which are
enriched for resistance and are not a population sample, so the 100% should
be read as "in every isolate we examined", not as a species-wide rate.

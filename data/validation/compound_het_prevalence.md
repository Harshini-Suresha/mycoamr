# How often the unresolved-trans prior is load-bearing, and what it implies

**Post hoc and descriptive. Not a registered endpoint, not a hypothesis
test, no p-value.** Produced by `examples/compound_het_prevalence.py`, which
goes through `mycoamr.zygosity.analyse` and `annotate(buffering=True)` — the
same paths as `mycoamr annotate --phase --buffering` — over every
*C. albicans* VCF in the working tree. Reported as found.

## What was already established, and is not claimed here

The unresolved-trans prior is a measurement, not an assumption: q = 0.0271
per heterozygous-site interval, fitted on **46,641 read-backed resolved
same-coding-gene pairs**, with a genome-wide fit of q = 0.0375 over 872,382
pairs (`DEFAULT_TRANS_SWITCH_Q`, `examples/measure_trans_prior.py`,
`data/validation/trans_prior/`). The manuscript already states the prior is
load-bearing for het-het pairs.

## How often it is invoked

| quantity | value |
|---|---|
| *C. albicans* run accessions annotated | 82 |
| isolates with compound heterozygosity in >=1 panel gene | **82 (100%)** |
| compound-heterozygous gene instances | **442** |
| instances with phase resolved from the input | **0** |
| VCFs carrying any phase set | 0 of 124 read |

By gene: CDR1 75, CDR2 59, TAC1 59, FCY2 58, MRR1 46, ERG251 40, FKS1 35,
FCY1 25, MDR1 22, ERG11 12, UPC2 7, ERG3 4. 132 instances carry exactly two
heterozygous variants; the tail reaches 19.

## What it implies, under two partner definitions

The implication depends entirely on what counts as a partner, so both are
given. **The gap between them is the result, not a nuisance.**

| partner definition | het calls | expected with no wild-type copy | fraction |
|---|---|---|---|
| any protein-altering call in the gene (shipped default) | 2,376 | 1,504.8 | **63.3%** |
| FungAMR resistance-directed calls only | 43 | 15.8 | **36.7%** |

> ### CORRECTION, and it reverses which row leads
> An earlier version of this file called the strict row "the defensible one"
> and said the permissive row overstated the quantity. That was wrong, and
> the reason is in `buffering_estimates`' own docstring: partners are meant
> to be the full annotation, "so a novel (unmatched) partner variant still
> counts: whether a wild-type copy remains is a property of the gene, not of
> the database." Restricting partners to curated substitutions would make
> P(no wild-type copy) rise and fall with FungAMR's coverage — an isolate
> whose partner happens to be uncurated would read as buffered, and the same
> genome would read as unbuffered after the next release. The broad row is
> the primary. The error is left visible rather than edited away, and the
> behaviour is now pinned by
> `TestPartnerEligibilityIsNotDatabaseDependent`.

**The first row is the primary quantity.** Every partner in it is
protein-altering, since `annotate` admits no synonymous call, so it answers
the question the library defines: is any reference-identical copy left.
Across 2,376 heterozygous calls an expected 1,504.8 — **63.3%** — have none.
The distribution is wide: median 0.7642, quartiles 0.3273 and 0.9269, range
0.0132 to 0.9999.

The second row answers a narrower, database-conditioned question — is any
copy left that is free of a *known* resistance substitution — and is
reported as a sensitivity. Of 43 heterozygous calls at evidenced resistance
substitutions, an expected 15.8, about 37%, have none.

Either way the point for Table 1 holds: these are calls that read as
heterozygous and that every other tool reports as buffered.

## What this does not establish

Nothing about MIC, resistance or phenotype; no association was tested. No
individual instance is *shown* to be functionally homozygous — with no phase
in the input, none can be, and 36.7% is an expectation over a modelled
prior, not a count of confirmed cases. Resolving them needs long reads, for
which a plan and a single-isolate SC5314 pilot exist
(`docs/LONGREAD_VALIDATION_PLAN.md`, `data/validation/longread/`).

The strict row rests on **43 calls**, which is small, and the prevalence is
conditioned on cohorts enriched for resistance, so the 100% means "in every
isolate we examined", not a species-wide rate.

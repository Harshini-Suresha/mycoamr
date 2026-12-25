# What a discovery paper would actually require

Written in answer to a direct question, with an explicit instruction not to
soften it. The honest answer is that a discovery paper is **not reachable from
the data that exists**, and the reason is already established in this repository
rather than being a new judgement.

## The requirement, stated precisely

A discovery paper has to show that `P(no wild-type copy)` predicts resistance
phenotype. That needs a cohort satisfying four conditions at once, recorded
earlier as requirements rather than wishes:

1. isolates sampled **without reference to resistance phenotype**;
2. **primary MIC on every isolate**, mapped accession by accession, not aggregate;
3. enough azole exposure that the MIC distribution **has a tail**;
4. heterozygosity retained at a resistance locus in **at least five** isolates.

**Conditions 1 and 3 are in structural tension, and that tension is the whole
problem.** A population under azole pressure has isolates that have finished
loss of heterozygosity. A population sampled without regard to phenotype is
almost entirely susceptible. The buffered intermediate state is precisely the
state public sequencing under-samples, for a reason in the sampling process
rather than by accident.

## Every candidate, and why each fails

| cohort | heterozygosity retained | phenotype tail | verdict |
|---|---|---|---|
| Gong 2023, n=48 | **no** — 36/48 zero reference reads at 87–155x | yes, 10 doublings | fails (1) by construction |
| Scott 2025, n=101 | yes, 0.3–0.65% | **no** — 100/101 at MIC50 0.5 | fails (3) |
| PRJNA926612, n=146 paired | unknown | **no** — 0.25–1 µg/mL, 100% susceptible, aggregate only | fails (3) |
| Ropars 2018, n=182 | yes, 65,629 het SNPs each | **no MIC data at all** | fails (2) |
| SENTRY | — | — | no reads ever deposited |
| mBio catheter cohort | — | — | unsuitable by design: MIC is not a property of the genotype |

This is not a shortlist of the promising ones. **All 646 ENA *C. albicans*
studies were swept, 2,449 eligible runs at draw time**, and the sweep found
essentially no further serial sets beyond the twelve already registered. The
search is finished, not unfinished.

Writing to authors for per-isolate MICs does not rescue any of these, which is
worth stating because it is the obvious cheap idea. The cohorts whose MICs are
aggregate-only are the ones that fail condition 3 anyway: knowing each isolate's
value does not create a tail where the published range is 0.25–1 µg/mL and
100% susceptible.

## So what would produce one

**Prospective sampling in a high-azole-exposure setting with per-isolate MIC.**
That is a collection protocol, not a database query, and it means new isolates
and new susceptibility testing.

Three routes, honestly costed.

**Route A — a collaborator with an existing collection.** Someone holding
serial or consecutive clinical isolates from an azole-exposed population, with
per-isolate MICs, who has not sequenced them or has sequenced without
publishing zygosity. They do the laboratory work; the computation is already
built. This is the only route that does not require the first author in a
laboratory, and it is a normal collaboration rather than a favour: the library
is the contribution being brought.
*Realistic timeline: months, and contingent on someone agreeing.*

**Route B — controlled-access or unpublished data.** Clinical sequencing held
outside ENA, in hospital or national collections. Requires applications, data
agreements, and usually an institutional sponsor.
*Realistic timeline: months to a year, with a real chance of nothing.*

**Route C — generate it.** Prospective collection and susceptibility testing.
*Ruled out: this project is explicitly a no-wet-lab project, and that
constraint is not up for renegotiation here.*

## Two lines never searched

The project's own record lists these as unexamined, and they are the only
places a cheaper answer could still be hiding: ***C. dubliniensis***, and
**allele-specific expression**. Neither is likely to resolve the tension above,
because the tension is about sampling rather than about organism, but neither
has been checked and so neither should be asserted to fail.

## The honest recommendation

**Do not reframe the current work as a discovery paper.** The evidence does not
support it, five pre-registered attempts failed upstream of their models, and a
reviewer who noticed would be right. Framing it that way is the one move that
could turn a publishable methods contribution into a rejected overclaim.

**The methods paper is not a consolation prize.** Neither ABAQS nor REMAG, both
accepted in the target category this month, discovers new biology. The bar in
that category is a measurable claim against named competitors, which this work
has, with calibration and synthetic ground truth that are stronger than the
comparators'.

**The discovery paper is a second paper, later, if the material appears.** The
registrations already stand and are timestamped; v1.32 is registered and waiting
for a cohort that can carry it. If Route A or B ever delivers, the analysis runs
unchanged against a pre-committed plan, which is a far stronger position than
most groups have — and it is only possible because the thresholds were not moved
when the data disappointed.

There is no deadline here. Taking the time is the right call, and it costs
nothing to publish the method first: the method paper is what makes the
collaboration in Route A worth someone's while.

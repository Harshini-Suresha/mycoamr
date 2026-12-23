# The template: pyhgf (PLOS Comput Biol 2026) — and what it corrects

Legrand N, Weber L, Waade PT, Møller Daugaard AH, Khodadadi M, Mikuš N,
Mathys C. *pyhgf: A neural network library for predictive coding.*
PLOS Comput Biol 22(6): e1014340. doi 10.1371/journal.pcbi.1014340

Read in full 2026-12-23. This is the closest published analogue to mycoamr
that we have seen, and it overturns advice given earlier in this project.

## What it corrects

Earlier in this session I argued for the **Methods** article type, on the
grounds that *Software* caps at 3500 words and carries an "already widely
adopted" bar a new library fails. pyhgf is a **SOFTWARE** article (the type is
printed at the head of the paper) and it clears the bar without a single new
biological result. That is the stronger precedent, so **Software, not
Methods**, is the type to target.

I also said PLOS Comput Biol's "high importance" criterion effectively
requires a demonstrated biological payoff. pyhgf shows that is too strict for
this article type. Its entire Results section is:

- 3.1 the standard workflow: build a network, fit it, inspect belief
  trajectories, compute surprise (Figs 2A-C), shown through four code
  listings of real API calls;
- 3.2 **parameter recovery** — simulate 50 participants, refit, show recovered
  parameters follow the identity line (Fig 3C) — plus multilevel Bayesian
  modelling (Fig 3B, 3E) and **model comparison** by LOO/ELPD (Fig 3D).

There is no new biology anywhere in the paper. The claim is: the tool exists,
it is correct, it recovers what it should, and it plugs into the ecosystem.

Figure 4 is a page of **hypothetical** use cases ("possible use cases of
static and dynamic graphs"), explicitly described as "potential research
directions rather than established empirical applications". That got through
review.

## Why this matters for mycoamr

mycoamr already has the direct equivalent of everything pyhgf used as evidence:

| pyhgf's evidence | mycoamr's equivalent | status |
|---|---|---|
| parameter recovery along the identity line (Fig 3C) | simulation-based calibration of the LOH HMM: PIT uniform, chi2 p = 0.1361, ECE 0.0021 over 36,000 windows | stronger (SBC is a more exacting check than recovery scatter) |
| model comparison by LOO/ELPD (Fig 3D) | LOIO CV and delta-AIC, already computed | present |
| worked workflow with code listings | the examples/ scripts and the R + Python API | present |
| integration with the ecosystem (PyMC, ArviZ, JAX, Rust) | reads called VCF, writes standard outputs, dual Python/R | present |
| *no* real-data validation at all | real-data calibration against an orthogonal caller: MAP agreement 0.983-0.993, ECE 0.003-0.011 across four isolates | **we exceed it** |
| data availability: a GitHub link | GitHub + Zenodo concept DOI 10.5281/zenodo.25265235 + pre-registration SHA-256 | **we exceed it** |

## The one real asymmetry — adoption

pyhgf is the successor to the widely used Matlab `hgf-toolbox`, and Christoph
Mathys originated the HGF. Its "promise of wide adoption" is inherited from an
established user community. mycoamr has none.

That is the single genuine gap, and it is not closed by more statistics. What
can be argued in its place is **need rather than track record**: the measured
Table 1 capability gap shows no existing tool represents the quantity at all,
so the adoption case rests on an unserved need plus dual Python/R delivery.
That is a weaker argument than pyhgf's and must be made explicitly in the
cover letter, which the Software type requires anyway.

## Structure to copy

    Title: <name>: <what it is> for <domain>
    Abstract (<=300 words, ends with the repository URL)
    Author summary (150-200 words, non-technical, first person)
    1 Introduction            - the gap in available tooling
    2 Design and implementation
      2.1 Computational framework
    3 Results
      3.1 standard workflow, with code listings
      3.2 recovery / calibration / model comparison
    4 Availability and future directions
      4.1+ future directions, speculative use cases allowed

This matches the Software section order in the submission guidelines
(Title / Authors / Abstract / Introduction / Design and Implementation /
Results / Availability and Future Directions).

## Two observations to verify before relying on them

- **Length.** The guidelines say a Software paper is "less than 3500 words".
  pyhgf runs 18 pages; discounting figure-only pages and ~3 pages of
  references, the main text is plainly over 3500 words. So the limit is
  either applied to some narrower count or not strictly enforced. Confirm
  before planning the length.
- **Timeline.** Received 1 September 2025, accepted 18 May 2026, published
  22 June 2026: **about 8.5 months to acceptance**, 9.7 to publication.
  Plan on that, not on weeks.

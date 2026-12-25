# Can "you haven't shown this helps" be fixed? — 2026-12-25

Asked directly. The answer is no, not now, and the reason is worth stating
precisely because it is itself one of the paper's findings.

## Every door, and why it is shut

| route | status |
|---|---|
| Show P(no wild-type copy) predicts MIC | **Closed.** Five registered endpoints died on predictor variance, not on statistics. |
| Run the one registered test never executed (v1.32) | **Closed, and closed before this was asked.** v1.24's verdict already records that "v1.32 is also unevaluable on this cohort, for the same reason and without a separate run: a severity-weighted composite needs variance in both factors, and the zygosity factor has almost none here." |
| Find another public cohort | **Closed.** 6,536 whole-genome runs across four *Candida* species; no cohort combines retained heterozygosity with phenotype variance. |
| The one cohort that would work (PRJNA1347061) | **Embargoed.** Re-checked 25 December 2026: ENA returns zero runs, NCBI returns no items. |
| A collaborator's unpublished collection | **Not available to act on.** Requires a person to agree, and correspondence is out of scope here. |
| Generate the data | **Out of scope** by a standing constraint: no wet lab. |

**Four cohorts failed the same way, and that pattern is now a result rather than
an obstacle.** Published *C. albicans* resistance cohorts are composed of
isolates that have already completed loss of heterozygosity: by the time an
isolate is sequenced because it is resistant, the buffering copy is usually
gone. The quantity is unmeasurable in precisely the isolates where resistance is
studied.

## So the honest position

The vulnerability is real and cannot be removed by any analysis available today.
What the paper can do — and now does — is be unambiguous about which claim it
makes. It claims the quantity is computable, calibrated, caller-stable and
cheap, and that a parameter the field assumes is wrong by a factor of five. It
does not claim the quantity predicts phenotype better, and it explains why that
claim cannot currently be tested.

A reviewer who requires a demonstrated clinical gain should reject it. A reviewer
who accepts that a measurement instrument can be published before the cohort
that validates it exists should not. That is a real editorial coin-flip and no
amount of writing changes it.

## The one move that converts the gap into an asset

**v1.33 is now registered, before the data exist** (`ANALYSIS_PLAN.md`). It fixes
the primary endpoint, the threshold (rho >= 0.30 with a CI excluding zero), the
unit of independence (the patient, not the isolate — 33 isolates from 12
patients), the minimum evaluable cohort including the same floor of five
heterozygous calls that v1.24 failed, and three named failure modes, one of which
is that the resistant tail may be homozygous throughout and that this would be a
negative result rather than a reason to switch endpoint.

Its secondary endpoint is the "does it help" question stated explicitly: whether
P(no wild-type copy) adds to a presence-only baseline, nested comparison, margin
of 0.05 in held-out log-loss, fixed now.

This does not make the current paper stronger on its own terms. What it does is
change what the gap means. "We did not show it helps" becomes "here is the exact
test, registered before the data existed, with every threshold fixed and the
failure modes named, awaiting a release we do not control." For a journal that
can see five honest nulls in the same manuscript, that is a materially different
sentence — and it is the one move available that costs nothing and forecloses
nothing.

It is also the thing most likely to make the *next* paper the discovery paper,
because when PRJNA1347061 releases, the analysis is already specified and cannot
be accused of having been shaped by the data.

## What would actually fix it

One of three things, none of them available this week:

1. **PRJNA1347061 releases** and clears the floors in v1.33. Plausible on the
   evidence of its preprint — 16 of 33 above the ECV with a mean of 9,124
   heterozygous SNPs — and entirely outside our control.
2. **A collaborator with serial isolates sampled before loss of heterozygosity
   completes.** The structural argument says these exist in clinics and not in
   archives, because nobody sequences the susceptible early isolate.
3. **Allele-replacement experiments on the instrument** rather than the premise.
   Ruled out here by scope, and the premise has already been established this way
   by others.

Until one of those, the paper is a methods paper that says so.

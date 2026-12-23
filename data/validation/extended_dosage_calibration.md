# Where the extended dosage posterior is reliable, and where it is not

**Post hoc, synthetic, descriptive.** Truth is known because it is
simulated. Produced by `examples/calibrate_extended_dosage.py` at seed
20261223, 2,000 reps per cell, depths 10/20/50/100, copy numbers 2/3/4, with
the shipped defaults (concentration 20.0, error rate 0.01). No biological
claim.

## Why it was run

Table 1 claims extended dosage states, and
`posterior_from_counts_extended` ships them. Every calibration artifact in
this directory fixes ploidy at two, so the states existed uncalibrated. The
regime matters: Jay *et al.* (2026) report 8 triploid, 11 tetraploid and 7
hexaploid *C. albicans* isolates among 1,153, all called at ploidy two.

## Result

| generator | ECE | CN=2 state accuracy | CN=3 | CN=4 |
|---|---|---|---|---|
| beta-binomial (well specified) | 0.1360 | 0.863 | 0.505 | 0.434 |
| binomial (misspecified) | 0.1645 | 0.930 | 0.526 | 0.469 |

Restricted to states that pin a single copy number — 1/3, 2/3, 1/4, 3/4, but
not 1/2, hom_ref or hom_alt — accuracy is 0.309 at CN=3 and **0.009** at
CN=4. ECE is an order of magnitude worse than the 0.006 the diploid
zygosity posterior reaches.

## What is actually going on, which is not a coding defect

Two separate things, and only the second is a limitation.

**States are labelled by reduced fraction and several copy numbers share
one.** `1/2` represents both (2,1) and (4,2); `hom_ref` and `hom_alt`
represent every copy number. A correct 2-of-4 call says "1/2", so no state
pins CN=2 at all and scoring against a literal "2/4" would mark correct
calls wrong. The table above already accounts for this.

**Copy number is not identifiable from allele fraction at the shipped
priors.** At true 1 of 4 copies and depth 100 — observed fraction 0.25,
against expected 0.255 for `1/4` and 0.337 for `1/3` — the posterior returns
`1/3` at 0.4462 against `1/4` at 0.2839. The likelihood favours the right
state; the prior, which gives `1/3` 0.0632 against `1/4` 0.0316, and a
concentration of 20 broad enough for the two to overlap, together overturn
it. So `1/4` is read as `1/3` systematically, not occasionally.

## How this should be read

This is a boundary, not a bug. Allele fraction alone cannot carry copy
number, which is why `annotate` takes `ploidy` as an input and why copy
number belongs to depth-based CNV calling rather than to this posterior.
The extended states do what their docstring claims — decline to force
AA/Aa/aa, and name a minor population — and they separate *fractions*
usefully at diploid.

What is not supported, and should not be claimed, is reading a copy number
off the dosage label. **Any Table 1 or Methods wording implying the extended
states identify ploidy needs qualifying**, and a caller supplying a known
ploidy should pass it rather than inferring it here.

## Limits of this artifact

Synthetic only: accuracy here bounds what the posterior can do when its own
generator is correct, and says nothing about real isolates, whose true copy
number is unobserved. Hexaploid was not simulated. The priors and
concentration were not re-fitted for the non-diploid regime; whether a
prior set that does not penalise higher copy numbers would recover CN=4 is
untested and is the obvious next question.

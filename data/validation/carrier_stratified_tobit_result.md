# Carrier-stratified Tobit run — result

*Run under `carrier_stratified_tobit_protocol.md` (registered before fitting).
**Exploratory: this does not revise v1.38's verdict**, which was published on
the same cohort under a different estimand. Machine-readable:
`carrier_stratified_tobit.json`. Code: `examples/carrier_stratified_tobit_run.py`.*

## Primary: the only eligible stratum

Fan 2023 *C. tropicalis*, *ERG11* `Y132F, S154F` carriers, *ERG11* copy
number = 2, zygosity state from mycoamr's per-isolate P(no wild-type copy)
(v1.38's committed output; Fan's heterozygosity column never used):

| | buffered (het) | unbuffered (hom) |
|---|---:|---:|
| n | 16 | 14 |

No intermediates in this stratum — the state separates perfectly
(`p_no_wt < 0.05` vs `> 0.95`). Three of 30 MICs censored at the ceiling
(log2 MIC = 8).

| estimand | estimate (doublings) | 95% CI | Freedman–Lane p | ΔAIC |
|---|---:|---|---:|---:|
| Tobit (primary) | **+1.70** | **[+0.78, +2.67]** | — | — |
| OLS at boundary | +1.63 | [+0.71, +2.49] | 0.0028 | −8.46 |

Within this mutation, at diploid copy number, losing the wild-type copy is
associated with **~1.7 MIC doublings** — inside the 1–3 doubling range the
isogenic allele-replacement literature shows (`allele_replacement_synthesis.tsv`),
with an interval that excludes zero by a wide margin.

## Sensitivities, reported as registered

- **S1 — all copy numbers** (state + CN covariate; 47 of 104 carriers have
  intermediate state under amplification and are excluded): Tobit β = +0.70,
  CI [−0.29, +1.71], OLS p = 0.17, ΔAIC ≈ 0. Null. Under amplification the
  binary state is largely undefined, which is exactly why the primary
  restricts to CN = 2.
- **S2 — continuous dosage, all 119 isolates** (v1.38's model): OLS here
  reproduces v1.38 exactly (β = +0.379, ΔAIC = +0.786, p = 0.282 vs 0.282),
  which verifies the join and the machinery. The Tobit version of the same
  model gives β = −0.03, CI [−0.78, +0.86] — also null. Across all copy
  numbers, per-unit dosage carries no detectable effect, because most of
  its variation is amplification, not zygosity.

## Reading the three together

The primary and S2 do not contradict each other; they estimate different
quantities. v1.38 asked whether *dosage* — a max-P(noWT) that ranges over
copy numbers 2–16, where 74 of 104 stratum carriers are amplified — predicts
MIC. It does not detectably. The primary asks whether, *for the same two
substitutions at the same diploid copy number*, isolates that have lost the
wild-type copy have higher MICs than isolates that retain it. They do, by
~1.7 doublings. The CN=2 restriction is what removes the confound: in this
cohort, homozygosity and amplification travel together (all 14 unbuffered
CN=2 carriers vs amplified-heterozygote majorities at CN 6–8), so no model
that pools copy numbers can separate them.

## Limits, stated plainly

- **This is a subgroup of a published cohort, chosen after the data existed**
  (protocol disclosure). The restriction to CN = 2 is motivated by the dosage
  confound, not by the outcome, and the eligibility floor was fixed before
  fitting — but a reader is entitled to discount a post hoc subgroup, and
  the correct discount is "exploratory, needs a fresh cohort", not
  "refutation of v1.38".
- n = 30, one stratum, one cohort. Background beyond mutation and copy
  number (other resistance loci, lineage) is uncontrolled.
- Only 3 censored MICs here, so Tobit vs OLS barely differs in the primary;
  censoring handling matters in S2's full cohort, not much in n = 30.

## What would confirm it

The prospective design in `null_arms_solution.md` §D, run on newly sampled
buffered/unbuffered carrier pairs at fixed copy number and assay — the
sampling routes are experimental evolution with per-lineage MIC and serial
isolates through therapy (`new_cohort_screen.md`). Until then this result
says: the effect the uninformative arms could not see is present, at the
literature's magnitude, in the one existing stratum clean enough to look at.

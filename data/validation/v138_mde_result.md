# v1.38 minimum detectable effect: the null is informative

Run 2026-12-29 under `data/validation/mde_protocol.md`, registered before the
script was written. **Descriptive. No threshold, no verdict, and v1.38's
verdict is unchanged.**

## Result

**MDE80 = 1.00 MIC doubling.** With 80% power, this cohort could have detected
an effect of one MIC doubling between an isolate certain to retain a wild-type
copy at *ERG11* and one certain to have none. It detected nothing.

| beta (MIC doublings) | power |
|---|---|
| 0.000 | 0.035 |
| 0.250 | 0.133 |
| 0.500 | 0.338 |
| 0.750 | 0.623 |
| **1.000** | **0.825** |
| 1.250 | 0.948 |
| 1.500 | 0.990 |
| 1.750 | 1.000 |

n = 119, predictor range 1.000, predictor SD 0.418, outcome range 8.00
doublings, alpha 0.05, 400 simulations per point, 2,000 permutations per
simulation, seed 20261229.

## The curve behaves as a power curve must

Power at beta = 0 is **0.035** against a nominal alpha of 0.05 -- at or just
below size, which is what the 2,000-permutation concession was predicted to
do and confirms the bound is conservative rather than inflated. It rises
monotonically and saturates at 1.000 by beta = 1.75. The observed effect,
+0.379 with a bootstrap interval of [-0.266, +1.011], sits in the region where
this design has 19% power, and the interval's upper limit of 1.011 agrees with
the MDE of 1.00 as it should.

## What this does and does not license

**Licensed:** effects of one MIC doubling or more, across the full range of
P(no wild-type copy), are excluded at 80% power. Combined with
`data/validation/v138_predictor_spread.md` -- which shows the predictor's
range is 41 isolates at a median of zero reference reads against 29 deeply
read balanced heterozygotes, not coverage uncertainty -- v1.38 is a **real and
reasonably powered test of the central prediction, and it is negative.**

**Not licensed:** effects *smaller* than one doubling are not excluded. The
bound says the cohort could see a doubling, not that nothing exists. A
sub-doubling association remains possible and this design could not have found
it.

**Also not licensed:** any revision of v1.38's verdict, which was NEGATIVE and
stays NEGATIVE. This bound makes that null interpretable; it does not make it
a different result.

## Consequence for the paper

Section 3.13 attributes the registered nulls to the archive: no public cohort
combines retained heterozygosity with phenotype variance. That remains true of
the two cohorts it names and explains why such cohorts are rare. It can no
longer be offered as the reason *this* arm found nothing. The honest reading
is that the prediction was tested on a cohort that could have seen a one-
doubling effect and no effect appeared.

Whether buffering is clinically meaningful is precisely the question of
whether losing the last wild-type copy moves MIC by something like a doubling
or more. This cohort was powered for that and says no.

# The four Kaggle MDE runs — results

*Plan SHA-256 immediately before this line was added:* `b2d32f2278bd191a488a9665c723e0cff1f4eef783489aaad7659d16cf7d78fa`

Run 2026-12-30/31 on Kaggle under `mde_extension_protocol.md` and its
Amendment 1, both registered first. Each kernel cloned the public repository,
refused to start if the registration was absent from that commit, ran the
script's own self-test, then the analysis. JSON in `data/validation/mde_kaggle/`.

| run | commit cloned |
|---|---|
| v1.38 full rule | `c2f3acf` |
| v1.38 sensitivity | `c2f3acf` |
| four arms at 2,000 sims | `78745a4` |

**Descriptive throughout: no threshold, no verdict, no registered verdict
revised.**

## 1. v1.38 under its full three-condition rule: MDE80 = 1.125 doublings

Published, against the significance condition alone: **1.00**. Under all three
registered conditions: **1.125** — one grid step larger.

| b | significance | CI | AIC | all three |
|---:|---:|---:|---:|---:|
| 0.000 | 0.065 | 0.080 | 0.070 | 0.055 |
| 0.500 | 0.297 | 0.302 | 0.292 | 0.265 |
| 0.750 | 0.608 | 0.632 | 0.615 | 0.575 |
| 1.000 | 0.785 | 0.787 | 0.792 | **0.745** |
| 1.125 | — | — | — | **>= 0.80** |
| 1.250 | 0.970 | 0.965 | 0.973 | 0.955 |
| 2.000 | 1.000 | 1.000 | 1.000 | 1.000 |

The three conditions move **together** here — 0.785, 0.787, 0.792 at b = 1.0 —
which is the exact opposite of the four MIC arms, where the CI condition froze
while the other two reached certainty. v1.38's design is why: 118 distinct
covariate patterns across 119 isolates, P(no wild-type copy) correlated with
its covariates at only -0.17, +0.25 and -0.05, and 13% of bootstrap resamples
rank-deficient against the *C. tropicalis* arm's 60%.

**The disclosure is therefore discharged, and it was worth making.** The
published 1.00 was a lower bound, as the protocol said, and the bound is tight:
the true figure under the arm's own rule is 1.125. But **at exactly one
doubling the full rule reaches 0.745, not 0.80**, so the manuscript's
"powered to detect a one-doubling effect at 80%" is marginally overstated under
the rule v1.38 actually used. That is corrected in the manuscript rather than
left standing.

## 2. The censored-excluded sensitivity specification: MDE80 = 1.125, identical

v1.38's sensitivity analysis drops the 8 censored MICs (n = 111) and was
reported as agreeing with the primary. Its detectable effect had never been
computed. It is **1.125 doublings under the full rule — the same as the
primary**, with power 0.740 at b = 1.0 and 0.823 at b = 1.125.

So the agreement between v1.38's primary and its sensitivity analysis is **not
a power artefact**: both specifications could see the same size of effect, and
neither found one. Dropping 8 isolates cost nothing detectable.

## 3. The four arms at 2,000 simulations: the conclusion holds

Amendment 1A fixed that the registered 400-simulation figures are not replaced
by this rerun and that any disagreement is reported as one.

| arm | MDE80 (*P*), 400 | 2,000 | MDE80 (rule), 400 | 2,000 |
|---|---:|---:|---:|---:|
| albicans primary | 4.000 | **4.500** | > 16.0 | > 16.0 |
| albicans secondary | 8.500 | 8.500 | > 16.0 | > 16.0 |
| *C. tropicalis* primary | 4.500 | 4.500 | > 16.0 | > 16.0 |
| *C. tropicalis* secondary | 5.000 | 5.000 | > 16.0 | > 16.0 |

**One disagreement, reported as one.** The albicans primary arm's MDE80 under
the significance condition moves from 4.000 to 4.500, one grid step. That is
Monte Carlo noise at the 80% boundary, and it moves **against** the arm — the
larger figure makes the arm look worse, not better — so the conclusion is
unchanged. Per the amendment, **4.000 remains the registered figure** and is
not overwritten with 4.500; both are on the record here.

Everything else is firmer, not different:

- Size at b = 0 tightens to **0.047-0.057** against a nominal 0.05, from
  0.037-0.062 at 400 simulations. The simulation is calibrated.
- Every MDE80 under the full rule is still **> 16.0**.
- The *C. tropicalis* CI condition is still **exactly 0.000 at every grid
  point**, now at five times the simulations. With 2,000 simulations and zero
  rejections the 95% upper bound on that rate is below 0.002. The claim that
  this arm's registered rule could not have fired is not a small-sample
  artefact.
- The albicans arms' best full-rule power anywhere on the grid is 0.223 and
  0.376, against 0.245 and 0.362 at 400 simulations — the plateau is a
  plateau, not a slow climb.

## Operational note, recorded against this run

The kernels cloned the repository into `/kaggle/working`, which is the
kernel's own output directory, so each run's output carries a copy of the whole
repository: **917 MB across four kernels** and roughly 25 minutes of download
for four JSON files. The analyses are unaffected -- nothing read the extra
files -- but the generator should clone outside the output directory. Noted
here rather than silently fixed, because the figures above were produced by
kernels built the wrong way.

## 4. The condition diagnostic on the full grid: the attribution is settled

Amendment 1B, at 1,000 simulations over all 57 registered grid points
(`mde_extension_conditions_full.json`, commit `78745a4`). The coarse 7-point
run identified the binding condition; this describes its shape, and the shape
is flat.

| arm | corr with the predictor it is added to | significance across the grid | CI condition | best all-three |
|---|---:|---|---|---:|
| albicans primary | 0.941 | 0.045 → 1.000 | 0.020-0.242 | 0.242 |
| albicans secondary | 0.986 | 0.049 → 1.000 | 0.013-0.372 | 0.372 |
| *C. tropicalis* primary | 0.686 | 0.051 → 1.000 | **0.000 at all 57** | **0.000** |
| *C. tropicalis* secondary | 0.754 | 0.052 → 1.000 | **0.000 at all 57** | **0.000** |

The significance condition behaves correctly in every arm: it starts at nominal
size and reaches certainty. The CI condition never reaches 0.80 in any arm at
any effect size on the grid.

For the two *C. tropicalis* arms this is now **57,000 simulations per arm with
not one rejection of the CI condition**, which puts the 95% upper bound on that
rate below 0.0001. The statement that this arm's registered rule could not have
fired is as firmly established as a simulation can establish it.

For the albicans arms the ceiling is 0.242 and 0.372, reached and then flat.
Their failure is instability from near-collinearity (0.941 and 0.986) rather
than rank, which is why they retain a little power where *C. tropicalis* has
none — but not enough to matter at any effect size.

**All four Kaggle runs are now accounted for.** Nothing in them changes a
registered verdict. They corrected one published figure upward (v1.38's MDE80,
1.00 → 1.125 under the arm's own full rule), supplied one that had never been
computed (the sensitivity specification's, which matches the primary exactly),
and confirmed the four arms' conclusion at five times the simulation count with
a single one-step disagreement recorded as a disagreement.

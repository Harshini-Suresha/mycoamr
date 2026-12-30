# MDE extension protocol — the remaining MIC-regression null arms

*Plan SHA-256 immediately before this line was added:* `b2d32f2278bd191a488a9665c723e0cff1f4eef783489aaad7659d16cf7d78fa`

Registered 2026-12-30, **before the extension script was written or run**.
This extends `data/validation/mde_protocol.md`, which covered v1.38 alone.
Like it, this analysis is **descriptive**. It carries no threshold, returns no
verdict, and **cannot revise any registered verdict**. It answers only: what
size of effect could each arm have detected?

## Which arms this covers, and which it does not

Seven registered endpoints returned nulls. An MDE requires a design that can be
refitted and a test that can be rerun. That is true of **four** arms, all of
them the `y ~ reduced` vs `y ~ reduced + p_no_wt` nested comparison
registered in v1.18:

| arm | cohort | n | input |
|---|---|---:|---|
| primary (binary + p_no_wt) | albicans_matched_substitution | 25 | `p_no_wt_input_matched_substitution.tsv` |
| secondary (af_sum + p_no_wt) | albicans_matched_substitution | 25 | same |
| primary (binary + p_no_wt) | ctropicalis_primary_national_survey | 50 | `p_no_wt_input_ctropicalis_national_survey.tsv` |
| secondary (af_sum + p_no_wt) | ctropicalis_primary_national_survey | 50 | same |

**Excluded, with reasons fixed here rather than after seeing results:**

- **pooled_discordance (n = 17).** Its test is a patient-clustered bootstrap
  described in prose in the draft, not a rerunnable registered design. Its
  reduced model and clustering would have to be reconstructed, and those
  choices were not fixed in advance. Reconstructing them now would make the
  bound a product of this analysis's choices rather than the arm's.
- **v1.16 architecture test.** NOT EVALUABLE for want of any evaluable window:
  no isolate carries variants in three genes, so there is no design to refit.
  Its limit is the archive's, and no power calculation addresses that.
- **v1.28 (ESM-2 on *ERG11*).** A classification endpoint, not this nested
  regression, and it is beaten by its own position baseline. Its problem is
  not power.
- **Telomere-proximal / panel-position arm.** A different design, tested
  against a different null; not covered by this protocol.
- **v1.38.** Already covered by `mde_protocol.md`; see the addendum below.

## Procedure, per arm

Identical in structure to `mde_protocol.md`:

1. Fit that arm's **registered reduced model** `y ~ 1 + reduced` on the real
   data, keeping its fitted values and residuals.
2. For each effect size `b` on the grid, and each simulation, resample the
   **real residuals** with replacement and build
   `y* = fitted_reduced + b * p_no_wt + e*`.
3. Score `y*` with **that arm's own registered test, reused unmodified** --
   `freedman_lane_p` imported from `examples/p_no_wt_predicts_mic.py`, the
   same function that produced the arm's reported *P*.
4. Power at `b` is the rejection rate across simulations.
5. **MDE80** is the smallest `b` on the grid with power >= 0.80.

## Two rejection rules are reported, not one

`mde_protocol.md` scored rejection as **Freedman-Lane *P* < 0.05 alone**. But
the arm's registered rule for calling a result positive has **three**
conditions: *P* < 0.05 **and** the bootstrap CI lower bound above 0 **and**
Delta-AIC <= -2.0. Power against one condition is an upper bound on power
against all three, so an MDE computed the first way is a **lower bound** on the
MDE under the rule the arm actually used.

This extension therefore reports **both**:

- **`mde80_p`** -- rejection on *P* < 0.05 alone. Directly comparable to
  v1.38's published MDE80.
- **`mde80_rule`** -- rejection on all three registered conditions, using the
  arm's own bootstrap CI and AIC computed by the same `compare_increment`
  code path. This is the arm's real detection threshold.

Reporting only the first would flatter every arm. Reporting only the second
would break comparability with v1.38. Both are recorded.

**Addendum owed to v1.38.** The same gap applies to v1.38's published
MDE80 = 1.00 doubling: it was computed against the significance condition
alone, as its protocol registered, so it is a lower bound on v1.38's MDE under
its own three-condition rule. This extension computes v1.38's `mde80_rule` as
well, for disclosure. **It does not revise v1.38's verdict, its published
MDE80, or anything written about either**; the published figure stands as the
quantity its own protocol defined.

## Parameters, fixed here

- seed **20261230**; 400 simulations per grid point; 2,000 permutations per
  simulation; 1,000 bootstrap resamples per simulation for the CI condition.
- Grid on `b`, the coefficient per unit of `p_no_wt`, in two resolutions:
  **0 to 4.0 in steps of 0.125**, then **4.5 to 16.0 in steps of 0.5**.
- 2,000 permutations against the arms' reported 1,000 is more, not fewer, so
  the permutation *P* is at least as precise as the arm's own.
- If power does not reach 0.80 by `b` = 16.0, the result is reported as
  **"> 16.0"** and not extrapolated. That outcome is itself informative.

## Reported in two units

`p_no_wt` is a **sum** over matched calls, so its scale differs by arm: its
observed range is about 3 in the albicans cohort and 1 in the *C. tropicalis*
one. A coefficient is therefore not comparable across arms as it stands. Each
MDE is reported both as `b` and as **`b x observed predictor range`**, the
MIC doublings separating the arm's least and most buffered isolate at that
effect size. The second is the comparable figure.

## Guard

The script must self-test before touching real data, and must include a case
with **no predictor variance**, which has to return zero power. Any run whose
size at `b` = 0 departs materially from 0.05 is reported as such rather than
quietly accepted.

## Amendment 1 — three further runs, registered 2026-12-30 before they were built

The runs below were fixed here before the kernels that run them were written.
All remain **descriptive**: none carries a threshold, none returns a verdict,
and none can revise a registered verdict or a figure already published.

### A. Precision rerun of the four arms (2,000 simulations)

The figures in `mde_extension.json` were computed at the registered 400
simulations per grid point, which gives a Monte Carlo standard error of about
0.02 on a power near 0.3 -- enough to place an MDE80, but thin for the claim
that the confidence-interval condition *plateaus* rather than climbing slowly.
This rerun repeats the identical procedure at **2,000 simulations**, everything
else unchanged, seed 20261230.

**The 400-simulation figures remain the registered result.** This rerun is a
precision check on them and replaces nothing. If it disagrees materially --
if any MDE80 moves, or if a plateau turns out to climb -- the disagreement is
reported as a disagreement, and the registered figures are not quietly
overwritten with the newer ones.

### B. Condition diagnostic on the full registered grid (1,000 simulations)

`mde_extension_conditions.json` attributes the plateau using a coarse 7-point
grid at 200 simulations, which was enough to identify the binding condition
but not to describe its shape. This rerun uses the **full registered grid**
(0 to 4.0 by 0.125, then 4.5 to 16.0 by 0.5) at **1,000 simulations**. Same
attribution, finer resolution. It introduces no new condition and no threshold.

### C. v1.38's censored-excluded sensitivity specification

v1.38 reported a sensitivity analysis that drops the 8 censored MICs rather
than entering them at their boundary (n = 111, beta +0.232, *P* = 0.531), and
recorded that it agrees with the primary. Its **detectable effect was never
computed**. This run computes it, by the same protocol and on the same grid as
v1.38's published MDE, reporting both the significance-only and full-rule
figures.

Fixed before the run: the specification is v1.38's own -- drop rows whose
`censored` field is true, change nothing else -- and the result is reported
whichever way it falls. In particular, **if the sensitivity analysis turns out
to be worse powered than the primary, that is reported**, and it does not
license treating the primary's agreement with it as weaker or stronger
evidence than v1.38 already recorded.

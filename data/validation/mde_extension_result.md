# MDE extension result — what the remaining MIC arms could have detected

*Plan SHA-256 immediately before this line was added:* `b2d32f2278bd191a488a9665c723e0cff1f4eef783489aaad7659d16cf7d78fa`

Run 2026-12-30 under `data/validation/mde_extension_protocol.md`, registered
first. Machine-readable: `mde_extension.json` (bounds) and
`mde_extension_conditions.json` (per-condition diagnostic).
**Descriptive only: no threshold, no verdict, and no registered verdict is
revised.**

## The four arms

Outcome range is **9.0 MIC doublings** in both cohorts. `b` is the
coefficient per unit of `p_no_wt`; because `p_no_wt` is a *sum* over matched
calls its scale differs by cohort, so the comparable column is `b` x the
predictor's observed range.

| arm | n | size at b=0 | MDE80 (*P* only) | in doublings over the predictor's range | MDE80 (full rule) |
|---|---:|---:|---:|---:|---:|
| albicans primary (binary) | 25 | 0.037 | 4.000 | **12.0** | **> 16.0** |
| albicans secondary (af_sum) | 25 | 0.048 | 8.500 | **25.5** | **> 16.0** |
| *C. tropicalis* primary (binary) | 50 | 0.062 | 4.500 | **4.5** | **> 16.0** |
| *C. tropicalis* secondary (af_sum) | 50 | 0.052 | 5.000 | **5.0** | **> 16.0** |

Size at `b` = 0 is 0.037-0.062 against a nominal 0.05, so the simulation is
calibrated and the bounds are not an artefact of a mis-sized test.

**Read the fourth column against the 9.0 doublings of MIC actually present.**
Three of the four arms could only have detected, at 80% power, an effect
larger than the entire observed spread of the outcome. The best of them, the
*C. tropicalis* primary arm, needed 4.5 of the 9.0 available doublings. None of
these arms was in a position to detect an effect of reportable size, and
v1.38's MDE80 of 1.00 doubling is the only MIC arm that was.

## The binding constraint is the bootstrap CI condition, not power

The registered rule needs three conditions together. The diagnostic separates
them, and the separation is stark. At `b` = 16, an effect nearly twice the
outcome's whole range:

| arm | significance | CI | AIC | all three |
|---|---:|---:|---:|---:|
| albicans primary | 1.000 | 0.335 | 1.000 | 0.335 |
| albicans secondary | 1.000 | 0.335 | 1.000 | 0.335 |
| *C. tropicalis* primary | 1.000 | **0.000** | 1.000 | **0.000** |
| *C. tropicalis* secondary | 1.000 | **0.000** | 1.000 | **0.000** |

Significance and AIC both reach certainty. The CI condition does not move. On
the *C. tropicalis* cohort it is **zero at every effect size on the grid,
including the largest**: that arm's registered rule could not have fired, no
matter how strong the effect.

### Why, mechanically

- **`C. tropicalis`:** across 50 isolates there are only **three distinct
  (binary, p_no_wt) covariate patterns** -- (0, 0), (1, 1.000), (2, 0.316).
  The design has full rank on the whole cohort, but **1,196 of 2,000 bootstrap
  resamples (60%) are rank-deficient**, because a resample that misses one
  pattern loses a dimension. Least-squares returns a minimum-norm solution
  there, pulling the coefficient toward zero, so the 2.5th percentile of the
  bootstrap distribution is pinned at or below zero. That is exactly the
  published interval for this arm: **[0.0, 2.857]**, whose lower bound is
  literally 0.0.
- **albicans:** `p_no_wt` correlates with the predictor it is added to at
  **0.941** (binary) and **0.986** (af_sum). Near-collinearity makes the
  increment's bootstrap distribution enormously wide -- the published interval
  is **[0.116, 2.21e+06]** -- so the condition fails from instability rather
  than from rank.

A control rules out the code as the cause: on a well-conditioned synthetic
design all three conditions reach 1.000 at a large effect (the script's
self-test asserts it). The plateau is a property of these cohorts' designs.

## What this means, stated plainly

The paper's existing description of six nulls as **underpowered** is too
generous to the registration. For these four arms the honest statement is
stronger and less flattering: **the registered decision rule was close to
unsatisfiable on the cohorts it was registered against, and on the
*C. tropicalis* cohort it was unsatisfiable outright.** The thresholds were
never moved -- that record stands, and every one of them is still where it was
set. But leaving a threshold where it was set is not the same as having set it
somewhere a result could reach, and these arms show the difference.

This is a limitation of the pre-registration, not a defence of the nulls. It
does not make any null into a positive, and it does not license any claim
about the effect's existence or size. What it does is replace "no effect was
detected" with the more accurate "this design could not have detected one, and
in two arms could not have reported one at all".

## What is not covered

`mde_extension_protocol.md` fixed the exclusions before any of this was run:
pooled_discordance (no rerunnable registered design), v1.16 (no evaluable
window to refit), v1.28 (a classification endpoint beaten by its own position
baseline, so not a power question), and the panel-position arm (a different
design). v1.38's own full-rule figure is reported separately in
`v138_mde_full_rule.json`.

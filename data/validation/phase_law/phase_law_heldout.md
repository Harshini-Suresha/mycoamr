# v1.34 — the phase law predicts held out, but its shape does not earn its parameters

**Registered verdict: NEGATIVE.** Registered as v1.34 in `ANALYSIS_PLAN.md`
before being run, with the thresholds below fixed in advance. Three of four
cleared; the one that failed is the one the registration named as the real test.

## Result

Leave-one-isolate-out over six isolates and **12,890,743 read-resolved
pairs**. Fit on five, predict on the sixth, score against its observed cis/trans
counts by binomial log-loss per pair.

| predictor | pooled held-out negLL/pair |
|---|---:|
| assumed (p_trans = 0.5 at every step) | 0.693147 |
| flat, fitted to training isolates | 0.305617 |
| measured law A(1 - exp(-s/tau)) | **0.304551** |

| held out | pairs | assumed | flat | measured | fitted A | fitted tau |
|---|---:|---:|---:|---:|---:|---:|
| SAMN53807987 | 2,264,190 | 0.69315 | 0.31007 | **0.30892** | 0.0950 | 2.20 |
| SAMN53807988 | 1,891,437 | 0.69315 | 0.32007 | **0.31887** | 0.0950 | 2.20 |
| SAMN53807991 | 2,267,030 | 0.69315 | 0.31120 | **0.31007** | 0.0950 | 2.20 |
| SAMN53807993 | 1,993,507 | 0.69315 | 0.30312 | **0.30214** | 0.0950 | 2.20 |
| SAMN53807995 | 2,266,028 | 0.69315 | 0.31161 | **0.31044** | 0.0950 | 2.20 |
| SC5314 | 2,208,551 | 0.69315 | 0.27906 | **0.27827** | 0.1000 | 2.30 |

## Against the thresholds fixed in advance

| threshold | required | observed | met |
|---|---|---|:--:|
| beats assumed | 6 of 6 | **6 of 6** | yes |
| beats flat-fitted | at least 5 of 6 | **6 of 6** | yes |
| pooled margin over flat-fitted | >= 0.002 negLL/pair | **+0.001066** | **no** |
| held-out calibration error | < 0.02 | **0.0065** | yes |

## What this establishes, and what it takes away

**The level is worth a great deal.** Replacing the literature's assumed
asymptote of 0.5 with the measured value cuts held-out log-loss by **56.1%**, in
every one of the six held-out isolates, with no exception and almost no spread.
The fitted asymptote is stable across folds at **0.0950 to 0.1000**. This is a
measured improvement in prediction against ground truth, on data excluded from
the fit, and it is the clearest answer this project has to the question of
whether computing the quantity properly helps.

**The shape is worth almost nothing.** A constant fitted to the training
isolates reaches 0.305617 against the law's 0.304551 —
an improvement of **0.35%**, which is below the 0.002 margin fixed before the
run. Most pairs sit at small separations where the exponential has barely
risen, exactly as the registration's first named failure mode anticipated.

**The registration committed to a consequence and it is being carried out.** It
said that if the flat prior won or tied, "the manuscript's phase-law section must
be rewritten to report an asymptote rather than a law, and the two-parameter form
loses its justification." The margin failed, so the manuscript now reports a
measured **asymptote**, with the saturating form named as a fit that
cross-validation does not support over a constant. The threshold was not moved,
and the 0.35% was not reframed as a win.

## The honest reading

This makes the paper's claim smaller and better. "The unresolved-phase trans
prior should be about 0.097 rather than 0.5, and using the measured value more
than halves held-out log-loss" is simpler than a two-parameter law, is directly
actionable by anyone phasing *C. albicans*, and is now supported by held-out
prediction rather than by in-sample fit. What is lost is a functional form that
was never earning its second parameter.

The direction of the comparison against 0.5 was not in doubt before running and
the registration said so; the magnitude, the consistency across folds, and the
failure of the shape to contribute were all genuinely open, and the third is the
reason this was worth running.

## Limits

One het site participates in many pairs, so log-loss per pair overstates the
effective sample size. **No p-value is computed from these counts and none
should be.** This is an effect size with its per-isolate spread shown, not a
hypothesis test. SC5314 contributes 2,208,551 pairs and is reported
as its own row rather than pooled away.

# A learned baseline against the analytic posterior: the registered result

**Registered as ANALYSIS_PLAN.md v1.26 before any model was built; run once at
the registered scale; reported whichever way it came out.** Synthetic
throughout. Truth is known because it is generated. **No biological claim
follows from anything here**, and this is not a substitute for v1.24, which
remains unrun.

Produced by `examples/compare_learned_baseline.py`, 2,000,000 training rows,
250,000 each validation and test, 100,000 out-of-distribution. Raw report in
`learned_baseline_comparison.json`.

## Verdict: NEGATIVE. The analytic model holds.

| arm | n | analytic | network | difference |
|---|---|---|---|---|
| **primary** (beta-binomial, offset != 0) | 92,451 | 0.9551 | 0.9668 | **+0.0117** |
| control (offset == 0) | 64,455 | 0.9811 | 0.9854 | +0.0043 |
| out-of-distribution (CN 10, 12) | 100,000 | 0.8370 | 0.9480 | +0.1110 |

Balanced accuracy on "does any wild-type copy remain?". Bootstrap 95% CI on the
primary paired difference: **[+0.0105, +0.0130]**.

Architecture (64, 64), chosen on validation balanced accuracy (0.9801 against
0.9792 and 0.9799 for the larger two) and never on test. Training loss ratio
0.437, under the 0.60 floor, so the fit branch is satisfied.

## Why this is negative, stated plainly

**The confidence interval excludes zero. The network really is better.** It is
better by 0.0117, and the margin fixed in the registration before any data
existed was 0.05. A difference that is real and reliably measured but a quarter
of the size declared meaningful in advance is a negative result, and it is
recorded as one.

The temptation here is to report "the learned model significantly outperforms
the analytic posterior (p < 0.05)", which would be true as stated and
misleading. The registration exists to make that sentence unavailable. The
threshold was not moved after the fact, and the architecture grid was not
widened to chase the remaining 0.038.

**The control passed.** At offset 0 the analytic posterior is exact by
construction, and the network's edge there is +0.0043 -- below the margin, so
the primary is not void. Had the network won the control, the harness would have
been suspect rather than the finding real.

**The harness reproduces what is already published.** All four checked cells
land within tolerance of the figures in `supplied_copy_number_calibration.md`
and `copy_number_error_calibration.md`: 0.188 against 0.188, 0.210 against
0.194, 0.968 against 0.968, 0.980 against 0.983.

**The result is deterministic.** The comparison was run twice, independently,
and returned figures identical to four decimal places in every arm including the
bootstrap bounds. Nothing here depends on a lucky seed.

## The named failure mode that did not happen

The registration predicted, as its first failure mode, that a network win would
be an artifact of knowing the offset distribution and would **collapse
out-of-distribution**. It did not. At copy numbers 10 and 12, never trained on,
the network scores 0.9480 against the analytic posterior's 0.8370 -- the widest
gap anywhere in the study, and in the network's favour.

That is worth stating precisely because it is the opposite of what was
anticipated, and because it must not be promoted. The out-of-distribution arm is
reported separately and is **not pooled with the primary**, as registered. It
does not change the verdict. What it says is narrower: the analytic posterior
degrades at high copy number in a way a learned model does not, which is
consistent with the dispersion limit already measured at eight copies, and it
localises where the remaining headroom is.

## What this licenses

Per the pre-commitment in the registration: a learned model extracting
information the analytic posterior leaves behind licenses **marginalising over
copy number in the analytic model, not shipping a neural network**. On the
primary arm the effect is too small to license even that. On the
out-of-distribution arm it is large, but that arm is secondary by construction.

The honest summary is that the analytic posterior is close to the best available
reading of these counts in the regime it was registered against, and that its
known weakness at high copy number is real rather than irreducible -- something
recovers part of it, so an explicit treatment of copy-number uncertainty is
worth trying. That is a direction, not a result.

## What this does not license

No statement about any isolate, cohort or species. No claim that the library
predicts resistance. A model trained on the package's own likelihood measures
self-consistency under misspecification and inherits every assumption of the
simulator, which is the package's own generative model. `scikit-learn` remains a
development dependency and is not added to the runtime package; no trained model
is shipped, serialised or committed.

## Limits of this artifact

One concentration (20), one error rate (0.01), log-uniform depth on [10, 400],
integer copy-number offsets in [-2, +2], copy number treated as exactly known to
the generator. The out-of-distribution arm extends copy number only, not
dispersion or error rate. A real copy-number caller's error distribution is
still not modelled anywhere in this project.

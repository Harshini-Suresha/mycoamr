# Minimum detectable effect for the registered nulls — protocol

*Plan SHA-256 immediately before this line was added:* `b2d32f2278bd191a488a9665c723e0cff1f4eef783489aaad7659d16cf7d78fa`

Registered 2026-12-29, **before the power script was written and before any
power curve was computed**.

## What this is, and what it is not

A null says the registered conditions were not met. It does not say how large
an effect the design could have caught. This protocol fixes, in advance, how
that bound is computed, so that each null can be reported as *"effects of at
least X were detectable and none was seen"* rather than as a shrug.

**This is descriptive. It has no threshold, no verdict, and no hypothesis
test.** It cannot change any registered verdict, and no verdict may be revised
in the light of it. Its only output is a power curve and the effect size at
which power reaches a conventional 80%. If the bound turns out to be
uselessly wide, that is the finding and it is reported as such.

## Method, fixed here

For an arm with outcome `y`, covariates `X` and predictor `p` (the registered
P(no wild-type copy) term):

1. Fit the registered **null** model `y ~ X`, excluding `p`, and keep its
   fitted values and residuals. The real covariate structure and the real
   residual distribution are therefore preserved, not idealised.
2. For a candidate effect `b`, simulate `y* = Xb_hat + b*p + e*`, where `e*`
   is the null residuals resampled with replacement, keyed to a fixed seed.
3. Score `y*` with **the arm's own registered test, unmodified** -- for v1.38
   the Freedman-Lane permutation test on the same design -- and record whether
   it would have been rejected at the arm's own registered alpha.
4. Power at `b` is the rejection rate across simulations.
5. The **MDE80** is the smallest `b` on the grid whose power is at least 0.80.

Reusing the arm's own test is the point: a bound computed from a cleaner test
than the one that produced the null would overstate what the arm could see.

## Units, so the number is interpretable

`b` is in log2(MIC) per unit of P(no wild-type copy). Because P(no wild-type
copy) is bounded on [0, 1], `b` reads directly as **MIC doublings between an
isolate certain to retain a wild-type copy and one certain to have none** --
the contrast the buffering thesis is about.

## Parameters, fixed here

| | |
|---|---|
| seed | 20261229 |
| simulations per grid point | 400 |
| permutations per simulation | 2,000 |
| grid | b = 0.0 to 4.0 in steps of 0.125 |
| power target | 0.80 |
| alpha | each arm's own registered alpha |

2,000 permutations rather than the arm's 10,000 is a compute concession and is
disclosed; it makes the permutation *p* slightly noisier and therefore makes
the reported MDE slightly **conservative** (harder to reject), which is the
safe direction for a bound.

## Self-test, required before any real run

The script must pass synthetic checks whose answers are known by
construction: power must be at or near alpha when b = 0, must increase
monotonically with b up to sampling noise, and must reach 1.0 for a large b.
A run on cohort data before the self-test passes is not reportable.

## Scope

Applied first to v1.38, whose per-isolate rows are emitted by
`examples/score_v138_fan_dosage.py` alongside the verdict. Other arms may be
added only by extending this file first.

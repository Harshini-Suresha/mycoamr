# Cohort primary endpoint: directional evidence (supplementary)

post hoc supplementary — not pre-registered. This page summarises the *direction* of the
pre-registered primary estimate without changing its test.

## Pre-registered primary test (unchanged)

- Series: 12
- Spearman rho: 0.053
- Permutation p (two-sided): 0.8728
- 95% bootstrap CI: [-0.5704306224828619, 0.6880624620561867]
- Test: pre-registered two-sided permutation test, unchanged; no one-sided test is computed here

## Supplementary directional bootstrap

- Bootstrap P*(rho* > 0) = 0.5582 (55823/99997 valid resamples)
- Bootstrap P*(rho* < 0) = 0.4294; P*(rho* = 0) = 0.0124 (1240 resample(s) exactly zero)
- Bootstrap median rho: 0.054
- Resamples: 99997 valid + 3 degenerate dropped of 100000 requested; seed 20261210; unit: paired observations resampled with replacement
- Monte Carlo 95% CI for the proportion (Wilson): (0.555166646383864, 0.5613223734090038)

Primary-aligned run (10,000 resamples, the count behind the primary percentile CI, same seed): P*(rho* > 0) = 0.5582 (5582/10000 valid). The headlined run above is a refined 100,000-resample estimate of the same proportion (same seed, so its first primary-count resamples coincide with the aligned run); refinement shrinks Monte Carlo error only.

- BCa 95% CI for rho: [-0.6359151677977709, 0.6570183044350496] (bias-corrected and accelerated, primary-aligned resamples; beside the primary percentile CI, not a replacement)

## Leave-one-series-out stability

Dropping any single series (diagnostic on the same data, not replication):

- rho without the dropped series: [-0.083, 0.322]
- Bootstrap P*(rho* > 0) without the dropped series: [0.4017, 0.8486] (20000 resamples per drop, seed 20261210)
- Weakest single drop: patient 9 by proportion, patient 9 by rho

| dropped patient | rho without | P*(rho* > 0) without | valid resamples |
|---|---:|---:|---:|
| 1 | -0.010 | 0.4806 | 19998 |
| 14 | 0.034 | 0.5324 | 19998 |
| 15 | 0.131 | 0.6342 | 19997 |
| 16 | 0.049 | 0.5479 | 19999 |
| 30 | 0.142 | 0.6430 | 19998 |
| 42 | -0.069 | 0.4081 | 19999 |
| 43 | -0.025 | 0.4671 | 19999 |
| 59 | 0.034 | 0.5329 | 19998 |
| 7 | -0.025 | 0.4667 | 19997 |
| 9 | -0.083 | 0.4017 | 19996 |
| PA0188 | 0.322 | 0.8486 | 19994 |
| PA2062 | 0.137 | 0.6459 | 19997 |

The sign of the estimate is not carried by any one series if every
leave-one-out rho keeps its sign; that is stability to deletion, not
additional data.

## Minimum detectable effect (80% power)

No MDE input was supplied (--without-mde); none is reported.

## How to read this (and how not to)

- Post hoc supplementary summary, added after the primary result was seen; descriptive only.
- P*(rho* > 0) is a bootstrap resampling proportion, not a posterior probability that rho > 0.
- 1 - P*(rho* > 0) is not a one-sided p-value and must not be reported as one.
- The pre-registered two-sided primary test is unchanged; the direction of the estimate does not re-sign it.
- Not part of the Benjamini-Hochberg secondary family and not a new endpoint.
- BCa, the refined resample run, and leave-one-out are resummaries of the same ten series: robustness to resampling or to dropping one series is not independent replication (more series are the only real strengthening).
- The MDE section reuses the existing Gaussian-copula design-sensitivity simulation; it is model-based, not observed power.

Input report SHA-256: `00f8cbb18ebe5a548a260e15718b06398ce29954c872db35069432688fad44d2`

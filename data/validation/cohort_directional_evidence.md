# Cohort primary endpoint: directional evidence (supplementary)

post hoc supplementary — not pre-registered. This page summarises the *direction* of the
pre-registered primary estimate without changing its test.

## Pre-registered primary test (unchanged)

- Series: 10
- Spearman rho: 0.464
- Permutation p (two-sided): 0.1800
- 95% bootstrap CI: [-0.16788513371506436, 0.8866586276648859]
- Test: pre-registered two-sided permutation test, unchanged; no one-sided test is computed here

## Supplementary directional bootstrap

- Bootstrap P*(rho* > 0) = 0.9275 (92644/99882 valid resamples)
- Bootstrap P*(rho* < 0) = 0.0525; P*(rho* = 0) = 0.0199 (1990 resample(s) exactly zero)
- Bootstrap median rho: 0.464
- Resamples: 99882 valid + 118 degenerate dropped of 100000 requested; seed 20261210; unit: paired observations resampled with replacement
- Monte Carlo 95% CI for the proportion (Wilson): (0.9259101835119603, 0.9291259132226284)

Primary-aligned run (10,000 resamples, the count behind the primary percentile CI, same seed): P*(rho* > 0) = 0.9236 (9230/9993 valid). The headlined run above is a refined 100,000-resample estimate of the same proportion (same seed, so its first primary-count resamples coincide with the aligned run); refinement shrinks Monte Carlo error only.

- BCa 95% CI for rho: [-0.21718612138153467, 0.8856148855400954] (bias-corrected and accelerated, primary-aligned resamples; beside the primary percentile CI, not a replacement)

## Leave-one-series-out stability

Dropping any single series (diagnostic on the same data, not replication):

- rho without the dropped series: [0.318, 0.614]
- Bootstrap P*(rho* > 0) without the dropped series: [0.8079, 0.9598] (20000 resamples per drop, seed 20261210)
- Weakest single drop: patient 42 by proportion, patient 42 by rho

| dropped patient | rho without | P*(rho* > 0) without | valid resamples |
|---|---:|---:|---:|
| 1 | 0.440 | 0.9030 | 19976 |
| 14 | 0.438 | 0.9030 | 19976 |
| 15 | 0.609 | 0.9598 | 19895 |
| 16 | 0.524 | 0.9433 | 19905 |
| 30 | 0.614 | 0.9450 | 19976 |
| 42 | 0.318 | 0.8079 | 19876 |
| 43 | 0.393 | 0.8628 | 19876 |
| 59 | 0.438 | 0.9023 | 19964 |
| 7 | 0.393 | 0.8592 | 19869 |
| 9 | 0.440 | 0.8993 | 19977 |

The sign of the estimate is not carried by any one series if every
leave-one-out rho keeps its sign; that is stability to deletion, not
additional data.

## Minimum detectable effect (80% power)

At n = 10, 80% power would require a mean sample Spearman rho of approximately 0.753 (latent Gaussian correlation 0.893; estimated power 0.804, Monte Carlo 95% CI [0.8014576213597849, 0.8063790288456004]; estimated critical |rho| = 0.645 at two-sided alpha = 0.05). The observed rho (0.464) is below that detectable effect, so the non-significant two-sided primary result does not rule out a moderate positive association — and, symmetrically, the bootstrap proportion above does not establish one.

Source: `data/validation/cohort_power_sensitivity.json` (SHA-256 `09cbea97efef39e2af629fd9aa2655bf9ddfb7b8e52397e979de59921a4b557b`), a post hoc Gaussian-copula design-sensitivity analysis, not observed power.
The MDE simulation recorded an earlier cohort-report SHA-256; the report has since been regenerated. The series count and observed rho were re-checked against the current report and match (see the JSON output).

## How to read this (and how not to)

- Post hoc supplementary summary, added after the primary result was seen; descriptive only.
- P*(rho* > 0) is a bootstrap resampling proportion, not a posterior probability that rho > 0.
- 1 - P*(rho* > 0) is not a one-sided p-value and must not be reported as one.
- The pre-registered two-sided primary test is unchanged; the direction of the estimate does not re-sign it.
- Not part of the Benjamini-Hochberg secondary family and not a new endpoint.
- BCa, the refined resample run, and leave-one-out are resummaries of the same ten series: robustness to resampling or to dropping one series is not independent replication (more series are the only real strengthening).
- The MDE section reuses the existing Gaussian-copula design-sensitivity simulation; it is model-based, not observed power.

Input report SHA-256: `d94843021b2b0e42ca44c25e7fb7edbc1dccec5647047f89670819fb0edb843e`

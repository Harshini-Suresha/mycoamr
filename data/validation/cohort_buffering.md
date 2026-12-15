# Cohort analysis

- Generated: 2026-12-15T00:26:41+00:00
- Isolates expected/analysed: 42/42
- Coverage rule: >= 95% of 14,282,666 bp
- Analysis plan SHA-256: 37dc0df33ae703f031ef74a8102a5d61d840f1242bde3267ee15f7bfeb39ed5d

## Series (pre-registered endpoints)

| patient | baseline | MIC | endpoint | MIC | fold | Δunbuffered | ΔLOH bp | buffer losses | exclusion |
|---|---|---:|---|---:|---:|---:|---:|---:|---|
| 1 | SRR1548194 (1) | 0.250 | SRR1554088 (17) | 96.000 | 384.00 | 1 | 820000 | 0 |  |
| 14 | SRR1554184 (580) | 1.500 | SRR1554289 (2501) | 96.000 | 64.00 | 1 | 630000 | 1 |  |
| 15 | SRR1554174 (945) | 4.000 | SRR1554177 (1619) | 64.000 | 16.00 | 2 | 780000 | 2 |  |
| 16 | SRR1554297 (3107) | 4.000 | SRR1554302 (3120) | 96.000 | 24.00 | 0 | 1620000 | 0 |  |
| 30 | SRR1554310 (5106) | 0.500 | SRR1554308 (5108) | 0.750 | 1.50 | 1 | 2790000 | 0 |  |
| 42 | SRR1544598 (3731) | 256.000 | SRR1544616 (3733) | 256.000 | 1.00 | 0 | -50000 | 0 |  |
| 43 | SRR1554287 (1649) | 0.125 | SRR1554296 (3034) | 0.750 | 6.00 | 0 | -720000 | 0 |  |
| 59 | SRR1544628 (3917) | 2.000 | SRR1544691 (4639) | 128.000 | 64.00 | 1 | -40000 | 0 |  |
| 7 | SRR1542419 (412) | 0.250 | SRR1544065 (2307) | 0.750 | 3.00 | 0 | 170000 | 0 |  |
| 9 | SRR1542425 (1002) | 0.125 | SRR1544621 (3795) | 128.000 | 1024.00 | 1 | 3570000 | 0 |  |

## Primary endpoint

**unbuffered_delta vs log2(MIC fold change)**

- n = 10
- Spearman rho = 0.464
- 95% bootstrap CI = (-0.16788513371506436, 0.8866586276648859)
- permutation p = 0.1800

## Secondary endpoints

| endpoint | n | rho | 95% CI | p | BH-adjusted p |
|---|---:|---:|---|---:|---:|
| endpoint_unbuffered_vs_log2_mic | 37 | 0.587 | (0.29514462823071697, 0.8058322969447598) | 0.0003 | 0.0012 |
| buffer_losses_vs_log2_fold | 10 | 0.108 | (-0.42043748259126085, 0.5759037681214525) | 0.7688 | 0.7688 |
| loh_bp_vs_log2_fold | 10 | 0.419 | (-0.3670886075949367, 0.9148674680391871) | 0.2231 | 0.2974 |
| het_density_vs_log2_fold | 10 | -0.748 | (-0.9615384615384616, -0.1415948439609786) | 0.0167 | 0.0334 |

## Sensitivity: low-coverage isolates excluded

- n = 10, rho = 0.464, p = 0.1800, CI = (-0.16788513371506436, 0.8866586276648859)

## Sensitivity: probabilistic buffering (not pre-registered)

- n = 10, rho = 0.590, p = 0.0784, CI = (-0.11949685534591195, 0.9230769230769231)
- 1: Δexpected unbuffered = 1.000
- 14: Δexpected unbuffered = 1.000
- 15: Δexpected unbuffered = -0.249
- 16: Δexpected unbuffered = 0.000
- 30: Δexpected unbuffered = 1.000
- 42: Δexpected unbuffered = 0.000
- 43: Δexpected unbuffered = -0.000
- 59: Δexpected unbuffered = 2.000
- 7: Δexpected unbuffered = 0.000
- 9: Δexpected unbuffered = 1.000

_Per-variant P(no wild-type copy) from mycoamr.zygosity.buffering, summed per isolate. Reported beside the pre-registered hard unbuffered count; it does not replace the primary endpoint and is not part of the BH family._

## Sensitivity: coverage-aware HMM LOH (not pre-registered)

- series with both endpoints assessed: 10
- series usable at both ends: 10
- 1: ΔLOH (HMM) = 699790.108 bp
- 14: ΔLOH (HMM) = 542580.171 bp
- 15: ΔLOH (HMM) = 1029596.729 bp
- 16: ΔLOH (HMM) = 2088110.923 bp
- 30: ΔLOH (HMM) = -1930407.676 bp
- 42: ΔLOH (HMM) = 53325.111 bp
- 43: ΔLOH (HMM) = -607420.481 bp
- 59: ΔLOH (HMM) = 1089956.638 bp
- 7: ΔLOH (HMM) = 275987.824 bp
- 9: ΔLOH (HMM) = 3866253.786 bp

_The coverage-aware HMM separates windows that were sequenced from windows that merely held no heterozygous calls. These values are reported beside the counting scan as descriptive context; no hypothesis test is run on them and no registered endpoint is substituted._

## Prediction 3: LOH at resistance loci (pre-registered extension)

- Assayable isolates: 29; resistance loci: 47
- Loci in LOH: 19; matched-null expected: 10.360; ratio: 1.841
- One-sided permutation p = 0.0007 (10,000 permutations, seed 20261211)

| run | patient | loci | in LOH | expected | ratio | skipped |
|---|---|---:|---:|---:|---:|---:|
| SRR1542419 | 7 | 2 | 0 | 0.067 | 0.000 | 0 |
| SRR1542425 | 9 | 0 | 0 | 0 | — | 0 |
| SRR1542939 | 42 | 2 | 0 | 0.807 | 0.000 | 0 |
| SRR1544065 | 7 | 2 | 0 | 0.067 | 0.000 | 0 |
| SRR1544076 | 16 | 1 | 1 | 0.547 | 1.828 | 0 |
| SRR1544598 | 42 | 2 | 0 | 0.286 | 0.000 | 0 |
| SRR1544616 | 42 | 2 | 0 | 0.336 | 0.000 | 0 |
| SRR1544621 | 9 | 2 | 0 | 0.269 | 0.000 | 0 |
| SRR1544628 | 59 | 1 | 1 | 0.872 | 1.147 | 0 |
| SRR1544681 | 59 | 2 | 0 | 1.385 | 0.000 | 0 |
| SRR1544691 | 59 | 2 | 2 | 1.094 | 1.828 | 0 |
| SRR1548194 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548196 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548198 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548199 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548200 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548201 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548205 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548207 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548209 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548320 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548333 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1553997 | 1 | 1 | 1 | 0.168 | 5.950 | 0 |
| SRR1554081 | 1 | 1 | 1 | 0.168 | 5.950 | 0 |
| SRR1554082 | 1 | 1 | 1 | 0.168 | 5.950 | 0 |
| SRR1554083 | 1 | 1 | 1 | 0.227 | 4.407 | 0 |
| SRR1554088 | 1 | 1 | 1 | 0.227 | 4.407 | 0 |
| SRR1554174 | 15 | 3 | 0 | 0.000 | — | 0 |
| SRR1554177 | 15 | 3 | 3 | 0.529 | 5.667 | 0 |
| SRR1554178 | 9 | 3 | 3 | 0.605 | 4.958 | 0 |
| SRR1554184 | 14 | 1 | 0 | 0.034 | 0.000 | 0 |
| SRR1554287 | 43 | 1 | 0 | 0.092 | 0.000 | 0 |
| SRR1554289 | 14 | 1 | 1 | 0.303 | 3.306 | 0 |
| SRR1554292 | 14 | 1 | 1 | 0.294 | 3.400 | 0 |
| SRR1554296 | 43 | 0 | 0 | 0 | — | 0 |
| SRR1554297 | 16 | 2 | 0 | 0.000 | — | 0 |
| SRR1554300 | 16 | 2 | 0 | 0.000 | — | 0 |
| SRR1554302 | 16 | 2 | 0 | 0.576 | 0.000 | 0 |
| SRR1554304 | 16 | 1 | 0 | 0.000 | — | 0 |
| SRR1554307 | 64 | 1 | 0 | 0.000 | — | 0 |
| SRR1554308 | 30 | 2 | 2 | 1.179 | 1.696 | 0 |
| SRR1554310 | 30 | 1 | 0 | 0.060 | 0.000 | 0 |

_Null: one matched random position per locus, same chromosome, uniform over covered bases; identical loci per isolate preserved. Limitation: not matched for local gene density, GC or heterozygosity; variant-level, counting scan LOH. Not part of the BH family; one pre-specified test._

## Mixed-effects model

- 37 isolates, 10 patients, converged: True
- random intercept variance: 0.127

| term | estimate | SE | 95% CI | p |
|---|---:|---:|---|---:|
| Intercept | 0.343 | 0.153 | (0.043, 0.642) | 0.0248 |
| log2_mic | 0.120 | 0.029 | (0.063, 0.178) | 0.0000 |
| timepoint | 0.019 | 0.025 | (-0.030, 0.068) | 0.4492 |
| Group Var | 0.776 | 0.636 | (-0.471, 2.023) | 0.2225 |

Random slope on timepoint (per patient): converged False, log-likelihood -25.760 vs intercept-only -24.980; random slope variance 0.020.

Cluster bootstrap (patient (cluster bootstrap), 1000/1000 fits, seed 20261215): log2(MIC) estimate median 0.116, 95% CI (0.014, 0.195).

timepoint is MIC order within patient; no collection dates are in the manifest, so it is not an independent time axis

_BH is applied across the four secondary endpoints, not across series; one pair per series has no within-series test._

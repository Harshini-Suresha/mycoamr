# Cohort analysis

- Generated: 2026-12-19T13:16:24+00:00
- Isolates expected/analysed: 46/46
- Coverage rule: >= 95% of 14,282,666 bp
- Analysis plan SHA-256: 4fdb4a6ba4b3ffa5070d45c187b230889fa993fe3f5c8f874233cc4738c2367c

## Series (pre-registered endpoints)

| patient | baseline | MIC | endpoint | MIC | fold | Δunbuffered | ΔLOH bp | buffer losses | exclusion |
|---|---|---:|---|---:|---:|---:|---:|---:|---|
| 1 | SRR1548194 (1) | 0.250 | SRR1554088 (17) | 96.000 | 384.00 | 1 | 820000 | 0 |  |
| 14 | SRR1554184 (580) | 1.500 | SRR1554289 (2501) | 96.000 | 64.00 | 1 | 630000 | 1 |  |
| 15 | SRR1554174 (945) | 4.000 | SRR1554177 (1619) | 64.000 | 16.00 | 2 | 780000 | 0 |  |
| 16 | SRR1554297 (3107) | 4.000 | SRR1554302 (3120) | 96.000 | 24.00 | 0 | 1620000 | 0 |  |
| 30 | SRR1554310 (5106) | 0.500 | SRR1554308 (5108) | 0.750 | 1.50 | 1 | 2790000 | 0 |  |
| 42 | SRR1544598 (3731) | 256.000 | SRR1544616 (3733) | 256.000 | 1.00 | 0 | -50000 | 0 |  |
| 43 | SRR1554287 (1649) | 0.125 | SRR1554296 (3034) | 0.750 | 6.00 | 0 | -720000 | 0 |  |
| 59 | SRR1544628 (3917) | 2.000 | SRR1544691 (4639) | 128.000 | 64.00 | 1 | -40000 | 0 |  |
| 7 | SRR1542419 (412) | 0.250 | SRR1544065 (2307) | 0.750 | 3.00 | 0 | 170000 | 0 |  |
| 9 | SRR1542425 (1002) | 0.125 | SRR1544621 (3795) | 128.000 | 1024.00 | 1 | 3610000 | 0 |  |
| PA0188 | SRR11235432 (SP0206) | 0.500 | SRR11235431 (SP0369) | 256.000 | 512.00 | -1 | — | 0 | LOH missing (coverage rule) |
| PA2062 | SRR11235420 (SP2512) | 2.000 | SRR11235415 (SP2683) | 256.000 | 128.00 | 0 | — | 0 | LOH missing (coverage rule) |

## Primary endpoint

**unbuffered_delta vs log2(MIC fold change)**

- n = 12
- Spearman rho = 0.053
- 95% bootstrap CI = (-0.5704306224828619, 0.6880624620561867)
- permutation p = 0.8728

## Supplementary: directional bootstrap (post hoc — not pre-registered)

- bootstrap P*(rho* > 0) over valid resamples, with the below/zero counts, and a BCa 95% CI, from the same resamples as the primary 95% percentile bootstrap CI
- Bootstrap P*(rho* > 0) = 0.5582 (5582/10000 valid resamples; Monte Carlo 95% CI for the proportion = (0.5484462897512049, 0.5679090128384484))
- Bootstrap P*(rho* < 0) = 0.4300; P*(rho* = 0) = 0.0118 (118 resample(s) exactly zero); bootstrap median rho = 0.053; 0 degenerate resample(s) dropped of 10000 requested, seed 20261210
- BCa 95% CI = (-0.6359151677977709, 0.6570183044350496) (bias-corrected and accelerated, same resamples; beside the primary percentile CI)

_Descriptive only. P*(rho* > 0) is the share of bootstrap resamples landing above zero: it is not a posterior probability that the true rho is positive, and it is not a one-sided p-value (1 - P*(rho* > 0) must not be read as one). The pre-registered two-sided permutation p above is unchanged and is the primary test. The 80%-power MDE framing for this design is reported beside this proportion by examples/cohort_directional_evidence.py, which also reports leave-one-series-out stability. The BCa interval is beside the primary percentile CI, not a replacement. Not part of the BH family._

## Secondary endpoints

| endpoint | n | rho | 95% CI | p | BH-adjusted p |
|---|---:|---:|---|---:|---:|
| endpoint_unbuffered_vs_log2_mic | 41 | 0.418 | (0.11429492922424586, 0.683825435468972) | 0.0061 | 0.0244 |
| buffer_losses_vs_log2_fold | 12 | 0.087 | (-0.22727272727272727, 0.43768810953240855) | 0.9205 | 0.9205 |
| loh_bp_vs_log2_fold | 10 | 0.419 | (-0.3670886075949367, 0.9148674680391871) | 0.2231 | 0.2974 |
| het_density_vs_log2_fold | 12 | -0.441 | (-0.8494623655913979, 0.2903225806451613) | 0.1530 | 0.2974 |

## Sensitivity: low-coverage isolates excluded

- n = 10, rho = 0.464, p = 0.1800, CI = (-0.16788513371506436, 0.8866586276648859)

## Sensitivity: probabilistic buffering (not pre-registered)

- n = 12, rho = 0.466, p = 0.1289, CI = (-0.13454545454545455, 0.8697379474805547)
- 1: Δexpected unbuffered = 1.000
- 14: Δexpected unbuffered = 1.000
- 15: Δexpected unbuffered = 1.287
- 16: Δexpected unbuffered = 0.000
- 30: Δexpected unbuffered = 1.000
- 42: Δexpected unbuffered = -0.000
- 43: Δexpected unbuffered = -0.000
- 59: Δexpected unbuffered = 2.000
- 7: Δexpected unbuffered = 0.000
- 9: Δexpected unbuffered = 1.000
- PA0188: Δexpected unbuffered = 0.102
- PA2062: Δexpected unbuffered = 0.001

_Per-variant P(no wild-type copy) from mycoamr.zygosity.buffering, summed per isolate. Unresolved same-gene partners use the measured het-step block-switch trans model (v1.3; flat 0.5 asymptote at large separation), not the flat 0.5 of v1.2. Reported beside the pre-registered hard unbuffered count; it does not replace the primary endpoint and is not part of the BH family._

## Sensitivity: zygosity beyond variant burden (post hoc — not pre-registered)

- endpoint unbuffered count vs log2 MIC, holding the matched resistance-variant count fixed
- n = 41 isolates

| correlation | rho |
|---|---:|
| unbuffered count vs log2 MIC | 0.418 |
| matched resistance count vs log2 MIC | 0.347 |
| unbuffered vs matched count | 0.508 |
| **partial: unbuffered vs log2 MIC, matched held fixed** | **0.300** |

- partial permutation p (Freedman-Lane) = 0.0736; 95% CI (-0.055, 0.632) [bootstrap over isolates, 10,000 resamples, seed 20261218]
- matched counts observed: [0, 1, 2, 3]; unbuffered counts: [0, 1, 2]

_Unbuffered variants are a subset of matched resistance variants, so the two necessarily correlate; the partial rho asks whether zygosity carries MIC information beyond the count carried. Permutation is Freedman-Lane: only the part of log2 MIC that the matched count does not explain is shuffled, so the confounder's own association with the MIC is preserved in every permutation. Counts are small integers with heavy ties, so the partial correlation is approximate. Post hoc, added after the results existed; not part of the BH family, and it does not change the primary endpoint._

## Sensitivity: all consecutive pairs (post hoc — not pre-registered)

- Δunbuffered vs Δlog2 MIC over consecutive isolates in MIC-rank order
- Ordering: adjacent in (MIC, isolate number) order within patient; the manifest has no collection dates, so this is the same MIC order the mixed-model timepoint uses, not a verified chronology
- n = 29 consecutive pairs from 12 patients (0 pair(s) excluded, before or after VCF missing); 41 isolates in pairs, of which 17 are neither baseline nor endpoint isolates
- Pooled Spearman rho = 0.174
- Patient-cluster bootstrap 95% CI = [-0.44934332107922303, 0.5465273845381223] (10000/10000 valid resamples, seed 20261216)
- Within-patient permutation p = 0.2822 (10000 permutations, seed 20261217); 4 patient(s) with more than one pair contribute timing information

| patient | step | before (MIC) | after (MIC) | Δlog2 MIC | Δunbuffered | buffer losses |
|---|---|---:|---|---:|---:|---:|
| 1 | 0 | 1 (0.250) | 2 (1.000) | 2.00 | 0 | 0 |
| 1 | 1 | 2 (1.000) | 4 (3.000) | 1.58 | 0 | 0 |
| 1 | 2 | 4 (3.000) | 3 (4.000) | 0.42 | 0 | 0 |
| 1 | 3 | 3 (4.000) | 5 (4.000) | 0.00 | 0 | 0 |
| 1 | 4 | 5 (4.000) | 6 (4.000) | 0.00 | 0 | 0 |
| 1 | 5 | 6 (4.000) | 7 (4.000) | 0.00 | 0 | 0 |
| 1 | 6 | 7 (4.000) | 8 (4.000) | 0.00 | 0 | 0 |
| 1 | 7 | 8 (4.000) | 9 (4.000) | 0.00 | 0 | 0 |
| 1 | 8 | 9 (4.000) | 11 (4.000) | 0.00 | 0 | 0 |
| 1 | 9 | 11 (4.000) | 12 (4.000) | 0.00 | 0 | 0 |
| 1 | 10 | 12 (4.000) | 14 (24.000) | 2.58 | 1 | 0 |
| 1 | 11 | 14 (24.000) | 15 (24.000) | 0.00 | 0 | 0 |
| 1 | 12 | 15 (24.000) | 13 (32.000) | 0.42 | 0 | 0 |
| 1 | 13 | 13 (32.000) | 16 (96.000) | 1.58 | 0 | 0 |
| 1 | 14 | 16 (96.000) | 17 (96.000) | 0.00 | 0 | 0 |
| 14 | 0 | 580 (1.500) | 2440 (1.500) | 0.00 | 1 | 1 |
| 14 | 1 | 2440 (1.500) | 2501 (96.000) | 6.00 | 0 | 0 |
| 15 | 0 | 945 (4.000) | 1619 (64.000) | 4.00 | 2 | 0 |
| 16 | 0 | 3107 (4.000) | 3119 (96.000) | 4.58 | 0 | 0 |
| 16 | 1 | 3119 (96.000) | 3120 (96.000) | 0.00 | 0 | 0 |
| 30 | 0 | 5106 (0.500) | 5108 (0.750) | 0.58 | 1 | 0 |
| 42 | 0 | 3731 (256.000) | 3733 (256.000) | 0.00 | 0 | 0 |
| 43 | 0 | 1649 (0.125) | 3034 (0.750) | 2.58 | 0 | 0 |
| 59 | 0 | 3917 (2.000) | 4617 (64.000) | 5.00 | 2 | 1 |
| 59 | 1 | 4617 (64.000) | 4639 (128.000) | 1.00 | -1 | 0 |
| 7 | 0 | 412 (0.250) | 2307 (0.750) | 1.58 | 0 | 0 |
| 9 | 0 | 1002 (0.125) | 3795 (128.000) | 10.00 | 1 | 0 |
| PA0188 | 0 | SP0206 (0.500) | SP0369 (256.000) | 9.00 | -1 | 0 |
| PA2062 | 0 | SP2512 (2.000) | SP2683 (256.000) | 7.00 | 0 | 0 |

_Consecutive pairs from one patient are not independent, so the interval is a patient-cluster bootstrap and the p-value permutes Δunbuffered only within each patient; a patient with one pair contributes no timing information to the permutation. Reported beside the pre-registered baseline→endpoint primary (which is unchanged); not part of the BH family, and it cannot rescue or replace the primary. The isolate-level mixed model below is the formal all-isolates analysis._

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
- 9: ΔLOH (HMM) = 3882497.876 bp

_The coverage-aware HMM separates windows that were sequenced from windows that merely held no heterozygous calls. These values are reported beside the counting scan as descriptive context; no hypothesis test is run on them and no registered endpoint is substituted._

## Prediction 3: LOH at resistance loci (pre-registered extension)

- Assayable isolates: 30; resistance loci: 50
- Loci in LOH: 19; matched-null expected: 10.360; ratio: 1.834; 95% CI (1.046, 2.846) (isolate-cluster bootstrap; loci within an isolate are not independent, and a locus-level interval would be too narrow)
- One-sided permutation p = 0.0009 (10,000 permutations, seed 20261211)

| run | patient | loci | in LOH | expected | ratio | skipped |
|---|---|---:|---:|---:|---:|---:|
| SRR11235432 | PA0188 | 3 | 0 | 0.000 | — | 0 |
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

- 41 isolates, 12 patients, converged: True
- Every isolate with a numeric MIC and a VCF enters, including intermediates and singletons — not only baseline/endpoint isolates.
- random intercept variance: 0.125

| term | estimate | SE | 95% CI | p |
|---|---:|---:|---|---:|
| Intercept | 0.366 | 0.152 | (0.069, 0.663) | 0.0158 |
| log2_mic | 0.069 | 0.029 | (0.012, 0.126) | 0.0178 |
| timepoint | 0.038 | 0.029 | (-0.019, 0.094) | 0.1923 |
| Group Var | 0.571 | 0.485 | (-0.380, 1.522) | 0.2391 |

Random slope on timepoint (per patient): converged False, log-likelihood -32.958 vs intercept-only -32.775; random slope variance 0.000.

Cluster bootstrap (patient (cluster bootstrap), 1000/1000 fits, seed 20261215): log2(MIC) estimate median 0.065, 95% CI (-0.071, 0.157).

timepoint is MIC order within patient; no collection dates are in the manifest, so it is not an independent time axis

_BH is applied across the four secondary endpoints, not across series; one pair per series has no within-series test._

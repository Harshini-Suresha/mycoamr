# Cohort analysis

- Generated: 2026-12-12T23:12:53+00:00
- Isolates expected/analysed: 42/18
- Coverage rule: >= 95% of 14,282,666 bp
- Analysis plan SHA-256: 827ab8eab80d89921ae9c512257caecf89db8dd5984efe1fc95c9f5e354f5014

## Series (pre-registered endpoints)

| patient | baseline | MIC | endpoint | MIC | fold | Δunbuffered | ΔLOH bp | buffer losses | exclusion |
|---|---|---:|---|---:|---:|---:|---:|---:|---|
| 1 | SRR1548194 (1) | 0.250 | SRR1554088 (17) | 96.000 | 384.00 | — | — | — | baseline or endpoint VCF missing |
| 14 | SRR1554184 (580) | 1.500 | SRR1554289 (2501) | 96.000 | 64.00 | — | — | — | baseline or endpoint VCF missing |
| 15 | SRR1554174 (945) | 4.000 | SRR1554177 (1619) | 64.000 | 16.00 | — | — | — | baseline or endpoint VCF missing |
| 16 | SRR1554297 (3107) | 4.000 | SRR1554302 (3120) | 96.000 | 24.00 | — | — | — | baseline or endpoint VCF missing |
| 30 | SRR1554310 (5106) | 0.500 | SRR1554308 (5108) | 0.750 | 1.50 | — | — | — | baseline or endpoint VCF missing |
| 42 | SRR1544598 (3731) | 256.000 | SRR1544616 (3733) | 256.000 | 1.00 | 0 | -50000 | 0 |  |
| 43 | SRR1554287 (1649) | 0.125 | SRR1554296 (3034) | 0.750 | 6.00 | — | — | — | baseline or endpoint VCF missing |
| 59 | SRR1544628 (3917) | 2.000 | SRR1544691 (4639) | 128.000 | 64.00 | — | — | — | baseline or endpoint VCF missing |
| 7 | SRR1542419 (412) | 0.250 | SRR1544065 (2307) | 0.750 | 3.00 | — | — | — | baseline or endpoint VCF missing |
| 9 | SRR1542425 (1002) | 0.125 | SRR1544621 (3795) | 128.000 | 1024.00 | 1 | 3570000 | 0 |  |

## Primary endpoint

**unbuffered_delta vs log2(MIC fold change)**

- n = 2
- Spearman rho = —
- 95% bootstrap CI = —
- permutation p = —
- fewer than 3 pairs; no test

## Secondary endpoints

| endpoint | n | rho | 95% CI | p | BH-adjusted p |
|---|---:|---:|---|---:|---:|
| endpoint_unbuffered_vs_log2_mic | 17 | 0.470 | (-0.20428183096053187, 0.9049740892366924) | 0.0551 | 0.0551 |
| buffer_losses_vs_log2_fold | 2 | — | — | — | — |
| loh_bp_vs_log2_fold | 2 | — | — | — | — |
| het_density_vs_log2_fold | 2 | — | — | — | — |

## Sensitivity: low-coverage isolates excluded

- n = 2, rho = —, p = —, CI = —

## Sensitivity: coverage-aware HMM LOH (not pre-registered)

- series with both endpoints assessed: 2
- series usable at both ends: 2
- 42: ΔLOH (HMM) = 53325.111 bp
- 9: ΔLOH (HMM) = 3866253.786 bp

_The coverage-aware HMM separates windows that were sequenced from windows that merely held no heterozygous calls. These values are reported beside the counting scan as descriptive context; no hypothesis test is run on them and no registered endpoint is substituted._

## Prediction 3: LOH at resistance loci (pre-registered extension)

- Assayable isolates: 6; resistance loci: 10
- Loci in LOH: 4; matched-null expected: 2.871; ratio: 1.391
- One-sided permutation p = 0.2999 (10,000 permutations, seed 20261211)

| run | patient | loci | in LOH | expected | ratio | skipped |
|---|---|---:|---:|---:|---:|---:|
| SRR1542425 | 9 | 0 | 0 | 0 | — | 0 |
| SRR1544076 | 16 | 1 | 1 | 0.547 | 1.828 | 0 |
| SRR1544598 | 42 | 2 | 0 | 0.286 | 0.000 | 0 |
| SRR1544616 | 42 | 2 | 0 | 0.336 | 0.000 | 0 |
| SRR1544621 | 9 | 2 | 0 | 0.269 | 0.000 | 0 |
| SRR1548194 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548196 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548198 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548199 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548200 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548201 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548205 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548209 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548320 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1548333 | 1 | 0 | 0 | 0 | — | 0 |
| SRR1554081 | 1 | 1 | 1 | 0.168 | 5.950 | 0 |
| SRR1554308 | 30 | 2 | 2 | 1.265 | 1.581 | 0 |

_Null: one matched random position per locus, same chromosome, uniform over covered bases; identical loci per isolate preserved. Limitation: not matched for local gene density, GC or heterozygosity; variant-level, counting scan LOH. Not part of the BH family; one pre-specified test._

## Mixed-effects model

Not fitted: statsmodels is not installed (pip install mycoamr[stats])

## Missing VCFs

- SRR1554082: no VCF in results
- SRR1553997: no VCF in results
- SRR1554083: no VCF in results
- SRR1554088: no VCF in results
- SRR1542419: no VCF in results
- SRR1544065: no VCF in results
- SRR1554178: no VCF in results
- SRR1554292: no VCF in results
- SRR1554184: no VCF in results
- SRR1554289: no VCF in results
- SRR1554174: no VCF in results
- SRR1554177: no VCF in results
- SRR1554304: no VCF in results
- SRR1554297: no VCF in results
- SRR1554302: no VCF in results
- SRR1554300: no VCF in results
- SRR1554310: no VCF in results
- SRR1542939: no VCF in results
- SRR1554287: no VCF in results
- SRR1554296: no VCF in results
- SRR1544628: no VCF in results
- SRR1544681: no VCF in results
- SRR1544691: no VCF in results
- SRR1554307: no VCF in results

_BH is applied across the four secondary endpoints, not across series; one pair per series has no within-series test._

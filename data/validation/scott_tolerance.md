# Fluconazole tolerance vs heterozygosity (v1.7, pre-registered)

Exposure is Scott 2026's **published** heterozygosity, not a mycoamr
call, so this tests the buffering thesis as biology and is
independent of our variant calling. It does not validate the
software.

- isolates: 87, cases: 44
- direction predicted in advance: **negative**

## Primary

- rho (isolate level, n=87): **-0.077**
- rho (case level, n=44): -0.224
- permutation p (between cases, B=10000): **0.1393**
- cluster bootstrap 95% CI (cases resampled): (-0.413, 0.229)

## Secondary (BH-corrected across the three)

| exposure | n | rho (isolate) | rho (case) | p | BH |
|---|---:|---:|---:|---:|---:|
| chr1_heterozygosity_pct | 87 | -0.247 | -0.402 | 0.0064 | 0.0192 |
| chr3_heterozygosity_pct | 87 | -0.198 | -0.178 | 0.2476 | 0.3714 |
| chr4_heterozygosity_pct | 87 | 0.262 | 0.075 | 0.6233 | 0.6233 |

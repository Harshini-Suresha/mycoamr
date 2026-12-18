# Scott et al. 2026 per-variant replication (buffering vs SMG)

- Protocol SHA-256: `bdf7be53d1c79296e6750c4f5ba9f5dc1c3daf3e6176ebe3c7c0d14c8f31a6d4`
- Serial cases analysed: 17/17 usable; missing isolates: 0

## Primary endpoint: Δexpected unbuffered vs ΔSMG

- n = 17, rho = -0.5931372549019608, 95% CI = (-0.83, -0.1658291457286432), permutation p = 0.014498550144985502

## Secondary endpoints (BH-adjusted)

| endpoint | n | rho | 95% CI | p | BH p |
|---|---:|---|---|---|---|
| hard_unbuffered | 17 | None | None | None | None |
| loh_bp | 17 | 0.08957061957217305 | (-0.4360957041531581, 0.5500618046971569) | 0.7345265473452655 | 0.7345265473452655 |
| het_density | 17 | -0.16666666666666666 | (-0.667905824039653, 0.43246592317224286) | 0.5213478652134786 | 0.7345265473452655 |

## Truth case: isolate 120 (ERG251 W145*)

- R310Q: zygosity=hom_alt, matched records=0, P(no WT)=0.9999998881189712
- W145*: zygosity=het, matched records=0, P(no WT)=1.525017116900928e-07

_Tolerance (SMG) replication per frozen protocol; not pooled with the Ford MIC analysis. Spatially correlated windows and shared ancestry are not modelled; rho is descriptive._

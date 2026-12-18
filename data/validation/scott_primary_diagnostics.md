# Scott primary endpoint — influence and resolution diagnostics

Source: `data/validation/scott_buffering_replication.json` (protocol SHA-256 `bdf7be53d1c79296e6750c4f5ba9f5dc1c3daf3e6176ebe3c7c0d14c8f31a6d4`). Permutations: 10000, seed 0. Computed from the recorded per-case deltas, not by re-running the pipeline.

Published primary: rho = -0.5931, p = 0.0145, n = 17. Reproduced here: rho = -0.5931, p = 0.0150 (rho matches exactly: True).

## 1. Leave-one-out: stable

Dropping any single case leaves rho in [-0.7029, -0.5382], negative in every fit. The result is **not** carried by one or two influential series, so outlier sensitivity is not the problem.

| dropped | rho | change | p | sign kept |
|---|---|---|---|---|
| 8 | -0.5500 | +0.0431 | 0.0307 | yes |
| 9 | -0.5912 | +0.0020 | 0.0192 | yes |
| 14 | -0.6088 | -0.0157 | 0.0147 | yes |
| 26 | -0.5382 | +0.0549 | 0.0330 | yes |
| 27 | -0.5618 | +0.0314 | 0.0266 | yes |
| 28 | -0.5500 | +0.0431 | 0.0323 | yes |
| 29 | -0.7029 | -0.1098 | 0.0038 | yes |
| 32 | -0.6029 | -0.0098 | 0.0148 | yes |
| 35 | -0.5529 | +0.0402 | 0.0301 | yes |
| 36 | -0.5441 | +0.0490 | 0.0326 | yes |
| 37 | -0.6059 | -0.0127 | 0.0150 | yes |
| 40 | -0.5912 | +0.0020 | 0.0167 | yes |
| 41 | -0.6000 | -0.0069 | 0.0153 | yes |
| 48 | -0.5853 | +0.0078 | 0.0199 | yes |
| 51 | -0.6294 | -0.0363 | 0.0097 | yes |
| 52 | -0.6118 | -0.0186 | 0.0125 | yes |
| 53 | -0.6206 | -0.0275 | 0.0112 | yes |

## 2. Resolution floor: the result does not survive one

The exposure is a sum of `P(no wild-type copy)` over panel loci, so its unit is copies. Treating every `|delta|` below a floor as a genuine zero (tied rank) gives:

| floor | cases tied at zero | rho | p |
|---|---|---|---|
| 0e+00 | 1 | -0.5931 | 0.0150 |
| 1e-09 | 1 | -0.5931 | 0.0150 |
| 1e-08 | 2 | -0.5849 | 0.0167 |
| 1e-07 | 6 | -0.5512 | 0.0245 |
| 1e-06 | 8 | -0.4244 | 0.0909 |
| 1e-05 | 9 | -0.3609 | 0.1551 |
| 1e-04 | 9 | -0.3609 | 0.1551 |
| 1e-03 | 14 | -0.1456 | 0.5855 |
| 1e-02 | 16 | -0.1021 | 0.8194 |

Significance is lost at a floor of 1e-6 — a millionth of one copy. 8 of 17 cases lie within 1e-6 of zero and 14 within 1e-3; the median |delta| is 5.24e-06. The endpoint is therefore significant only if a change of order 1e-7 copies is read as a real exposure difference, which it is not.

## 3. The correlation comes from the cases that did not change

Splitting at |delta| = 1e-03: 14 cases did not meaningfully change (8, 9, 14, 26, 27, 28, 29, 32, 35, 36, 37, 41, 48, 53) and 3 did (40, 51, 52).

Within the 14 no-change cases alone, rho = -0.6879 (p = 0.0075) — **stronger than the full sample**. The full-sample result is produced by rank-ordering series whose exposure variable did not move; the three series that did move contribute nothing to the sign.

## Conclusion

The Scott primary endpoint is not interpretable as evidence against the buffering thesis. `Delta hard unbuffered` is [0] in every case (no variance, hence the inestimable hard analogue), and the probabilistic analogue is within a millionth of a copy of zero in 8 of 17 cases. The exposure does not vary in this cohort, so the thesis was not tested here in either form. Delta SMG, by contrast, is a real measurement (-0.158 to +0.082).

This does not rescue the thesis: a null elsewhere stays null, and this says nothing about the Ford/McTaggart MIC endpoint. It removes one specific claim — that Scott contradicts the predicted direction — and replaces it with the weaker, accurate statement that Scott cannot address the direction at all.

Reproduce: `python examples/scott_primary_diagnostics.py`.

# LOH HMM mean tract length, held out by study (v1.35)

Grid fixed before scoring: 20,000, 30,000, 50,000, 100,000, 200,000, 500,000, 1,000,000, 2,000,000 bp. The library assumes 1,000,000 bp.

80 of 81 runs scorable over 80 studies and 113,680 covered windows.

| fold | studies | runs | fitted mean tract | nll/window fitted | nll/window assumed | gain (nats) |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 14 | 14 | 100,000 | 10.8338 | 10.9504 | +0.1166 |
| 1 | 14 | 14 | 100,000 | 11.4910 | 11.6011 | +0.1102 |
| 2 | 13 | 13 | 100,000 | 11.1082 | 11.2106 | +0.1025 |
| 3 | 13 | 13 | 100,000 | 10.4699 | 10.5814 | +0.1115 |
| 4 | 13 | 13 | 100,000 | 11.5117 | 11.6371 | +0.1254 |
| 5 | 13 | 13 | 100,000 | 10.5586 | 10.6851 | +0.1265 |

Pooled fit over every run: **100,000 bp**.

Pooled gain +0.1154 nats per window against a registered margin of 0.002; 6 of 6 folds clear it against a registered 5.

**Verdict: POSITIVE.**

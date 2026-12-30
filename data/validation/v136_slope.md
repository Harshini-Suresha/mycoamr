# Is the posterior attenuated against isolate difficulty? The registered result

**Registered as ANALYSIS_PLAN.md v1.36 before any new isolate was called**, plan SHA-256 `d9887f5d31284c7ad3098ce001396ab6ee5ead1ccd88f30cd80e3b1c4f4f90d1`. Produced by `examples/score_v136_slope.py`, written before the inputs existed.

## Verdict on the primary: POSITIVE

Regressing `map_agreement` on `gt_agreement` over 28 isolates gives a slope of **0.0079** (95% bootstrap CI -0.2054 to 0.0860, 10,000 resamples, seed 20261226). The null is slope = 1.

| threshold | required | observed | met |
|---|---|---:|:--:|
| CI upper bound below 1 | < 1 | 0.0860 | yes |
| isolates with an advantage | >= 24 | 27 of 28 | yes |

## Per-study slope

| study | n | slope |
|---|---:|---:|
| SRR112 | 4 | 0.1610 |
| SRR113 | 4 | 0.3340 |
| SRR121 | 1 | n < 3 |
| SRR129 | 5 | 0.0768 |
| SRR135 | 10 | 0.1778 |
| SRR334 | 1 | n < 3 |
| SRR336 | 3 | 0.2052 |

Agreement is agreement, not accuracy: neither caller is a reference truth, so this endpoint does not become an accuracy claim whichever way it lands.

# P(no wild-type copy) predicts MIC — the v1.18 head-to-head

`ANALYSIS_PLAN.md` SHA-256: `eac577f01a061edc2a8c5b029d055c91e1780afe868c721f61b70f4873daeb25`

Registered in ANALYSIS_PLAN.md v1.18 before this analysis was run.
The null branch is registered there too: a non-positive increment is
reported as P(no wild-type copy) not beating a binary genotype call.

## ctropicalis_secondary_all

### primary_binary + p_no_wt (n = 80)
- increment coefficient: 0.2566 (95% bootstrap CI -0.7285 to 2.5797)
- Freedman-Lane p: 0.5546
- delta-AIC (full - reduced): 1.68
- LOIO CV RMSE reduced -> full: 1.019 -> 1.046

### secondary_af + p_no_wt (n = 80)
- increment coefficient: -1.1909 (95% bootstrap CI -2.4487 to 0.5493)
- Freedman-Lane p: 0.0298
- delta-AIC (full - reduced): -3.32
- LOIO CV RMSE reduced -> full: 1.014 -> 0.992

- primary positive by the v1.18 rule: False

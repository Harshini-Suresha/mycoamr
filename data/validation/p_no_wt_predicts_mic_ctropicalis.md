# P(no wild-type copy) predicts MIC — the v1.18 head-to-head

`ANALYSIS_PLAN.md` SHA-256: `547688518184d309636e561d89ce2643d12e440cb17735ec9ed06eda8286c6c5`

Registered in ANALYSIS_PLAN.md v1.18 before this analysis was run.
The null branch is registered there too: a non-positive increment is
reported as P(no wild-type copy) not beating a binary genotype call.

## ctropicalis_primary_national_survey

### primary_binary + p_no_wt (n = 50)
- increment coefficient: 2.1034 (95% bootstrap CI 0.0000 to 2.8571)
- Freedman-Lane p: 0.1019
- delta-AIC (full - reduced): -0.26
- LOIO CV RMSE reduced -> full: 1.199 -> 1.088

### secondary_af + p_no_wt (n = 50)
- increment coefficient: 1.0006 (95% bootstrap CI 0.0000 to 2.8673)
- Freedman-Lane p: 0.4714
- delta-AIC (full - reduced): 1.58
- LOIO CV RMSE reduced -> full: 1.082 -> 1.108

- primary positive by the v1.18 rule: False

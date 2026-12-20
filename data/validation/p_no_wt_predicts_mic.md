# P(no wild-type copy) predicts MIC — the v1.18 head-to-head

`ANALYSIS_PLAN.md` SHA-256: `f0b5eab8c91a4954979e2e69d4702a1363640696adcc0b3f8609ff9200c588ed`

Registered in ANALYSIS_PLAN.md v1.18 before this analysis was run.
The null branch is registered there too: a non-positive increment is
reported as P(no wild-type copy) not beating a binary genotype call.

## albicans_matched_substitution

### primary_binary + p_no_wt (n = 25)
- increment coefficient: 1.2563 (95% bootstrap CI 0.1164 to 2209686.6770)
- Freedman-Lane p: 0.4194
- delta-AIC (full - reduced): 1.24
- LOIO CV RMSE reduced -> full: 2.143 -> 2.145

### secondary_af + p_no_wt (n = 25)
- increment coefficient: 0.1055 (95% bootstrap CI -53.2231 to 19.0393)
- Freedman-Lane p: 0.9759
- delta-AIC (full - reduced): 2.00
- LOIO CV RMSE reduced -> full: 2.112 -> 2.127

- primary positive by the v1.18 rule: False

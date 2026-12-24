# v1.23: P(no wild-type copy) among discordant calls

Plan: ANALYSIS_PLAN.md v1.23 (SHA-256 47c11c826cec14d85148f8c9c07a5635bdd64885cf04cec87c231b183d2e32cc)

Registered before this fit. The cohort's marginal MIC distribution was
seen during the feasibility scan that motivated the section, which is
disclosed in the plan and makes this weaker than a blind registration.

- calls: 17, isolates: 13, patients: 8
- hard_het constant by construction: True
- increment coefficient: -9.0687 (cluster-robust SE 7.3604)
- patient-bootstrap 95% CI: -149046.7706 to 94858.8983
- Freedman-Lane p (patient sign-flip): 0.2364
- delta-AIC (full - reduced): +1.13

**Positive by the v1.23 rule: False**

The rule requires all three: p < 0.05, a CI excluding zero, and
delta-AIC < -2. A non-positive result is reported as the registered
null branch, not reinterpreted.

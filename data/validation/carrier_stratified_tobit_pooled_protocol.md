# Pooled carrier-stratified Tobit across existing cohorts — protocol

*Written 2027-01-01 before the pooled fit in
`examples/carrier_stratified_tobit_pooled.py` was run. **Exploratory: it
cannot revise v1.38, v1.18, v1.24 or any registered verdict**, and it does
not move the v1.54 eligibility floor. Code:
`examples/carrier_stratified_tobit_pooled.py`; output:
`carrier_stratified_tobit_pooled.{json,md}`.*

## Why this exists

v1.54 (`carrier_stratified_tobit_protocol.md`) fixed a per-stratum floor —
≥8 buffered and ≥8 unbuffered carriers, CN=2 — and exactly one stratum in
the cohorts audited there passed it (Fan 2023 *ERG11* `Y132F, S154F`):
Tobit +1.70 doublings, 95% CI [0.78, 2.67], n=30. One stratum is not a
replication. This follow-up asks the narrower, pooled question the
prospective design in `null_arms_solution.md` §D actually specifies: a
*common* within-mutation hom-vs-het difference across strata, estimated
with stratum fixed effects. It is a sensitivity to v1.54, not a new
registration and not a floor amendment: **per-stratum claims still require
the v1.54 floor, unchanged.**

## Enumeration first (done before fitting, reported in full)

Every local cohort with per-isolate fluconazole MIC and a callable ERG11
state was enumerated by mutation × zygosity state (buffered
`p_no_wt < 0.05`; unbuffered `p_no_wt > 0.95`; intermediate excluded),
before any state×MIC association was computed:

| cohort | both-state strata (buffered/unbuffered) | passes ≥8/≥8? |
|---|---|---|
| Fan 2023 (CN=2) | `Y132F,S154F` 16/14; `G464S` 2/1; `Y132F` 1/1; `Y257H` 0/6 | only the first |
| Gong/CHIF-NET 48 (chr5 CN≈2) | `T123I` 1/12; all other mutations single-state | no |
| Keighley *C. tropicalis* 83 | `S154F` 3/1 (+4 intermediate); `Y132F` 2/2 (+5 int.) | no |
| Ford 2015 (42 in manifest) | `V437I` 5/4; all other mutations ≤3 in a state | no |
| Matched substitution 26 | 2 buffered calls in total, across mutations | no |
| McTaggart 2020 serial (14) | no mutation with both states | no |
| Coste 2007 (9) | `S405F` 1 het / 2 hom in group C | no |
| Scott 2026 serial (101) | — | no MIC variance: FLC MIC50 is 0.5 µg/mL for 97 isolates and 1 for one; all susceptible. Excluded, not fitted |

Live recheck 2027-01-01: `PRJNA1452242` (CHIF-NET 2022–23, 604
*C. tropicalis* with MICs, the best candidate in `new_cohort_screen.md`)
still has **0 runs** in ENA and SRA. It remains the trigger cohort: if it
releases, this enumeration protocol is re-applied to it before any
association is computed.

## Pooled analyses (fixed here, reported whichever way they fall)

Units are mutation×cohort strata. A stratum enters a pooled fit only if it
contains both states (single-state strata carry no within-stratum
information and their fixed effect would absorb them). Censoring is
handled per cohort: rows flagged censored, or at the cohort ceiling value
(256 µg/mL where that is the top of the dilution series), enter the Tobit
likelihood as ≥ ceiling; all other rows are exact.

1. **Primary pooled (CN-known diploid only):** Fan CN=2 strata + Gong
   (chr5 CN ratio 0.96–1.01, i.e. diploid) strata, Tobit
   `log2MIC ~ stratum + unbuffered`. This is the v1.54 estimand pooled
   over the only two cohorts where CN=2 is measured rather than assumed.
2. **Sensitivity pooled (all both-state strata):** primary plus Ford,
   Keighley, matched, McTaggart and Coste strata, whose CN is unmeasured
   in the retained outputs. Reported as a sensitivity because CN>2
   carriers are exactly the dosage confound that attenuated the v1.54
   effect in `v154_robustness.json` (CN≤6: +1.05, CI crossing 0).
3. **Per-stratum descriptives:** for every both-state stratum with n≥6,
   a single-stratum Tobit (intercept + state) with bootstrap CI. These
   are descriptive; none is described as evaluable unless it meets the
   v1.54 floor.

CIs by within-stratum×state bootstrap (1,000 resamples, seed in script),
so resamples preserve the design's cell counts. OLS analogues are
reported alongside for comparability with the registered-rule triptych.

## Disclosure

Stratum counts and MIC value ranges per stratum were inspected during the
enumeration above, before this protocol was written. No state×MIC
association in any cohort was computed before fixing the models above.
The Fan stratum's MICs had already been printed in v1.54's audit. This is
exploratory reanalysis of existing data; the prospective design below is
the route to a registered answer.

## The prospective design that actually settles it

From `null_arms_solution.md` §D–E, instantiated here as the registration
to file **before any new isolate is called**:

- **Population:** carriers of matched resistance mutations, one species
  (start *C. albicans*), CN=2 at the locus (amplified loci excluded at
  eligibility), enrolled **during selection** — serial isolates through
  therapy and experimental-evolution lineages with per-lineage MIC —
  because the archive samples after selection, when the buffered state
  has already been lost (42/48 in CHIF-NET).
- **Design:** mutation-stratified, balanced buffered/unbuffered within
  stratum; ≥4 strata; primary pooled Tobit with stratum fixed effects;
  per-stratum fits only at ≥8/≥8; fixed assay (one medium — CLSI RPMI
  broth microdilution — because the same mutation's hom-vs-het increment
  is +2 or +3 doublings depending on medium in the allele-replacement
  literature); three-condition rule retained for the OLS sensitivity.
- **Size:** N=160 carriers (20/arm × 4 strata) detects δ=1 doubling at
  σ=2 with simulated power 0.88 under the full rule
  (`null_arms_solution.md` §D); δ=2 needs N=40.
- **Trigger cohort:** `PRJNA1452242` on release — enumeration first,
  association second, registration before calling.

Until such a cohort is sampled, the honest status is unchanged: the
MIC null has one estimable stratum against it (v1.54), a CN-dependent
attenuation already on record (`v154_robustness.json`), and a bound
tension with v1.38 (1.70 above 1.125) that this pooled sensitivity
informs but cannot resolve.

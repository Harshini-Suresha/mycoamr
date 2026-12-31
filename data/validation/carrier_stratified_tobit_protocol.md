# Carrier-only, mutation-stratified Tobit run — protocol

*Registered before the model in `examples/carrier_stratified_tobit_run.py` was
fitted. **Exploratory and descriptive: it cannot revise v1.38's verdict or any
registered verdict.** The data already exist and v1.38 was published on them;
what is new here is the estimand (a within-mutation hom-vs-het contrast with
censoring handled), not the isolates. This is the prospective design specified
in `null_arms_solution.md` §D, instantiated on the only existing stratum that
meets its eligibility floors. It is not a newly sampled prospective cohort
(see "Why not a new cohort" below).*

## Why this cohort, and why the others are out

Eligibility for the design: one substitution stratum, carriers in **both**
zygosity states by the mycoamr-derived state (below), diploid *ERG11* copy
number = 2 (amplification changes dosage independently of zygosity), MIC
measured. Audited before fitting:

| candidate stratum | buffered carriers | unbuffered carriers | verdict |
|---|---:|---:|---|
| Fan 2023 *ERG11* `Y132F, S154F`, CN=2 | 16 | 14 | **eligible — the run** |
| Fan `Y132F, S154F`, CN>2 | — | — | excluded from primary (dosage confound); sensitivity only |
| Fan `G464S` / `Y132F` / triple / `Y257H` | ≤2 each state | ≤6 | below floors → not evaluable |
| Gong 2023 ERG11 cohort (v1.24) | 4 with P(no WT) < 0.95 of 48 | 42 | already `NOT EVALUABLE` under v1.24; not re-run |
| Keighley *C. tropicalis* (v1.18 inputs) | 10 carriers total across all mutations | — | per-mutation floors fail by construction |
| PRJNA1394484 evolved SN95 lineages | — | — | no per-lineage MIC in the publication; ~150 GB of runs vs 22 GiB free disk. Cannot run here, and would not test MIC prediction anyway |

Floor, fixed here: a stratum is analysed only with **≥8 buffered and ≥8
unbuffered** carriers. Only the Fan CN=2 stratum passes.

## State definition (from v1.38's committed per-isolate output)

`data/validation/v138_result/v138_rows.tsv` carries, per isolate, mycoamr's
`p_no_wt` = maximum per-substitution P(no wild-type copy) at *ERG11*
(`examples/score_v138_fan_dosage.py:457`), plus MIC, censoring flag and copy
number. State is derived from that column only — Fan's own heterozygosity
column is never read as a predictor, per v1.38's rule:

- buffered: `p_no_wt < 0.05`
- unbuffered: `p_no_wt > 0.95` (v1.38's `P_NO_WT_CUT`)
- intermediate: excluded from the primary, counted and named in the output

## Primary analysis (fixed here)

On the CN=2 `Y132F, S154F` carriers with a defined state:

1. **Tobit (right-censored normal) estimate** of the hom-vs-het difference in
   log2 MIC: `log2MIC ~ 1 + unbuffered`, right-censoring at the stratum's
   assay ceiling (the largest censored MIC value; rows with the censoring
   flag set are treated as ≥ ceiling). 95% CI by within-state bootstrap
   (1,000 resamples, seed fixed in the script).
2. **Registered-rule triptych on OLS** for comparability with v1.38:
   Freedman–Lane p (10,000 permutations), isolate-bootstrap CI, ΔAIC of
   `y ~ unbuffered` vs `y ~ 1`. Reported, with no verdict language borrowed
   from v1.38.

## Sensitivities (fixed here, reported whichever way they fall)

- **S1, all copy numbers:** same stratum, all CN, state as above plus CN as a
  covariate in both Tobit and OLS; intermediates excluded and counted.
- **S2, continuous dosage:** all 119 Fan isolates, Tobit `y ~ n_subs + CN +
  aneuploidy + p_no_wt` — the v1.38 model with censoring handled instead of
  boundary entry. Reported for comparability; agreement or disagreement with
  v1.38's β = +0.379 is itself a result.

## Guard

The script self-tests before touching real data: state classification on
known values, Tobit recovery of a known censored effect beating
OLS-at-ceiling, and refusal (not-evaluable) when a stratum is below floor.
A run that cannot meet the floor says so and fits nothing.

## Disclosure

The author had seen v1.38's published aggregate result and the predictor
(state × CN) cross-tabulation before writing this protocol; the stratum's
MIC values were printed during that audit. Thresholds above were therefore
fixed without a Tobit/stratified fit ever having been run, but this is
exploratory reanalysis of published data, not a prospective registration.
Nothing here licenses revising v1.38.

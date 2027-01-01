# Alt-copy dosage at *ERG11* in the Fan 2023 tropicalis cohort — protocol

*Written 2027-01-01 before the fit in `examples/fan_erg11_alt_dosage.py`.
**Exploratory: it cannot revise v1.38's verdict or bound.** Code:
`examples/fan_erg11_alt_dosage.py`; output: `fan_erg11_alt_dosage.{json,md}`.*

## Why this exists

v1.38's continuous model (`log2MIC ~ n_subs + CN + aneuploidy + p_no_wt`,
Tobit version in v1.54's S2: β = −0.034, null) and v1.54's CN=2
within-stratum contrast (+1.70 [0.78, 2.67]) disagree, and the disagreement
is mechanical: at CN>2, `p_no_wt` saturates. A carrier with 5 alt copies and
1 WT copy has `p_no_wt ≈ 0` (buffered by that definition) and a high MIC; a
carrier with 1 alt + 1 WT (CN=2 het) also has `p_no_wt ≈ 0` and a low MIC.
`p_no_wt` cannot distinguish them; **alt-copy dosage can**. This analysis
replaces the saturating probability with the two counts it saturates from:

- `alt_dosage = AF × CN`, `wt_dosage = CN − alt_dosage`, where AF is the
  alt fraction at *ERG11* Y132F from the read depths in the local csq VCFs
  (same parser as `score_v138_fan_dosage.py`, which produced `v138_rows.tsv`),
  and CN is Fan's reported *ERG11* copy number (`v138_rows.tsv`).

## Cohort and variables (fixed here)

All 119 v1.38 carriers (`v138_cohort_resolved.tsv` joined to
`v138_rows.tsv`: MIC, censoring flag, CN, aneuploidy, `p_no_wt`). Y132F is
the primary substitution (present in 106/119; S154F is co-carried on the
same haplotype in the `Y132F, S154F` strata and is the sensitivity).
Isolates whose local VCF lacks a Y132F call with AD counts are excluded
and named. Censoring: rows flagged censored in `v138_rows.tsv` enter the
Tobit likelihood as ≥ the stratum ceiling (largest censored log2 MIC).

## Models (fixed here, reported whichever way they fall)

Primary (Tobit, all 119 carriers with Y132F depths):

```
log2MIC ~ 1 + alt_dosage + wt_dosage
```

β_alt > 0 is the dosage prediction; β_wt < 0 is the buffering prediction
(extra WT copies protect, holding alt copies constant); β_wt ≈ 0 with
β_alt > 0 is a pure alt-dosage effect with no WT protection beyond
dilution. 95% CIs by isolate bootstrap (1,000, seed in script); OLS
analogues reported alongside.

Sensitivities:

1. `log2MIC ~ 1 + alt_dosage + CN` (total-copy effect separated from
   composition).
2. S154F dosage in place of Y132F (linkage check: AFs should track).
3. `Y132F, S154F` strata only (104 carriers), primary model.
4. Comparator: v1.54's S2 specification refit under the same Tobit
   machinery on the same rows (`~ n_subs + CN + aneuploidy + p_no_wt`),
   so the dosage-vs-probability contrast is within one script.

No verdict language is borrowed from v1.38. If β_alt's CI excludes 0 in
the primary and β_wt is negative, that is exploratory evidence that the
v1.38 null was a parameterisation artefact at CN>2 — and it still does not
revise v1.38, whose estimand was the probability, on all 119, by
registration.

## Disclosure

Seen before writing this: v1.38's and v1.54's published aggregates, the
CN×state cross-tabulation, and (during the 2027-01-01 cohort sweep) the
per-group Hom/Het counts in Fan's Supplementary Data 3. Not seen: any
alt-dosage×MIC association in this cohort. Thresholds above were fixed
without fitting the dosage model.

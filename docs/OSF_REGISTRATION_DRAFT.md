# OSF registration draft — mycoamr validation programme

**Status: DRAFT for author to paste into an OSF registration form.**
Registration requires the author's OSF account; nothing here has been
submitted. Frozen rules below are taken verbatim from
`data/validation/ANALYSIS_DEVIATIONS.md`, `ANALYSIS_PLAN.md` and
`examples/heldout_atlas_validation.py` — update them here first if any
rule changes, then register the updated text.

## Title
Locked validation of ploidy-aware zygosity/LOH annotation in *Candida
albicans*: a frozen A/B atlas replication and pre-registered
serial-isolate buffering analysis.

## Hypotheses
1. Zygosity transitions track MIC rise: among serial pairs, resistance
   mutations becoming homozygous show larger MIC increases.
2. Trans compound heterozygotes behave like homozygotes (no wild-type
   copy remains despite heterozygous calls).
3. LOH tracts containing resistance genes are enriched in isolates
   whose MIC rose, relative to matched positions in the same genomes.

## Atlas population and split (frozen)
- Eligible ENA *C. albicans* runs: 2,449 (per `ANALYSIS_DEVIATIONS.md`
  selection rule); 90 studies drawn with seed `20261212`, smallest
  eligible run per study, 45 disjoint runs per partition (kernel A =
  discovery, kernel B = held-out), one run per study.
- Usability gate: ≥90% genome coverage (`MIN_RUN_COVERAGE`).
- Recurrence rule: windows assessable in ≥80% of bases, ≥3 assessed
  studies, ≥2 LOH and ≥2 heterozygous observations (effective
  minimum 4 assessed studies).
- Held-out criteria, manifest checks (45 QC runs/partition, one run
  per study, no A/B overlap) and hashing are implemented in
  `examples/heldout_atlas_validation.py`; thresholds will not be
  adjusted using partition B.

## Cohort endpoints (frozen, `ANALYSIS_PLAN.md`)
- Primary: Spearman correlation of Δunbuffered (hard count,
  endpoint − baseline) vs log2 MIC fold-change across the 10 Ford et
  al. 2015 series; two-sided permutation p, bootstrap CI.
- Secondary family (BH-adjusted): endpoint unbuffered vs log2 MIC;
  buffer losses vs log2 fold; LOH bp vs log2 fold; het density vs
  log2 fold.
- Prediction 3: matched-position permutation test (10,000
  permutations, seed 20261211).
- Mixed-effects model: `unbuffered ~ log2(MIC) + timepoint +
  (1 | patient)`, REML = false; random-slope variant reported
  alongside, never substituted.
- Probabilistic buffering (`P(no wild-type copy)`) is a labelled
  sensitivity analysis, **not** part of the pre-registered family and
  not a replacement primary endpoint.

## Negative controls (frozen before continuation outputs were read)
- Within-run LOH-label permutation (recurrence concentration) and
  resistance-panel window enrichment with chromosome/`n_runs`
  matching; protocol in
  `data/validation/atlas_negative_controls_protocol.md` (SHA-256
  recorded in result JSON). To be re-run unchanged on partition A at
  10,000 permutations after the final merge.

## Deviations
All dated deviations from the original plan are recorded in
`data/validation/ANALYSIS_DEVIATIONS.md` and will be linked from the
registration. Exploratory analyses (42-study post hoc split,
buffering sensitivity) are labelled exploratory wherever reported.

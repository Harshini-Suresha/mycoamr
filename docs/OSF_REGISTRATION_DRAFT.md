# OSF registration draft — mycoamr validation programme

**Status: DRAFT for author to paste into an OSF registration form.**
Registration requires the author's OSF account; nothing here has been
submitted. Frozen rules below are taken verbatim from
`data/validation/ANALYSIS_DEVIATIONS.md`, `ANALYSIS_PLAN.md` and
`examples/heldout_atlas_validation.py` — update them here first if any
rule changes, then register the updated text.

**Timing (2026-12-15).** Kernels for atlas C, Scott replication, ONT
long-read and Coste calling were launched on Kaggle on 2026-12-15;
this registration was prepared the same day and submitted without
waiting for kernel completion. No section claims prospective status.
The ONT long-read measurement is **not** part of this registration
(exploratory; `docs/LONGREAD_VALIDATION_PLAN.md`).

**Retroactivity (read before submitting).** This registration is
retrospective throughout: it is submitted after the analysis kernels
below were launched (2026-12-15) and makes **no prospective
preregistration claim** for any section (author decision 2026-12-15:
finish and submit everything without retaining prospective status).
What the frozen rules do establish, via dated records in
`ANALYSIS_DEVIATIONS.md` / `ANALYSIS_PLAN.md` / the Scott protocol, is
that the A/B split was locked before kernel-B inspection and the C/D
manifest, thresholds and Scott protocol were frozen before expansion
or Scott-annotation outcomes existed. Label every section
retrospective/locked in the OSF form; do not describe this
registration as preregistration.

## Title
Locked validation of ploidy-aware zygosity/LOH annotation in *Candida
albicans*: a locked-before-held-out-inspection (not prospectively
preregistered) A/B atlas replication, a locked atlas expansion, and a
serial-isolate buffering analysis (retrospective registration;
see Retroactivity above).

## Hypotheses
1. Zygosity transitions track MIC rise: among serial pairs, resistance
   mutations becoming homozygous show larger MIC increases.
2. Trans compound heterozygotes behave like homozygotes (no wild-type
   copy remains despite heterozygous calls).
3. LOH tracts containing resistance genes are enriched in isolates
   whose MIC rose, relative to matched positions in the same genomes.

## Atlas population and split (retrospective: locked before B, not prospectively preregistered)
- Eligible ENA *C. albicans* runs: 2,449 at draw time (per
  `ANALYSIS_DEVIATIONS.md` selection rule) — the 90-run atlas is a pilot
  drawn from that set, not the full eligible set; 90 studies drawn with
  seed `20261212`, smallest eligible run per study, 45 disjoint runs per
  partition (kernel A = discovery, kernel B = held-out), one run per
  study. The split was locked before kernel-B results were inspected
  but was not prospectively preregistered; submitting this registration
  does not change that.
- Usability gate: ≥90% genome coverage (`MIN_RUN_COVERAGE`).
- Recurrence rule: windows assessable in ≥80% of bases, ≥3 assessed
  studies, ≥2 LOH and ≥2 heterozygous observations (effective
  minimum 4 assessed studies).
- Held-out criteria, manifest checks (45 QC runs/partition, one run
  per study, no A/B overlap) and hashing are implemented in
  `examples/heldout_atlas_validation.py`; thresholds will not be
  adjusted using partition B.

## Atlas expansion partitions C/D (locked rules; retrospective registration)
Expansion beyond the 90-run pilot is optional compute, not a correction
to it. Recorded 2026-12-15 in `ANALYSIS_DEVIATIONS.md` before any
expansion run or outcome: from the ENA portal search of 2026-12-15
(13,623 runs), 2,037 runs in 97 studies were eligible
(`library_layout=PAIRED`, `library_strategy=WGS`, 0.4–3.0 Gb
`base_count`; excluding every frozen-manifest study, Ford 2015
`PRJNA257929`, and the SC5314 reference study `PRJNA265881`). One run
per study (smallest `run_accession`), studies sorted alphabetically,
`random.Random(20261216).sample(studies, 90)`, first 45 (alphabetical)
= partition C, next 45 = partition D, frozen in
`data/validation/atlas_expansion_manifest.tsv` (SHA-256
`abe1bc4c3749c622262f424c3b53a56bdcc89f01e1b1e05b6935e90d6a6c00f8`).
Same pipeline, ≥90% coverage gate and `n_runs >= 5` merge rule as A/B;
C/D merged and reported separately first, and the A/B hold-out result
is not revised by expansion data. **Retrospective:** the registration
was submitted after the C kernel launched, with no prospective claim;
the manifest and rules above were frozen (2026-12-15) before any
expansion outcome was inspected, and that freeze — not this
registration — is the evidence. The remaining 7
eligible studies not drawn are left for a future draw under a new seed.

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
  recorded in result JSON). The frozen B=1,000 primary on partition A
  is unchanged; the B=10,000 run, coverage-quartile stratification and
  GC/gene-density/mappability-matched sensitivities were added
  2026-12-15 as labelled sensitivities beside it
  (`atlas_negative_controls_A10k*`, `*_stratified*`,
  `*_gc_matched*`), not replacements.

## Deviations
All dated deviations from the original plan are recorded in
`data/validation/ANALYSIS_DEVIATIONS.md` and will be linked from the
registration. Exploratory analyses (42-study post hoc split,
buffering sensitivity) are labelled exploratory wherever reported.

## Scott et al. 2026 replication (added 2026-12-15, before execution)
- Protocol: `data/validation/scott_replication_protocol.md`,
  SHA-256 `bdf7be53d1c79296e6750c4f5ba9f5dc1c3daf3e6176ebe3c7c0d14c8f31a6d4`,
  written 2026-12-15 before any mycoamr annotation of a Scott-cohort
  isolate (bulk transcription replication on published Table S1 only;
  truth-case read download began the same day, no annotation results
  inspected before this freeze).
- Cohort: 101 isolates / 55 cases (PRJNA1068683); 17 serial cases with
  numeric SMG at first and last isolate form the primary set.
  Phenotype: mean fluconazole SMG (tolerance); MIC is invariant
  (100/101 at 0.5 mg/L) and is **not** an endpoint here — analysed
  separately from the Ford MIC analysis throughout, never pooled.
- Calling (fixed): `make_real_vcf.sh` 7M-pair cap per isolate;
  coverage gate ≥95% for genome-wide LOH quantities.
- Primary endpoint: Spearman ρ between Δ(expected unbuffered,
  probabilistic buffering sum) and ΔSMG across the 17 serial cases,
  bootstrap CI + permutation p (cohort machinery, seed 20261210).
  Secondary endpoints (BH family): Δhard unbuffered, ΔLOH bp
  (gated isolates), Δhet density per covered Mb. Truth case:
  isolate 120 (SRR33436583) ERG251 W145* must report heterozygous,
  panel-novel, not a resistance match.
- Registration action for author: paste this section + protocol file
  into the retrospective OSF registration (the protocol freeze itself
  predates annotation execution; the registration does not claim
  prospective protection); record the OSF DOI back into this file.

## Submission checklist (author, ~10 minutes on osf.io)

1. Log in at osf.io with the account that will own the project.
2. Create a registration (OSF Preregistration template) on the
   `mycoamr` project; paste Title, Hypotheses, and the Atlas, Cohort,
   Negative-controls, Deviations and Scott sections above verbatim.
3. Attach/link `ANALYSIS_PLAN.md`, `ANALYSIS_DEVIATIONS.md`,
   `atlas_negative_controls_protocol.md`,
   `scott_replication_protocol.md` and
   `data/validation/atlas_expansion_manifest.tsv` (SHA-256 in the
   expansion section).
4. Label every section retrospective exactly as written above; make
   no prospective preregistration claim anywhere in the form.
5. Register (do not leave as draft), then record the OSF DOI and
   registration date back into this file and tick `ROADMAP.md` §7.
6. Kernel outputs (atlas C/D, Scott) may be pulled and inspected
   before or after registering, per author decision 2026-12-15; the
   registration timing does not gate the analysis.

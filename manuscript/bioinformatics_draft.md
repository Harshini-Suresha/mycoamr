# mycoamr: ploidy-aware probabilistic annotation of fungal antimicrobial-resistance variants

**Draft skeleton — Bioinformatics (Oxford) target.**
Numbers marked `[PENDING]` await the 90-run atlas completion and the
DeepVariant kernel; everything else is from generated artifacts cited
inline. Do not submit until placeholders are replaced and `ROADMAP.md`
Phase 3 boxes are ticked.

## Abstract

Existing fungal AMR tools collapse diploid genotypes or drop
heterozygous calls, although zygosity state itself determines phenotype
in *Candida albicans* — heterozygous ERG251 loss drives azole tolerance
while homozygous loss impairs fitness. We present mycoamr, an importable
Python (and R) library that annotates VCFs without collapsing genotype:
hard zygosity calls with allele fractions traced to their source field,
beta-binomial zygosity posteriors `P(AA), P(Aa), P(aa)`, extended
dosage/subclonal states, a coverage-aware HMM posterior for loss of
heterozygosity (LOH), phase-aware compound heterozygosity, and the joint
quantity the buffering thesis actually needs — per-variant
`P(no wild-type copy remains)` — matched against FungAMR records with
full provenance. Posterior calibration was measured three ways
(synthetic truth grids, empirical fits on 4 clinical isolates,
orthogonal-caller concordance); the serial-isolate buffering hypothesis
was tested on the Ford et al. 2015 cohort (42 isolates, 10 patients)
with pre-registered hard-count endpoints and a probabilistic
sensitivity analysis. `[PENDING: atlas final + held-out numbers]`
`[PENDING: DeepVariant concordance numbers]`

## Introduction

- Fungal AMR tooling is pipelines/workflows/web portals; none is an
  importable, composable library (Microbial Genomics 2026 review).
- Diploid handling is the documented gap: tools limited to haploid
  calling, unable to detect heterozygous variants or minor alleles,
  despite *C. albicans* being obligately diploid with a heterozygous
  SNP every ~267 bp.
- LOH is an established route to azole resistance (Ford et al. 2015,
  serial isolates with MICs; Vande Zande et al. 2024; Després et al.
  2025) and heterozygosity modulates tolerance without changing MIC
  (Scott et al. 2026, ERG251). Bounded novelty claim (see
  `notes/prior-art-search.md`): to our knowledge no study has resolved
  *per-variant* zygosity/phase transitions across serial clinical
  isolates and tested them against MIC trajectories, including
  wild-type buffering and trans compound heterozygosity. We claim the
  measurement gap, not the biology.

## Methods

### Library design
Importable package (`mycoamr.annotate_vcf`), thin CLI, R bridge with
golden-output parity. Pure-Python VCF/VCF.gz parser (no BCF, no
alignment/calling — the layer starts where variant calling ends).
Allele fraction provenance: measured sources only (FORMAT/AD, AO/RO,
DP4, AF/VAF+DP); INFO/AF is population frequency unless explicitly
allowed.

### Probabilistic zygosity
Beta-binomial posterior over AA/Aa/aa from read counts (error-folded
hom states, concentration 20, log-sum-exp normalisation), extended
dosage states (1/3, 2/3, subclonal minor) for aneuploid/subclonal
loci, and the coverage-aware two-state Poisson HMM giving per-window
`P(LOH)` with expected-false-bp accounting. Defaults are empirical:
concentration fits pooled κ=17.6/18.7 (bcftools/FreeBayes batch4),
error tails 0.022/0.008 bracket the 0.01 default
(`data/validation/zygosity_posterior_calibration.md`).

### Buffering
`P(no WT) = P(aa) + P(Aa)·P(at least one trans partner)`, with LOH
entering as a genotype prior (residual-het ε=0.02 default; measured
density-ratio pooled 0.074, negligible sensitivity) and unresolved
phase at prior 0.5 (load-bearing for het–het pairs, caveated;
`data/validation/buffering_calibration.md`).

### Validation sets
- **Orthogonal callers**: 4 batch4 isolates, bcftools primary vs
  FreeBayes, `[PENDING: DeepVariant third caller, Kaggle kernel]`.
- **LOH atlas**: frozen disjoint A (discovery) / B (held-out) sets,
  45 studies each, seed 20261212; recurrence rule ≥3 assessed studies
  with ≥2 LOH and ≥2 het observations. `[PENDING: final 90-run numbers]`
- **Ford cohort**: 42 isolates, 10 patients, pre-registered primary
  endpoint (Δunbuffered vs log2 MIC fold-change), BH secondary
  family, mixed-effects model with cluster bootstrap; probabilistic
  buffering as labelled sensitivity (`ANALYSIS_PLAN.md` v1.2).
- **Scott cohort**: tolerance (SMG) endpoint analysed separately;
  MIC does not vary (100/101 at MIC50 0.5 mg/L), so it is not pooled
  with the Ford MIC analysis.

## Results

### Calibration
- Synthetic grids: pooled ECE 0.006 (well-specified and empirical
  ref-bias), ≤0.039 under misspecification; posterior beats the
  threshold classifier at every depth/scenario; binomial competitor
  log-loss degrades under overdispersion (0.52–0.97 vs 0.21–0.25).
- Orthogonal (bcftools↔FreeBayes): GT agreement 99.7–99.8% on shared
  sites; posterior-vs-other-GT ECE 0.006–0.008.
  `[PENDING: DeepVariant]`

### Missed-calls benchmark (Figure 2 data)

On 407,247 measured sites across the four batch4 isolates
(`examples/missed_calls_benchmark.py`): 16,393 GT-vs-posterior-MAP
disagreements (4.0%); 24,589 het GT calls and 4,113 hom GT calls carry
max posterior < 0.9; 450 panel-gene het variants have
`P(no wild-type copy) >= 0.5` through a same-gene partner — invisible
unbuffered candidates a hard-call pipeline reports as ordinary hets.
FUNGAR-called loci resolve sharply by state: ERG11 K143R is hom-alt
with `P(no WT) ≈ 1.0` in two isolates (resistant SRR1544621 lineage)
while ERG11 F126L is het with `P(no WT) ≈ 0` (buffered) in the same
isolates — presence-only tools report both identically.

### Ford cohort (42 isolates, 10 series)
- Primary (pre-registered hard count): Spearman ρ = 0.464,
  permutation p = 0.180, 95% CI (−0.168, 0.887) — underpowered at
  n = 10; reported as effect size, not as absence of effect.
- Probabilistic buffering sensitivity: ρ = 0.590, p = 0.078,
  CI (−0.119, 0.923).
- Secondary (BH): endpoint unbuffered vs log2 MIC ρ = 0.587
  (adjusted p = 0.0012); het density ρ = −0.748 (adjusted p = 0.033).
- Prediction 3 (LOH at resistance loci): 19/47 loci in LOH vs 10.36
  expected matched, ratio 1.84, permutation p = 0.0007.
- Mixed-effects: log2(MIC) coefficient 0.120 (95% CI 0.063–0.178);
  patient-cluster bootstrap (1000×) CI (0.014, 0.195); random-slope
  model did not converge beyond the intercept-only fit
  (loglik −25.76 vs −24.98) and is reported as such.
Source: `data/validation/cohort_buffering.md` (regenerated 2026-12-15).

### LOH atlas
`[PENDING: final 90-run merge, held-out A/B replication fraction,
negative controls at 10,000 permutations on partition A]`
Interim (70 logged, 64 usable): 1,432 recurrent windows at n_runs ≥ 5
(`data/atlas_merged_partial/atlas_summary.md`).

## Discussion

- The contribution is measurement: genotype-resolution, phase-aware,
  posterior quantification that exposes buffering/exposure states bulk
  calls cannot express — not a new resistance database or a first
  LOH–resistance claim.
- Limitations (README "Known limits"): no BCF; FungAMR adapter only;
  no chromosome-level aneuploidy/CNV inference; tolerance not
  modelled (Scott cohort handled as separate SMG endpoint); promoter
  variants recognised, not interpreted; phase limited to fragment
  length; LOH vs coverage-gap ambiguity without a coverage track.
- Cohort power: n = 10 series cannot settle the buffering thesis;
  the estimate and its interval are the result, with the Scott
  replication as the independent tolerance-side check `[PENDING]`.

## Data / code availability
`[PENDING: public repo URL, PyPI, Zenodo DOI — deferred by author decision 2026-12-15; no public claim until released]`

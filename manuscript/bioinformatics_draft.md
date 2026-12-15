# mycoamr: ploidy-aware probabilistic annotation of fungal antimicrobial-resistance variants

**Article type:** Original Paper (recommended; Application Note is the
fallback if length must be cut to ~2,600 words / 1 figure).
**Status:** complete except `[PENDING]` items gated on the 90-run atlas
completion and the DeepVariant Kaggle kernel. Do not submit until those
are filled and the release checklist (`docs/RELEASE_CHECKLIST.md`) is
executed at the author's direction.

Author: Harshini Suresha [affiliation/contact email to be added]
Running title: mycoamr

## Abstract

**Summary:** Fungal antimicrobial-resistance tools typically collapse
diploid genotypes to hard calls, although zygosity state itself
determines phenotype in diploid pathogens such as *Candida albicans*.
mycoamr is an importable Python/R library that annotates called
variants without collapsing genotype: allele fractions traced to their
source field, beta-binomial zygosity posteriors, extended
dosage/subclonal states, a coverage-aware HMM posterior for loss of
heterozygosity, phase-aware compound heterozygosity, and the joint
per-variant probability that no wild-type copy remains, matched against
FungAMR records with full provenance. Calibration was measured on
synthetic truth grids, empirical fits, and orthogonal callers; the
serial-isolate buffering hypothesis was tested on a pre-registered
42-isolate cohort.
**Availability and Implementation:** Free under MIT at [PENDING: public
URL]; Python ≥3.10, R interface via reticulate; archived at [PENDING:
archive DOI]. Contact: [PENDING]
**Supplementary Information:** Supplementary tables and calibration
artifacts are deposited with the code repository.

## Introduction

Antimicrobial resistance in pathogenic fungi is rising, and interpretation
of resistance-associated variants now sits downstream of routine
whole-genome sequencing. The tooling landscape, as reviewed recently
(Gador-Whyte et al.), consists of pipelines, workflows and web portals in
heterogeneous formats, without a shared, importable annotation layer.
Three gaps recur. First, no importable package: existing tools cannot be
composed, unit-tested or audited as libraries. Second, diploidy is
handled badly — haploid-only calling, heterozygous variants dropped or
collapsed — although *C. albicans*, the commonest Candida pathogen, is
obligately diploid and carries a heterozygous SNP roughly every 267 bp.
Third, there is no modular, provenance-carrying annotation step that
preserves genotype, allele fraction, phase and LOH context end to end.

Zygosity is not a reporting detail; it is the signal. A heterozygous
ERG251 loss-of-function variant drives azole *tolerance* while homozygous
loss impairs biofilm, virulence and drug-free fitness (Scott et al.
2026). Loss of heterozygosity (LOH) unbuffers recessive resistance
alleles and is a documented route to acquired azole resistance in
serial clinical isolates (Ford et al. 2015; Vande Zande et al. 2024;
Després et al. 2025). A tool that collapses heterozygous to homozygous
can invert the biological meaning of such calls.

Our contribution is measurement, stated narrowly (see
`notes/prior-art-search.md` for the bounded search): to our knowledge no
study has resolved *per-variant* zygosity and cis/trans phase across
serial clinical isolates and tested those transitions against MIC
trajectories, including compound heterozygosity in which a wild-type
allele buffers a resistance allele. mycoamr computes exactly the
quantities that test requires, with calibrated uncertainties.

## Methods

### Library and annotation model
mycoamr starts where variant calling ends (alignment/calling are out of
scope) and stops before clinical interpretation. `annotate_vcf` reads a
text VCF/VCF.gz with a pure-Python parser (no BCF support), extracts
allele fractions only from measured per-sample sources (FORMAT/AD,
AO/RO, INFO/DP4, AF/VAF with DP; INFO/AF is treated as population
frequency unless explicitly allowed), selects species gene panels,
annotates codon substitutions, and matches records against FungAMR
(the only database adapter in v1; MARDy/CanDRes are explicitly deferred)
with signed-confidence provenance. Every result records versions,
parameters and input hashes sufficient to reproduce it.

### Probabilistic zygosity and LOH
For each variant, a beta-binomial posterior over AA/Aa/aa is computed
from retained read counts (homozygous states folded with a 1% error
rate; concentration 20; log-sum-exp normalisation). An extended model
adds dosage states (1/3, 2/3) and subclonal minor-allele states for
aneuploid or mixed loci. LOH is inferred with a two-state Poisson HMM
over 10 kb windows whose emissions are scaled by covered fraction, so
sequenced-zero windows are distinguished from unsequenced ones; the
report carries per-window posteriors and expected-false-bp accounting.
Buffering combines these: LOH enters as a genotype prior (residual-het
rate ε), phase enters as a probability, and the output is
`P(no wild-type copy) = P(aa) + P(Aa)·P(≥1 trans partner)`, summed per
isolate to an expected unbuffered count. Sites without measured counts
return missing, never a prior dressed as a measurement.

### Calibration design
Defaults were measured, not asserted (`examples/calibrate_zygosity_posterior.py`,
`examples/calibrate_buffering_priors.py`): synthetic grids under
well-specified and deliberately misspecified generating processes
scored by Brier score, log-loss, reliability tables and ECE against
threshold and binomial competitors; method-of-moments fits of
concentration/error from batch4 isolates; buffering prior sensitivity
over the plausible box; empirical trans fraction from read-backed
phased pairs.

### Validation sets
- **Orthogonal callers:** four retained-BAM isolates (batch4) called
  with bcftools (primary), FreeBayes genome-wide, GATK 4.6.2.0 and
  FreeBayes in panel intervals (5 isolates incl. SC5314), and
  DeepVariant `[PENDING: Kaggle kernel v6 result]`.
- **LOH atlas:** frozen disjoint kernel-A (discovery) / kernel-B
  (held-out) partitions, 45 studies each, seed 20261212, selected
  before B outputs were examined. Recurrence rule: windows assessable
  in ≥80% of bases in ≥3 studies with ≥2 LOH and ≥2 heterozygous
  observations. `[PENDING: final 90-run merge, held-out replication
  fraction, 10,000-permutation negative controls on partition A]`
  Interim (75 logged, 69 usable): 1,432 recurrent windows.
- **Ford cohort:** 42 isolates, 10 patients with serial isolates and
  MICs (Ford et al. 2015). Pre-registered primary endpoint:
  Δunbuffered (hard count) vs log2 MIC fold-change (Spearman,
  permutation p, bootstrap CI). Secondary endpoints BH-adjusted.
  Prediction 3: LOH enrichment at resistance loci vs matched null.
  Mixed-effects model `unbuffered ~ log2(MIC) + timepoint +
  (1 + timepoint | patient)` attempted with random slope, primary
  intercept model retained; patient-cluster bootstrap (1000×).
  Probabilistic buffering is a labelled, non-pre-registered
  sensitivity analysis (`ANALYSIS_PLAN.md` v1.2). A post hoc
  all-consecutive-pairs sensitivity (Δunbuffered vs Δlog2 MIC over
  adjacent isolates in MIC-rank order, patient-cluster bootstrap and
  within-patient permutation; `ANALYSIS_PLAN.md` 2026-12-15 addendum)
  uses the intermediate isolates the primary discards.
- **Scott cohort:** 101 isolates/55 patients (Scott et al. 2026). MIC
  is invariant (100/101 at MIC50 0.5 mg/L), so the tolerance (SMG)
  endpoint is analysed separately per the deposited protocol; bulk
  heterozygosity replication reproduces the published Chr1 correlation
  (Pearson r = −0.251 vs published −0.25), verifying transcription.
  Per-variant SMG analysis is `[PENDING: protocol execution]`.

## Results

### Calibration (Figure 1)
Zygosity posterior reliability tracks the diagonal on synthetic truth
(pooled ECE 0.006 well-specified and under empirical ref-bias;
≤0.039 under misspecification) and against the orthogonal caller's
genotype as proxy truth (ECE 0.006–0.008 per isolate; mid-confidence
overconfidence there reflects caller counting differences, stated in
the caption). Beta-binomial log-loss dominates the plain binomial
under overdispersion (0.21–0.25 vs 0.52–0.97). Buffering joint
reliability is within Brier ≤0.006 across true residual-het rates
0–0.20 at the 0.02 default; empirical residual-het density ratio
pools to 0.074 with negligible sensitivity on real panel variants;
the unresolved-trans prior is load-bearing for het–het pairs
(median |ΔP| = 0.5 at extremes) and caveated per estimate.

Alt text: Two reliability panels. Left: observed accuracy versus mean
predicted confidence for the zygosity posterior on synthetic data and
on real sites scored against another caller's genotype; both series
follow the perfect-calibration diagonal, with sparse synthetic
mid-confidence bins. Right: observed hom-alt frequency versus
predicted P(no wild-type copy) at synthetic LOH sites for four true
residual-het rates, all near the diagonal.

### Missed calls (Figure 2)
Across 407,247 measured sites in four isolates, 16,393 (4.0%) GT hard
calls disagree with the read-count posterior MAP; 24,589 het GT calls
carry max posterior < 0.9. Panel-gene analysis finds 450 heterozygous
variants with `P(no wild-type copy) ≥ 0.5` through a same-gene partner
— invisible unbuffered candidates. FUNGAR loci resolve by state:
ERG11 K143R is hom-alt with `P(no WT) ≈ 1.0` while ERG11 F126L is
buffered het (`≈0.0`) in the same resistant isolates; presence-only
tools report both identically. ERG251 variants are worked end to end
in the supplement (`data/validation/missed_calls_benchmark.md`).

Alt text: Two bar charts per isolate. Left: GT-versus-posterior
disagreement and uncertain het-call percentages. Right: counts of
invisible unbuffered candidates, highest in the susceptible
progenitor isolate.

### Orthogonal concordance
Genome-wide bcftools vs FreeBayes: 272,093 shared sites, 99.765%
weighted exact-genotype agreement, mean AF Spearman ρ = 0.945.
Panel-interval GATK/FreeBayes (5 isolates): exact agreement ≥99.8%
on shared sites (2 discordant genotypes in one isolate), AF
Spearman 0.88–1.00. `[PENDING: DeepVariant]`

### Ford cohort (Figure 3)
Primary endpoint (pre-registered hard count): ρ = 0.464,
permutation p = 0.180, 95% CI (−0.168, 0.887) at n = 10 series —
underpowered; reported as an effect size, not a null result.
Probabilistic sensitivity: ρ = 0.590, p = 0.078, CI (−0.119, 0.923).
Post hoc consecutive-pair sensitivity (27 intervals, 10 patients, 17
intermediate isolates): pooled ρ = 0.372, patient-cluster bootstrap
95% CI (−0.180, 0.677), within-patient permutation p = 0.282 — same
direction as the primary, but no stronger once within-patient
correlation is respected (only 4 patients contribute >1 interval to
the timing test), and interval timing is mixed (patient 1's rise
coincides with its MIC rise; patient 14's precedes it).
Secondary endpoints (BH): endpoint unbuffered vs log2 MIC ρ = 0.587
(adjusted p = 0.0012); het density ρ = −0.748 (adjusted p = 0.033).
Prediction 3: 19/47 resistance loci in LOH vs 10.36 expected
(ratio 1.84, permutation p = 0.0007). Mixed model (all 37 isolates
with MICs, intermediates included): log2(MIC)
coefficient 0.120 (model 95% CI 0.063–0.178; patient-cluster
bootstrap CI 0.014–0.195); random-slope fit did not improve on the
intercept model (loglik −25.76 vs −24.98) and is reported as such.
Patient 42 (MIC 256→256) shows no unbuffered change, as predicted;
patient 9 (1024-fold MIC rise) acquired an unbuffered ERG11 mutation.

Alt text: Scatter of log2 MIC fold-change against change in
unbuffered count for ten patients. Hard-count and expected-probabilistic
deltas agree closely; the no-change control patient sits at the origin,
while the 1024-fold-rise patient sits at the far right.

### LOH atlas
`[PENDING: final 90-run numbers — merge, held-out replication,
negative controls]`

## Discussion

mycoamr's contribution is a measurement instrument, not a new
algorithm or database: calibrated genotype/LOH posteriors joined into
`P(no wild-type copy)`, inside an importable, provenance-carrying
library with primary R parity. The validation programme is the
manuscript's second half — calibration before claims, locked
held-out replication for the atlas, pre-registered endpoints for the
cohort.

Limitations are stated as scope decisions, not discovered by
reviewers: no BCF input; FungAMR adapter only; no chromosome-level
aneuploidy/CNV inference (per-site dosage only); tolerance not
modelled (Scott SMG endpoint handled separately, per-variant analysis
pending); promoter/non-coding variants recognised but not
interpreted; phase limited to fragment length; LOH vs coverage-gap
ambiguity without a coverage track; cohort n = 10 series is
underpowered for the primary endpoint. GATK/FreeBayes concordance is
caller agreement, not accuracy against truth; the labelled truth
subset is four locus–isolate combinations.

## Acknowledgements / Funding / Competing interests
[PENDING: author to complete]

## References
- Ford CG et al. (2015) *eLife* — LOH and acquired fluconazole resistance in serial *C. albicans* isolates. doi:10.7554/eLife.00662
- Scott et al. (2026) *Microbial Genomics* 12(2) — serial bloodstream isolates, LOH/aneuploidy, ERG251 tolerance. doi:10.1099/mgen.0.001659
- Vande Zande P et al. (2024) *PLoS Pathogens* — stepwise CNV then KSR1 LOH. doi:10.1371/journal.ppat.1012497
- Després PC et al. (2025) *Genetics* — allele-specific CRISPR induction of LOH. doi:10.1093/genetics/iyaf154
- Gador-Whyte et al. (2026) *Microbial Genomics* 12(5):001710 — fungal AMR databases/tools review.
- FUNGAR (2026) *BMC Bioinformatics*. doi:10.1186/s12859-026-06636-4

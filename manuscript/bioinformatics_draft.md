# mycoamr: ploidy-aware probabilistic annotation of fungal antimicrobial-resistance variants

**Article type:** Original Paper (recommended; Application Note is the
fallback if length must be cut to ~2,600 words / 1 figure).
**Status:** complete except `[PENDING]` items. Each is annotated with what
unblocks it. Closed since the previous draft: the DeepVariant smoke kernel
completed for one isolate and is scored in Results (the four-isolate batch
still requires a re-run); the pre-registered McTaggart v1.6 series have been
called and run through the combined 12-series cohort (Results). Still
gated on: availability/author items (repository public, archive DOI,
contact email), the four-isolate DeepVariant batch (re-pushed and
RUNNING at the 2026-12-16 check), the Scott per-variant SMG protocol
execution (scott-call-2/3 COMPLETE integrated, scott-call-1 RUNNING), and the
matched-substitution calling kernel (RUNNING). The LOH atlas's highest-LOH windows
were mappability artefacts and are withheld under a disclosed post-hoc QC
cut (see Results); the atlas is presented descriptively, not as a finding.
Do not submit until the `[PENDING]` items are filled and the release
checklist (`docs/RELEASE_CHECKLIST.md`) is executed at the author's
direction.

Author: Harshini Suresha, King's College London (harshinisuresha7@gmail.com)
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
synthetic truth grids, empirical fits, and orthogonal callers (bcftools,
FreeBayes, GATK and a completed DeepVariant smoke isolate). On synthetic
truth, the derived state presence-only tools cannot represent — whether
any wild-type copy remains — is scored at chance by presence (accuracy
~0.50 on carried Aa/aa sites), incompletely by hard genotype thresholds
(sensitivity 0.83–0.91 for homozygous-alt at depth ≥30), and at
0.98–1.00 by the posterior, including phase-resolved trans pairs that
hard calls score as buffered. As applications, a pre-registered
serial-isolate cohort (Ford 2015 plus the independently registered
McTaggart 2020 series, 12 series) and a 90-run LOH atlas are reported
with their uncertainty, including a null combined primary endpoint.
**Availability and Implementation:** Free under MIT at [PENDING: public URL — blocked by
project decision: the repository stays private until every open item is
resolved. Not an oversight]; Python >= 3.10, with an R interface via reticulate (annotation, call table and panel/threshold helpers), parity-tested in CI; archived at doi:10.5281/zenodo.25265236 — blocked by the same decision; no DOI is minted
while the repository is private]. Contact: harshinisuresha7@gmail.com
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
`notes/prior-art-search.md` for the bounded search, which is not a
systematic review and supports no priority claim): within the tools and
studies examined there, no compared tool's retained outputs report
*per-variant* calibrated zygosity posteriors joined with LOH posterior
and phase into P(no wild-type copy). mycoamr computes exactly those
quantities, with calibrated uncertainties, and we measure both the
information hard-call and presence-only representations lose (Results:
derived-state comparative benchmark) and what the quantities show in
pre-registered serial-isolate cohorts — including where they do not
support the buffering association.

## Methods

### Library and annotation model
mycoamr starts where variant calling ends (alignment/calling are out of
scope) and stops before clinical interpretation. `annotate_vcf` reads a
text VCF/VCF.gz with a pure-Python parser (BCF via optional pysam extra), extracts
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
  DeepVariant on one completed smoke isolate (SRR1544616, PASS sites;
  the four-isolate batch kernel was re-pushed and was RUNNING at the
  2026-12-16 check `[PENDING: four-isolate DeepVariant batch]`).
  DeepVariant concordance
  is scored PASS-only: its VCF also carries RefCall/NoCall rows whose
  AD fields would otherwise be read as hom-ref sites.
- **LOH atlas:** frozen disjoint kernel-A (discovery) / kernel-B
  (held-out) partitions, 45 studies each, seed 20261212, selected
  before B outputs were examined. Recurrence rule: windows assessable
  in ≥80% of bases in ≥3 studies with ≥2 LOH and ≥2 heterozygous
  observations. Final (90 logged, 81 usable at ≥90% coverage; partition
  A 42/45, partition B 39/45, 3+6 excluded): 115,103 merged window rows;
  1,432 recurrent windows (n_runs ≥5), median LOH rate 3.8%, 2 windows
  ≥90% LOH (NC_032096.1:2220000-2230000 at 94%, 76/81;
  NC_032096.1:2080000-2090000 at 90%), and 21 recurrent windows
  overlapping panel genes — all descriptive.
- **Ford cohort:** 42 isolates, 10 patients with serial isolates and
  MICs (Ford et al. 2015). Pre-registered primary endpoint:
  Δunbuffered (hard count) vs log2 MIC fold-change (Spearman,
  permutation p, bootstrap CI). Secondary endpoints BH-adjusted.
  Prediction 3: LOH enrichment at resistance loci vs matched null.
  Mixed-effects model `unbuffered ~ log2(MIC) + timepoint +
  (1 + timepoint | patient)` attempted with random slope, primary
  intercept model retained; patient-cluster bootstrap (1000×).
  Probabilistic buffering is a labelled, non-pre-registered
  sensitivity analysis (`ANALYSIS_PLAN.md` v1.2, v1.3). A post hoc
  all-consecutive-pairs sensitivity (Δunbuffered vs Δlog2 MIC over
  adjacent isolates in MIC-rank order, patient-cluster bootstrap and
  within-patient permutation; `ANALYSIS_PLAN.md` 2026-12-15 addendum)
  uses the intermediate isolates the primary discards.
- **McTaggart cohort (v1.6):** two serial series (PA0188, PA2062;
  fluconazole MIC 0.5→≥256 and 2→≥256 µg/mL, endpoints entered as 256
  under a censoring rule registered before calling, which biases the
  fold-change toward the null) were registered in `ANALYSIS_PLAN.md`
  v1.6 on 2026-12-15 before either run was downloaded, then called and
  combined with Ford into a 12-series manifest
  (`data/combined_cohort.tsv`; the Ford manifest is unchanged so the
  Ford-only primary stays reproducible). The plan states in advance that
  12 series remain underpowered (~32% power at the Ford effect size) and
  that the primary is expected to remain null.
- **Derived-state comparative benchmark:** synthetic Aa/aa sites and
  het–het cis/trans pairs of known truth scored for presence-only,
  hard-threshold, posterior-MAP and `P(no wild-type copy)` classifiers
  (`mycoamr.benchmark.comparative`); FUNGAR expansion loci resolved by
  zygosity state; DeepVariant smoke concordance; truth-set ablation
  (`examples/comparative_benchmark.py`).
- **Scott cohort:** 101 isolates/55 patients (Scott et al. 2026). MIC
  is invariant (100/101 at MIC50 0.5 mg/L), so the tolerance (SMG)
  endpoint is analysed separately per the deposited protocol; bulk
  heterozygosity replication reproduces the published Chr1 correlation
  (Pearson r = −0.251 vs published −0.25), verifying transcription.
  Per-variant SMG analysis is `[PENDING: protocol execution — requires the
Scott VCFs; scott-call-2 and scott-call-3 COMPLETE and integrated (23/101 VCFs,
11/17 protocol serial cases usable in an interim run); scott-call-1 RUNNING
at the 2026-12-16 check]`.

**Mappability withholding.** The merge counted a window as LOH in a run
whenever that run carried no heterozygous call there, which in a repeat array
means no run carries one and the window scores a near-100% LOH rate while
measuring nothing. All 11 recurrent windows at >= 70% LOH, and both at
>= 90%, sat on NC_032096.1 between 1.90 and 2.23 Mb, the ChrR rDNA arm; the
>= 90% coverage rule cannot exclude them, because reads pile up in a repeat
array so depth is adequate while mappability is not. Windows whose
heterozygosity is depleted even in the runs that retained some
(< 0.5 het/kb among those runs) are therefore withheld: 27 of 1,432, every
one on NC_032096.1, taking windows at >= 70% LOH from 11 to 0 with a highest
retained rate of 65%. All 21 panel-gene windows are retained, so the
resistance-locus prediction is unaffected. The threshold is an empirical
post-hoc QC cut, not pre-registered (see Deviations); withheld windows are
reported in `atlas_mappability_suspect_windows.tsv` rather than dropped.

## Results

### Calibration (Figure 1)
Zygosity posterior reliability tracks the diagonal on synthetic truth
(pooled ECE 0.006 well-specified and under empirical ref-bias;
≤0.039 under misspecification) and against an orthogonal caller's
genotype used as a reference caller (ECE 0.006–0.008 per isolate;
mid-confidence overconfidence there reflects caller counting
differences, stated in the caption). That second series measures
agreement between callers, not accuracy against ground truth, and
is labelled as such wherever it appears. Beta-binomial log-loss dominates the plain binomial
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
tools report both identically. Because no compared tool emits the same
quantities, we benchmark the *derived state* each representation can
express — is any wild-type copy left? — rather than scoring tools on
outputs they do not produce. The FUNGAR check remains descriptive locus
concordance only (39 of 43 FUNGAR loci shared across 8 isolates; labelled
subset n = 4, both tools 2 TP / 0 FP / 0 FN / 2 TN, with no accuracy claim
drawn from it; ChroQueTas requires an assembled genome/proteome and is
input-incompatible with short-read VCFs, documented in
`notes/chroqueta-scope.md`; the assembly-level minimum protocol there is
implemented as a queued Kaggle kernel [PENDING: ChroQueTas assembly
comparison]), and on synthetic truth of known genotype
the derived-state scoring is unambiguous
(`data/validation/comparative_benchmark.md`): on variant-carrying
Aa/aa sites, presence-only accuracy is 0.48–0.52 at every depth (it
asserts every carried variant, Aa specificity 0); hard-threshold
calling misses 9–17% of true hom-alt sites at depth ≥30 (sensitivity
0.83–0.91, the ambiguous AF band); posterior MAP and
`P(no wild-type copy)` score 0.98–1.00 under the well-specified process
and 0.96–0.98 overdispersed. For het–het pairs at depth 60, phase is
decisive: against trans truth, hard-threshold and single-site posterior
accuracy are 0.000 and 0.001 (both sites read het, hence "buffered")
while phase-resolved `P(no wild-type copy)` scores 0.992; against cis
truth presence-only scores 0.000. With phase unresolved and truth mixed
50/50, every classifier scores ~0.50 — the prior ceiling, reported as
such rather than as a capability. On the real FUNGAR expansion loci,
mycoamr resolves the 9 resistance-matched shared calls into 4
heterozygous (wild-type copy retained, absent a trans partner) and 5
homozygous-alt — states a presence list reports identically. ERG251
variants are worked end to end in the supplement
(`data/validation/missed_calls_benchmark.md`).

Alt text: Two bar charts per isolate. Left: GT-versus-posterior
disagreement and uncertain het-call percentages. Right: counts of
invisible unbuffered candidates, highest in the susceptible
progenitor isolate.

### Orthogonal concordance
Genome-wide bcftools vs FreeBayes: 272,093 shared sites, 99.765%
weighted exact-genotype agreement, mean AF Spearman ρ = 0.945.
Panel-interval GATK/FreeBayes (5 isolates): exact agreement ≥99.8%
on shared sites (2 discordant genotypes in one isolate), AF
Spearman 0.88–1.00. Agreement is computed on shared sites only;
caller-only sites are neither agreement nor error. These are
caller-concordance figures, not accuracy against truth: neither
caller is a reference standard, so no precision or recall is
derived from them. DeepVariant (one completed smoke isolate,
SRR1544616, PASS sites only): 19,384 shared sites, GT exact agreement
93.0% — the discordance is almost entirely bcftools-het sites
DeepVariant calls hom-alt (1,330) — while the DeepVariant read-count
posterior's MAP matches the bcftools GT at 99.1% with ECE 0.006,
consistent with the FreeBayes calibration above
(`data/validation/comparative_benchmark.md` §C). `[PENDING:
four-isolate DeepVariant batch — re-pushed kernel RUNNING at the
2026-12-16 check; the smoke isolate does not complete this panel]`

### Zygosity at a single locus

Coste et al. 2007 group C provides a within-locus control: three isolates
from one patient series that all carry *ERG11* S405F at
NC_032093.1:148488, differing only in zygosity.

| strain | genotype | allele depths | allele fraction | fluconazole MIC |
|---|---|---|---:|---:|
| DSY2321 | 0/1 | 38 ref, 42 alt | 0.52 | 0.25 |
| DSY2322 | 1/1 | 2 ref, 88 alt | 0.98 | 16 |
| DSY2323 | 1/1 | 0 ref, 114 alt | 1.00 | 32 |

The substitution, the locus and the genetic background are held constant,
so neither variant burden nor strain background can account for the 64- to
128-fold MIC difference; only the surviving wild-type copy differs.
DSY2323 was annotated `homozygous_by_loh`, naming the mechanism, and
DSY2321 carried `conflicting_evidence` and `heterozygous_evidence_gap`. A
hard-call annotator reports S405F present in all three and is therefore
wrong about the phenotype in one; this is the information loss quantified
in aggregate in Figure 2, shown at a single locus with a measured MIC
attached.

Three isolates illustrate the mechanism rather than measure its
frequency, and group C was not used to fit any threshold. Group B could not
contribute: the isolate deposited as DSY289 is reference at 148488 and
carries *ERG11* G464S, G450E, G129A and D116E, which is inconsistent with
the homozygous S405F and Y132H reported for DSY289 in 2007, so the material
sequenced under that name is not the isolate described and its labels are
excluded as unverifiable rather than scored.

### Ford cohort (Figure 3)
Primary endpoint (pre-registered hard count): ρ = 0.464,
permutation p = 0.180, 95% CI (−0.168, 0.887) at n = 10 series —
underpowered; reported as an effect size, not a null result. Design
sensitivity at n = 10 gives a critical |ρ| of 0.645 and reaches 80%
power only at a mean sample ρ ≈ 0.75 (Gaussian-copula simulation;
`data/validation/cohort_power_sensitivity.md`), so the observed
effect lies below the detectable range and the interval, not the
p-value, is the result.
Probabilistic sensitivity (v1.3 measured het-step trans model):
ρ = 0.596, p = 0.076, CI (0.006, 0.924).
Post hoc consecutive-pair sensitivity (27 intervals, 10 patients, 17
intermediate isolates): pooled ρ = 0.372, patient-cluster bootstrap
95% CI (−0.180, 0.677), within-patient permutation p = 0.282 — same
direction as the primary, but no stronger once within-patient
correlation is respected (only 4 patients contribute >1 interval to
the timing test), and interval timing is mixed (patient 1's rise
coincides with its MIC rise; patient 14's precedes it).
Combined v1.6 primary (Ford + the two pre-registered McTaggart series,
n = 12, `data/validation/cohort_combined_v16.md`): **ρ = 0.053,
permutation p = 0.873, 95% CI (−0.570, 0.688)** — the independent series
do not support the hard-count association. PA0188 rose 512-fold in MIC
with Δunbuffered −1 (Δexpected +0.102; the published endpoint isolate
carries no nonsynonymous azole-gene mutation, so its resistance enters
through a route this panel does not count) and PA2062 rose 128-fold
with Δunbuffered 0 (Δexpected +0.001). Both McTaggart endpoints fall
below the 95% coverage rule for genome-wide LOH (0.941, 0.896/0.905), so
their LOH totals are excluded while locus-level calls, which need no
genome-wide coverage, are retained; excluding the low-coverage series
reproduces the Ford-only primary exactly (ρ = 0.464). The probabilistic
sensitivity on the combined cohort is ρ = 0.466, p = 0.129. As the
pre-registration stated in advance (~32% power at n = 12), this
combined null is reported as the estimate it is — an interval spanning
no effect to a strong one — and it falsifies any claim that the
hard-count thesis has been validated, rather than rescuing it. A post hoc locus-level look at the two McTaggart series
(`data/validation/mctaggart_mechanistic.md`) shows why: PA2062's endpoint
acquired homozygous *ERG3* A255T (AF 1.0, P(no WT) = 1.0) absent from the
baseline called VCF, but with no FungAMR record --- the Ford acquisition
route at a locus a database-matched count cannot see; PA0188's matched
set is unchanged (baseline already homozygous *ERG11* E266D at MIC 0.5),
consistent with its published absence of a nonsynonymous azole-gene
mutation. The combined null therefore bounds the *endpoint definition*
as much as the biology.
Secondary endpoints (Ford-only unless stated; BH): endpoint unbuffered vs log2 MIC ρ = 0.587
(adjusted p = 0.0012); het density ρ = −0.748 (adjusted p = 0.033).
Because unbuffered variants are a subset of the matched resistance
variants, that secondary endpoint admits the reading that it detects
variant burden rather than zygosity; holding the matched count fixed,
the partial correlation is ρ = 0.474 (Freedman-Lane permutation
p = 0.0043, n = 37), against ρ = 0.394 for the matched count itself.
This sensitivity was added after the results were known and is recorded
as such in the deviations (ANALYSIS_PLAN.md v1.4); it is not in the BH
family and does not alter the null primary.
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
The merged atlas comprises 90 logged runs, 81 usable at ≥90% genome
coverage (partition A 42/45, partition B 39/45; 3 and 6 excluded,
respectively), with 115,103 merged window rows. Descriptively, 1,432
recurrent windows (n_runs ≥5) had a median LOH rate of 3.8%; 2 windows
reached ≥90% LOH (NC_032096.1:2220000-2230000 at 94%, 76/81;
NC_032096.1:2080000-2090000 at 90%), and 21 recurrent windows overlapped
panel genes. In the frozen A/B analysis
(`data/validation/atlas_holdout_ab.md`), 590 of 814 discovery candidates
(72.5%) met the same polymorphic-window rule in held-out partition B.
This is held-out replication within the sampled public cohort, not
external population-level validation, and the protocol, although locked
before kernel B results were inspected, was not prospectively
preregistered. Negative controls on partition A
(`data/validation/atlas_negative_controls_A.md`; frozen primary,
1,000 permutations, B=1,000) gave a recurrence label-permutation
two-sided p = 0.002, rejecting exchangeability in the concentration
direction (814 observed polymorphic windows vs null mean 1367.0;
lower tail, spatial concentration); the B=10,000 sensitivity on
partition A (`data/validation/atlas_negative_controls_A10k.md`)
gave p = 0.0002 (814 vs null mean 1366.9), with the same conclusion.
Resistance-panel window enrichment was not supported in either run
(B=1,000 one-sided p = 0.52, B=10,000 p = 0.54; Holm 1.0 both), so
panel overlap is descriptive overlap only. A post hoc descriptive
re-run on the full merged atlas (81 usable runs, partitions A+B;
`data/validation/atlas_negative_controls_full.md` /
`atlas_negative_controls_full10k.md`) gave the same pattern:
998 observed polymorphic windows vs null mean 1430.9, two-sided
p = 0.002 at B=1,000 and p = 0.0002 at B=10,000 (lower tail), and
panel enrichment again unsupported (one-sided p = 0.61 at B=1,000,
p = 0.61 at B=10,000; Holm 1.0 both). Because partition B was
already used in the frozen held-out analysis, the full-atlas run
is descriptive only and does not replace the partition-A primary
or the held-out replication. Two B = 10,000 sensitivity analyses on
partition A
(`data/validation/atlas_negative_controls_A10k_stratified_gc_matched.md`)
address the remaining confounds. Stratifying runs by genome-coverage
quartile (11/11/10/10 runs) left the concentration signal in place
within quartiles, with per-quartile panel LOH-rate differences
descriptive only. Matching on GC fraction, gene density (GFF gene
count per window) and a unique-20-mer mappability proxy — tercile
strata for the label permutation, quartile donor tiers with exact
window length for panel enrichment (18 of 19 panel windows matched
on all covariates, 1 on GC/gene density) — gave a covariate-matched
null mean of 1254.6 polymorphic windows (observed 814; two-sided
p = 0.0002, lower tail) and panel enrichment remained unsupported
(one-sided p = 0.67, Holm 1.0), with panel and non-panel recurrent
windows near-identical in mean GC (0.329 vs 0.335), gene count (5.1
vs 5.0) and singleton-k-mer fraction (0.976 vs 0.975). A spatial
block permutation (contiguous blocks of 5 windows, ~50 kb, shuffled
within run and chromosome) likewise gave a null mean of 1222.4
(p = 0.0002). Windows are still not independent beyond one block,
the mappability covariate is a sequence proxy rather than aligner
mappability, and local coverage correlation remains uncontrolled.

## Discussion

mycoamr's contribution is a measurement instrument, not a new
algorithm or database: calibrated genotype/LOH posteriors joined into
`P(no wild-type copy)`, inside an importable, provenance-carrying
library with primary R parity. The manuscript's evidence is ordered
accordingly — calibration before claims, a derived-state comparative
benchmark showing what presence-only and hard-call representations lose
on known truth and on shared real loci, locked held-out replication for
the atlas, and pre-registered cohort endpoints reported whichever way
they fall (the combined 12-series primary is null; see Results). The
cohort and atlas are applications that demonstrate and bound the
instrument; they are not presented as validation of the buffering
thesis, which the combined data do not support in its hard-count form.

Limitations are stated as scope decisions, not discovered by
reviewers: BCF only via optional pysam extra; FungAMR adapter only; no chromosome-level
aneuploidy/CNV inference (per-site dosage only); tolerance not
modelled (Scott SMG endpoint handled separately, per-variant analysis
pending); promoter/non-coding variants recognised but not
interpreted; phase limited to fragment length; LOH vs coverage-gap
ambiguity without a coverage track; cohort n = 10 series is
underpowered for the primary endpoint (80% power only at a mean
sample ρ ≈ 0.75 by design sensitivity), and the combined n = 12
analysis including McTaggart (whose endpoints fall below the 95%
coverage rule for genome-wide LOH totals) is null as pre-registered
expectation allowed. Scott et al. do not rescue
that endpoint: MIC is invariant there (100/101 at MIC50 0.5 mg/L),
so Scott is a separate tolerance (SMG) replication whose
per-variant execution is still pending (bulk replication verifies
transcription only). There is likewise no direct head-to-head
benchmark against an existing tool *on zygosity, phase or LOH*,
because the compared tools do not emit those quantities (FUNGAR:
mutation presence, descriptive concordance only; ChroQueTas:
assembled genome/proteome input). The comparison is therefore run
on the derived state each representation can express — whether any
wild-type copy remains — against synthetic truth (presence-only at
chance, hard-threshold insensitive to a fifth of hom-alt sites and
blind to trans pairs, posterior/`P(no wild-type copy)` at
0.96–1.00 with phase resolved and at the prior ceiling without it)
and on real shared loci (Results; `mycoamr.benchmark.comparative`).
Synthetic-truth calibration (Figure 1) and the missed-calls hard-call
benchmark (Figure 2) remain the accuracy and information-loss
benchmarks, respectively. GATK/FreeBayes concordance is
caller agreement on shared sites, not accuracy against truth, and
no accuracy figure is derived from it. The labelled variant truth
subset is 18 evaluable locus–isolate combinations (11 TP / 1 FP / 2 FN /
4 TN; precision 0.917, Wilson 95% CI 0.65–0.99 on n=12; recall 0.846, CI
0.58–0.96 on n=13; F1 0.880). Both FNs are the DSY289 labels whose deposit
does not match the 2007 description, and the FP is DSY2321, which does
carry S405F heterozygously and is phenotypically susceptible. An internal
ablation asserting any drug-matched resistance record while ignoring
conflicting evidence scores precision 0.833, recall 0.833, F1 0.833 on the
same calls. The two approaches differ on **two labels in total**, both
*ERG11* V437I under fluconazole, where FungAMR carries records in both
directions for that drug; with n=2 no accuracy comparison between them is
meaningful, and the figures are given so the reader can see that rather
than to claim a margin. Those two labels differ in zygosity — homozygous by
LOH in the resistant isolate, heterozygous in the susceptible one — and the
same-drug conflict is resolved on that basis, which is the only point at
which zygosity enters the truth-set verdict. The mechanism follows the
paper's thesis rather than being fitted, but the gain it produces here
rested on two labels when it was written. DSY348, called afterwards, is a
third: it carries homozygous *ERG11* S405F with conflicting fluconazole
records, the rule fires, and it scores a true positive where the previous
behaviour would have returned a false negative and left the method level
with the ablation at F1 0.833. That is prospective rather than fitted,
since the isolate had not been called when the rule was written, but three
labels is still not a validated improvement; the 26 isolates registered
under v1.5 are what would test it. One published label
remains pending a VCF (Scott *ERG251* W145\*). Intervals on
single-digit denominators remain wide and are reported with their counts.

## Acknowledgements / Funding / Competing interests
[PENDING: author to complete — author details and statements, not
analysis]

## References
- Ford CG et al. (2015) *eLife* — LOH and acquired fluconazole resistance in serial *C. albicans* isolates. doi:10.7554/eLife.00662
- Scott et al. (2026) *Microbial Genomics* 12(2) — serial bloodstream isolates, LOH/aneuploidy, ERG251 tolerance. doi:10.1099/mgen.0.001659
- Vande Zande P et al. (2024) *PLoS Pathogens* — stepwise CNV then KSR1 LOH. doi:10.1371/journal.ppat.1012497
- Després PC et al. (2025) *Genetics* — allele-specific CRISPR induction of LOH. doi:10.1093/genetics/iyaf154
- Gador-Whyte et al. (2026) *Microbial Genomics* 12(5):001710 — fungal AMR databases/tools review.
- FUNGAR (2026) *BMC Bioinformatics*. doi:10.1186/s12859-026-06636-4

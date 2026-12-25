# mycoamr: ploidy-aware probabilistic annotation of fungal antimicrobial-resistance variants

**Article type:** Original Paper.
**Status:** complete; no pending items. The concept DOI
10.5281/zenodo.25265235 resolves to the latest archived version; the
currently archived one is doi:10.5281/zenodo.25265236 (v0.1.0 of 16
December 2026), which predates this analysis by 27 commits, one of them a
defect that inverted the phase quantity this work measures, so it is cited
for permanence only and disclaimed as a reproduction target
(Availability). The repository is public and the submitted commit is tag
v1.0.0. Atlas expansion C/D/E, the
matched-substitution endpoint, the Scott full-cohort wave and the
ChroQueTas assembly protocol are complete and reported with their limits
in Results. The LOH atlas's highest-LOH windows were mappability
artefacts and are withheld under a disclosed post-hoc QC cut (Results);
the atlas is presented descriptively, not as a finding.

Authors: Harshini Suresha (King's College London,
harshinisuresha7@gmail.com), Kavitha S H and Sunil K C (PES University,
RR Campus)
Running title: mycoamr

## Abstract

**Background:** Zygosity determines whether a resistance mutation can act in
*Candida albicans*, an obligately heterozygous diploid: a variant that leaves a
surviving wild-type copy is buffered by it. **A wild-type copy remains in 14.6%
of canonical resistance calls, so presence-based annotation reports resistance
where a buffering copy is still present** -- a descriptive, post-hoc measurement
rather than a registered endpoint, and labelled as such throughout. No reference
resource records the quantity. FungAMR has 30 columns and none for zygosity, allele fraction or copy
number, while 68.7% of its 35,792 records concern diploid species, and a
1,153-isolate survey (Jay *et al.* 2026, preprint) describes common Erg11 and
Fks1 substitutions as predominantly homozygous but sets zygosity aside in its
predictive models.

**Results:** We measure the per-variant probability that no wild-type copy
remains, and report five findings. (i) **A wild-type copy is common where
presence-based annotation reports none** (descriptive and post hoc; not a
registered endpoint, and recorded as a deviation): it remains in 14.6% of canonical
resistance calls, and the rate rises with the literature's own confidence --
6.5%, 19.6%, 55.1% and 53.0% across evidence-strength strata (Spearman
rho = 0.301, isolate-cluster bootstrap 95% CI 0.195-0.404, isolate-level
permutation p = 0.0002). Part of that gradient reflects which isolates each
class was discovered in, which we state rather than remove. (ii) **Loss of
heterozygosity is spatially concentrated and telomere-proximal.** In a frozen
90-run held-out atlas the same LOH observations occupy 787 distinct windows
against a permutation null median of 1,309 -- fewer windows than chance, which
is the signature of concentration -- and the result replicates held-out and
survives removal of an unmappable rDNA arm we identify and quantify ourselves
(1.9% of windows carrying 11.6% of observations). A pre-registered test of the
same pattern in *C. tropicalis* **did not confirm it** (burden +0.044, Holm
p = 1.0), and no cross-species claim is made. (iii) **The adjacent-site trans
prior is strain-dependent by 6.4-fold**, 0.042 in SC5314-like backgrounds
against 0.272 in a divergent clinical isolate, so a fixed phasing prior
misstates compound heterozygosity by that factor; the library exposes the
measurement as a command rather than shipping our value as a constant.
(iv) **No improvement in fluconazole MIC prediction over counting was
detected**, in three pre-registered tests that all returned null
(Freedman-Lane p = 0.419, 0.102 and 0.236), including one whose cohort was
assembled specifically to maximise the identifying variation. None of these
is a claim that the increment is zero: no arm's interval excludes an effect
of one two-fold dilution step, so the data rule nothing out, and design
sensitivity puts the registered cohort's detectable increment at 3.5 times
the one observed. All three fail
upstream of the model -- two cohorts carry almost no zygosity variation at
resistance sites, and the third's variation sits in *ERG11* polymorphisms --
so these are nulls about available cohorts, not evidence that a surviving
wild-type copy is phenotypically inert. A fourth registered test, on a
48-isolate surveillance cohort assembled for this purpose, returned **NOT
EVALUABLE rather than null**: its registered floor of five heterozygous calls
was missed by one, with 36 of 48 isolates carrying zero reference reads at
87-155x depth, and neither threshold was moved after the fact.
(v) **A protein language model measures substitution severity for *ERG11***.
Against FungAMR's continuous deep-mutational-scanning selection coefficients
(3,819 substitutions, six azoles), ESM-2 650M masked-marginal scores reach
within-position Spearman rho +0.356 to +0.397 and exceed a leave-one-out
residue-identity baseline in six of six drugs, where the registration required
four; a shuffled control gives +0.0005. Within-position rho exceeds the raw
correlation in every drug, so position masked rather than inflated the signal.
Two faults in our own baseline, both favouring the model, were found and
corrected before reporting.

**Method and validation:** The quantity is computed by mycoamr, an importable
Python/R library that annotates called variants without collapsing genotype,
combining beta-binomial zygosity posteriors, extended dosage-fraction states, a
coverage-aware HMM for LOH, phase-aware compound heterozygosity and the joint
per-variant probability that no wild-type copy remains, matched against FungAMR
with full provenance. On synthetic truth, presence-only representations score at
chance (~0.50) on whether any wild-type copy remains at carried Aa/aa sites,
hard thresholds miss 9-17% of hom-alt sites at depth >=30, and the posterior
scores 0.98-1.00, including phase-resolved trans pairs that hard calls score as
buffered. Calibration is measured on synthetic grids, empirical fits and
orthogonal callers (ECE 0.006, well-specified).

**Conclusions:** Four of the five findings above are positive measurements and
the fifth is a bounded null, which together place this work as an
annotation-correctness result rather than a phenotype-prediction one: the probability that no wild-type copy remains
is measurable, calibrated and frequently at odds with presence-based calling,
and the cohorts needed to test whether it improves MIC prediction do not yet
exist. We give that last point a mechanism rather than leaving it as a
complaint. Retained heterozygosity and varying resistance phenotype are
**anticorrelated** across the public archive -- a 48-isolate resistance cohort
spans ten MIC dilutions with 36 of 48 isolates homozygous at the target, while a
101-isolate unselected bloodstream survey retains heterozygosity throughout and
places 100 of 101 isolates at one MIC -- because an isolate enters a resistance
study for being resistant, by which point loss of heterozygosity has usually
completed, and enters a surveillance study regardless of phenotype, by which
point it is almost always susceptible. The buffered state this instrument
measures is the state public sequencing structurally under-samples, which makes
the required cohort a collection protocol rather than a database query. Every **registered** endpoint above was specified before it was run,
and the registrations, their decision rules and the nulls they returned are
reported in full. Findings (i) and (ii)'s concentration analyses are explicitly
descriptive and post hoc, are excluded from every multiplicity family, and are
recorded as deviations rather than presented as confirmatory; the paper marks
each occurrence rather than relying on this sentence.

**Availability and Implementation:** MIT; Python >=3.10 with a parity-tested R
interface (reticulate). Contact: harshinisuresha7@gmail.com

**Supplementary Information:** Supplementary tables are deposited with the code
repository.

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

The loss is not confined to tool defaults; it happens in published
analyses that had the information in hand. Bergin et al. (2024) sequenced
42 clinical *C. parapsilosis* isolates and recorded zygosity carefully in
their Table 1, whose footnote states that "Homozygous variants are shown
in bold", and whose text reports that "The Y132F substitution is
heterozygous in CDC317 and Cp4 and homozygous in the other 12". The
association analysis nonetheless treated heterozygous and homozygous
variants alike as present (Bergin et al. 2023, the preprint's GWAS
methods; in the published version the GWAS moved to supplementary
material), and it returned "a potential, though not statistically
significant, association between fluconazole resistance and CDR1B". The
authors attribute the outcome to power, "further compounded in our study
by the presence of groups of highly related strains from persistent
clinical lineages, which reduces the effective sample size". We draw no
inference about what a zygosity-aware analysis of that cohort would have
found - its contrast at the driving locus is two heterozygous isolates
against twelve homozygous, which settles nothing either way, and the two
heterozygotes bracket rather than undercut the homozygous MIC range. The
point is narrower and is about practice: zygosity was measured, tabulated
and then discarded at the step where it would have had to act.

The same thing happens at a scale that makes the omission harder to put down
to oversight. Gong et al. (2023) assembled 370 *C. albicans* isolates from
the CHIF-NET surveillance network with CLSI broth-microdilution MICs for nine
antifungals, analysed beside 181 published genomes. Their
loss-of-heterozygosity analysis required zygosity at every site: the filtered
matrix "included 741,793 sites across 551 isolates", and the genetic state of
each locus in each sample was coded to distinguish loci "homozygous for the
haploid reference (−1), heterozygous SNPs (0), and homozygous SNPs for the
nonreference state (1)". Heterozygous counts were then aggregated into
"consecutive 10 kb windows", giving the genome-wide picture from which the
authors identify clade-defining LOH tracts. Their Supplementary Table S1
reports, for all 370 isolates, the amino acid substitutions observed in twelve
resistance-associated genes alongside each isolate's nine MICs. It does not
report whether any of those substitutions is heterozygous. Zygosity was
computed for every site in every isolate, used once at the level of
chromosomal windows, and is then absent from the table where the resistance
alleles are listed.

The consequence is concrete rather than abstract. Among those 370 isolates,
16 carry *ERG11* Y132H together with T123I and wild-type *ERG3*, *ERG2* and
*TAC1* - an identical reported genotype at every azole gene the study
examined - and their fluconazole MICs span 2 to 256 ug/mL. Nothing in the
published table distinguishes them. We make no claim here about what explains
that spread. Allele dosage is one candidate among several, alongside the
efflux regulators the study did not genotype and the chromosome-level
copy-number changes that its own read-depth analysis, which averaged site
depths within each sample, was not constructed to detect; a test of the
dosage explanation on this cohort is pre-registered and is not reported in
this manuscript. What stands without any such test is again the point about
practice: a fixed allele-frequency window of "between 0.15 and 0.85" was
applied uniformly to classify heterozygotes, with no weighting by depth and
no representation of uncertainty, in a cohort sequenced to a median of about
157x.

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

**Table 1. Capability matrix (bounded prior-art search, December 2026).**

| Tool | Input | Het preserved | AF retained | cis/trans phase | LOH state | Calibrated posterior |
|---|---|---|---|---|---|---|
| mycoamr (this work) | called VCF | ✓ | ✓ | ✓ | ✓ | ✓ |
| FUNGAR | short reads | — | — | — | — | — |
| ChroQueTas | assembly/proteome | — | — | — | — | — |
| TheiaEuk | reads (workflow) | — (haploid calling) | — | — | — | — |
| MycoSNP-NF | reads (workflow) | — (ploidy 1 by default) | — | — | — | — |
| Pathogenwatch | reads (web) | — | — | — | — | — |
| FunResDB | web resource | — | — | — | — | — |

"Calibrated posterior" refers to the diploid zygosity posterior
(ECE 0.006); the extended dosage-fraction states are calibrated separately,
and their reliability depends on whether copy number is inferred or supplied
and on which question is asked of them, which Methods and Results quantify.
Retained-output capabilities as documented in `notes/prior-art-search.md`
and the local comparisons (Results); Pathogenwatch and FunResDB entries summarise
Gador-Whyte et al. 2026; the TheiaEuk and MycoSNP-NF rows are read from the
pipelines' own configuration
(`data/validation/workflow_ploidy_verification.md`). That reading
**corrected** the MycoSNP-NF row, which this table previously recorded as
retaining heterozygosity: `params.sample_ploidy` is 1 in both
`nextflow.config` and `nextflow_schema.json`, and the default
`gatkgenotypes_filter` requires `--min_percent_alt_in_AD 0.8`, which excludes
a 50% heterozygote even at ploidy 2. "HaplotypeCaller" names local haplotype
reassembly, not retained diploid genotypes, and the two had been conflated.
TheiaEuk's row is confirmed: it calls snippy 4.6.0, which has no ploidy
option. The correction favours this work, so the evidence is given in full
for checking. No priority claim
beyond this bounded search.

### The same question is asked in oncology, and answered with a threshold

The comparison above is within fungal genomics, and read alone it invites the
response that the quantity is unusual rather than important. It is neither. The
question *"do any wild-type copies of this gene remain?"* is standard in human
cancer genomics, where ZygosityPredictor (Rheinnecker *et al.*, Bioconductor
v1.14.0, doi:10.18129/B9.bioc.ZygosityPredictor) predicts how many copies of a
gene are affected by small variants and reports whether any wild-type copy is
left, phasing variant pairs within a gene and consuming loss-of-heterozygosity
segments to do so.

Its differences from this work are as informative as the overlap:

| | ZygosityPredictor | mycoamr |
|---|---|---|
| domain | human tumours (TP53, BRCA1; hg19/hg38) | fungal pathogens |
| antimicrobial resistance | not addressed | the purpose |
| inference | threshold: wild-type copies left if > 0.5 remain; chi-squared tests for phase | beta-binomial posterior from read counts |
| required inputs | tumour purity, copy-number segments from an external caller, sex | read counts |
| assumption | a fully clonal tumour; subclonal results flagged unreliable | none equivalent |

Its "no wild-type copy" means all *tumour* copies affected, derived from tumour
purity and tumour total copy number, and would not transfer to a fungal genome
without substantial rework; its biocViews carry no microbial or pathogen terms.

The position this work occupies is therefore sharper than an absence. **Oncology
asks the wild-type-copy question and answers it with a threshold on an estimated
copy number; two independent groups have begun building zygosity-aware
representations in human genomics** (Nucleotide-Transformer-derived diploid
vocabularies, and zygosity-aware DNA language modelling for ancestry and
expression, both 2025-2026 preprints); **and fungal antimicrobial resistance,
where the answer determines which drug a patient receives, does not ask it at
all.** What is offered here is a probabilistic reformulation of a question one
field answers crudely, in a field that does not pose it.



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
aneuploid or mixed loci. **These states name a dosage fraction, not a copy
number, and the distinction is load-bearing.** Labels are reduced
fractions, so one state covers several copy numbers -- 1/2 represents both
(2,1) and (4,2), and the homozygous states represent every copy number --
and above diploid the label is not identifiable from allele fraction at the
shipped priors. On synthetic truth (2,000 reps per cell, depths 10-100,
`examples/calibrate_extended_dosage.py`,
`data/validation/extended_dosage_calibration.md`) state accuracy is 0.863
at two copies, 0.505 at three and 0.434 at four; restricted to the states
that pin a single copy number it is 0.309 at three and 0.009 at four, with
ECE 0.136 against 0.006 for the diploid posterior. At one of four copies and
depth 100 the posterior returns 1/3 at 0.4462 against 1/4 at 0.2839: the
likelihood prefers the correct state and the prior, 0.0632 against 0.0316
with concentration 20 broad enough for the two to overlap, overturns it.
Copy number therefore belongs to depth-based inference and is taken as the
`ploidy` input, not read off a dosage label; callers with a known ploidy
should supply it. Supplying it is a different measurement, reported in Results
(Amplified loci): it recovers most of the exact label at four copies and leaves
the label unreliable at eight, and it splits the binary the library reports
into a near-perfect call that a wild-type copy remains and a substantially
weaker call that none does. `P(no wild-type copy)` accepts a dosage posterior
at a supplied copy number, and reduces to the three-state result at two copies
to within 1e-12. LOH is inferred with a two-state Poisson HMM
over 10 kb windows whose emissions are scaled by covered fraction, so
sequenced-zero windows are distinguished from unsequenced ones; the
report carries per-window posteriors and expected-false-bp accounting.
Buffering combines these: LOH enters as a genotype prior (residual-het
rate ε), phase enters as a probability, and the output is
`P(no wild-type copy) = P(aa) + P(Aa)·P(≥1 trans partner)`, summed per
isolate to an expected unbuffered count. Sites without measured counts
return missing, never a prior dressed as a measurement.


### Software and reproducibility

Python >=3.10 (CI matrix 3.10-3.12 on Linux/macOS; 1,189 tests, 1,187
passing and 2 skipped); BCF and
mixed-model extras optional (`mycoamr[bcf]`, `mycoamr[stats]`). R wraps
the same Python implementation via reticulate with golden-output parity
tests (17 exported functions, 126 `testthat` expectations in 41 tests, `R CMD check` Status:
OK on the built tarball). The R interface returns the complete
per-variant payload, not a reduced view, and additionally exposes cohort
report construction and manifest reading, calibration scoring (Brier, log
loss, expected calibration error and reliability tables), the per-site
beta-binomial posterior, the synthetic count and LOH-VCF generators, the
calibration grid and the Wilson interval -- so a calibration claim can be
reproduced end to end from R. Running the Ford cohort from R reproduces
the Python primary endpoint exactly (rho = 0.4637248). Because reticulate must locate a Python holding
`mycoamr`, `R CMD check` is clean conditional on that: in an environment
with no discoverable Python the examples and tests error, as they would
for any reticulate package. What stays Python-only is the command-line
pipelines, which have no meaning as R calls, and the LOH atlas, which has
no Python library API either, existing only as repository example scripts. FungAMR release `FungAMR_070425` is fetched
at runtime (never bundled, CC BY-NC-ND 4.0); its identifier and input
SHA-256 are recorded in every report. One RefSeq SC5314 Assembly 22
reference throughout (`data/reference/calb.fa`, `calb.gff`); coordinates
are never lifted between assemblies. Fixed seeds recorded in outputs
(atlas partitions 20261212, expansion 20261216, bootstrap 20261210);
every cohort report embeds the SHA-256 of `ANALYSIS_PLAN.md`.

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
  DeepVariant on all four batch4 isolates (PASS sites; the
  SRR1544616 smoke run's VCF is byte-identical to its batch4 VCF).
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
  zygosity state; DeepVariant concordance; truth-set ablation
  (`examples/comparative_benchmark.py`).
- **Scott cohort:** 101 isolates/55 patients (Scott et al. 2026). MIC
  is invariant (100/101 at MIC50 0.5 mg/L), so the tolerance (SMG)
  endpoint is analysed separately per the deposited protocol; bulk
  heterozygosity replication reproduces the published Chr1 correlation
  (Pearson r = −0.251 vs published −0.25), verifying transcription.
  Per-variant SMG analysis was executed per the deposited protocol on
the 35 protocol runs (17 serial cases; `data/validation/scott_buffering_replication.md`):
primary Δ(expected unbuffered) vs ΔSMG rho = −0.593 (95% CI −0.830 to
−0.166, permutation p = 0.0145), with LOH-bp and het-density secondaries
null after BH correction, and the isolate-120 *ERG251* W145\* truth case
passing (heterozygous, panel-novel).

**The signed Scott result is not interpretable as a direction, and is not
reported as one** (diagnostics in `data/validation/scott_primary_diagnostics.md`,
2026-12-18 deviation). The correlation is stable — leave-one-out over all
17 cases holds rho in [−0.703, −0.538] with the sign preserved every time —
but the exposure it ranks is numerically negligible. The hard unbuffered
count changes in **none** of the 17 cases (Δ = 0 throughout), and the
probabilistic Δ(expected unbuffered) has a median absolute value of
5.2 × 10⁻⁶ against a ΔSMG range of −0.158 to +0.082: the statistic is
ranking floating-point residue against a real phenotype. Imposing a
resolution floor, below which an exposure change is treated as no change,
removes the result: at 10⁻⁶ rho = −0.424 (p = 0.091, 8 of 17 tied at
zero), and at 10⁻³ rho = −0.146 (p = 0.586, 14 tied). Diagnostically, the
association is *strongest* among the 14 cases whose exposure did not
meaningfully change at all (rho = −0.688, p = 0.0075), which is the
signature of an artefact rather than a mechanism. The honest reading is
that **this cohort cannot address the predicted direction**: it is
untestable here, not contradicted. Reporting rho = −0.593 as evidence
against buffering would overstate what an exposure pinned at 10⁻⁶ can
support, and reporting it as evidence for buffering would be worse. The remaining 66 manifest
isolates were called as a separate full-cohort resource
(2026-12-17 deviation in `data/validation/ANALYSIS_DEVIATIONS.md`):
64/66 complete (SRR27719122, SRR27719125 failed ENA fetch in their
Kaggle batches); they do not enter the frozen protocol numbers.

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

**Simulation-based calibration of the loss-of-heterozygosity HMM.** The
reliability curves above check the zygosity posterior against synthetic and
orthogonal-caller references. The HMM is checked separately and more strictly,
by simulation-based calibration under its own generative model: 200 replicates
on a 2 Mb contig, 36,000 windows scored, with the randomised probability
integral transform binned into deciles. A correctly implemented sampler returns
a uniform PIT histogram, and uniformity cannot be rejected
(chi-squared = 13.6 on 9 degrees of freedom, p = 0.1361); posterior
calibration error over the same deciles is 0.0021, and the model-averaged error
in recovered tract length is -4,104 bp (SD 45,647 bp). This calibrates the
posteriors under the model family they assume and does not validate the Poisson
emission against real caller output
(`data/validation/hmm_sbc.md`).

### A measured phase law, where the library had assumed one

The unresolved-*trans* prior named above is load-bearing, and until now it was
assumed rather than measured: the published block-switch model fixes the
long-range asymptote at 0.5, meaning two distant heterozygous sites are as
likely to be in *trans* as in *cis*. That assumption is wrong, and it is wrong
by a factor we can state.

Across six isolates and **12,890,743 read-resolved heterozygous pairs**, the
probability that two heterozygous sites lie in *trans* saturates at
**A = 0.097 (95% CI 0.090-0.104)** with a time constant of
**tau = 2.26 het-site steps** — **5.2-fold below** the assumed 0.5. Five
functional forms were fitted by binomial maximum likelihood and compared both
by pooled AIC and by leave-one-isolate-out cross-validation scoring held-out
negative log-likelihood per resolved pair. The fixed-asymptote model is last by
both criteria and by a wide margin (held-out negLL/pair 0.316836 against
0.304509 for the saturating exponential), and **the ordering is identical for
every one of the six held-out isolates**.

We report the two-parameter saturating exponential `p(s) = A(1 - exp(-s/tau))`
rather than the three-parameter floor-plus-switch form that pooled AIC prefers.
The third parameter's out-of-sample advantage is 0.000065 negLL per pair, which
is 190 times smaller than the 0.012391 gap to the published model: on 12.9
million observations AIC over-selects, and cross-validation shows the extra
parameter buys essentially nothing. A useful internal check falls out of the
fitting — the saturating exponential and the free-asymptote block-switch agree
to six decimal places, because they are the same function reparameterised.

This is a correction to our own default as much as to the literature's, and it
is the one number in this paper that anyone phasing *C. albicans* can use
directly whether or not they adopt the rest
(`data/validation/phase_law/README.md`).

### A trained network beats the analytic posterior, and the registered verdict is still negative

The posterior above is analytic. Whether a learned model would do better is a
fair question, and it was registered with a margin before the comparison was
run: a network would have to improve accuracy by 0.05 to count. It improved it
by **0.0117** — analytic 0.9551 against network 0.9668, bootstrap 95% CI
[+0.0105, +0.0130].

**That interval excludes zero. The network is reliably better. The registered
verdict is negative and is recorded as negative.** The margin was fixed before
the data existed and was not moved afterwards, the architecture grid was not
widened to chase the remaining 0.038, and the control arm at offset 0 returned
+0.0043 — below the margin — so the primary stands rather than being void. We
report this because a pre-registration that only ever returns the convenient
answer is not a pre-registration, and because a reader deciding how much weight
to give our other registered verdicts is entitled to see one that went against
the instrument we build.

The registration also named the failure mode it expected: that any network win
would be an artifact of learning the offset distribution, and would collapse
outside it. **The opposite happened.** At copy numbers 10 and 12, never trained
on, the network scores 0.9480 against the analytic posterior's 0.8370 — the
widest margin anywhere in the comparison, and in the network's favour. That arm
was registered to be reported separately and not pooled, so it does not change
the verdict; it localises the remaining headroom at high copy number, where the
dispersion limit was already measured, and it indicates that the fix worth
trying is a prior over copy number rather than a larger model
(`data/validation/learned_baseline_comparison.md`).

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
executed as a Kaggle kernel and re-run locally: MEGAHIT assemblies
completed for all four isolates, but ChroQueTas v1.0.1 scores 0 of
44 protein–isolate combinations — its insertion guard trips on the
terminal stop codon its own miniprot extraction includes — so no
assembly-level comparison is reported
(`data/validation/chroqueta_assembly_comparison.md`)), and on synthetic truth of known genotype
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

### Amplified loci: what the dosage path can and cannot answer (post hoc)

A heterozygous site has one wild-type copy; a site on a locus present in eight
copies, seven of them mutant, also has one. The question
`P(no wild-type copy)` asks is the same in both cases, but a three-state
posterior can only answer it in the first. This matters because amplification
is not a corner case in azole resistance: gene-level *ERG11* amplification is
reported as the predominant mechanism in a recent *C. tropicalis* surveillance
population, where 28 of 30 azole-resistant isolates carry the locus at three to
eight copies, and chromosome duplication is a documented route to functional
homozygosity at *TAC1* and *MRR1*.

The dosage posterior described above could already represent such states, but
until this work it could not be composed with the buffering step, which
required a three-state posterior; the quantity the library is named for was
therefore unreachable on exactly the loci where amplification makes it
interesting. On the published counts of one such isolate -- *ERG11* at an
estimated 8.6 copies, 52 reference against 766 alternate reads -- the
three-state reading returns `P(no wild-type copy) = 1.0`, which requires
treating all 52 reference reads as error, while the dosage reading at the
reported copy number returns 0.09 and keeps the copy that is not mutant. At two
copies with the three-state priors the two paths agree to 1e-12, so this is a
generalisation of the shipped model rather than a second one.

**Whether the generalisation can be trusted is a separate question, and
measuring it returns a split answer rather than a clean capability.** The
earlier dosage calibration measured the posterior when it must choose among
copy numbers and found the label not identifiable above two (0.434 state
accuracy at four copies, 0.009 restricted to states pinning a single copy
number); its conclusion was that copy number should be supplied from depth
rather than read off an allele fraction. That supplied case had not been
measured. Measuring it (2,000 reps per cell, two generators,
`examples/calibrate_supplied_copy_number.py`,
`data/validation/supplied_copy_number_calibration.md`) gives three results,
only the first of which is good news.

First, supplying copy number recovers much of what inference loses for the
exact label: at four copies 0.818 to 0.857 overdispersed against the earlier
0.434, and 0.964 to 1.000 well-specified. Second, it does not rescue the label
at high copy number under overdispersion: at eight copies the label tops out at
0.564 even at depth 400, where the well-specified generator reaches 0.990, so
the limit is the beta-binomial's own spread rather than missing reads, and more
sequencing does not fix it.

Third, and most consequentially for how the quantity should be read, **the
binary is strongly asymmetric, and its weak side is the side that matters.**
Where some wild-type copy genuinely remains, the call is near-perfect at every
copy number tested: mean 0.995 to 1.000, minimum 0.958 across the overdispersed
cells at eight copies. Where no wild-type copy remains -- the unbuffered state,
the one a clinical reading would act on -- accuracy falls with copy number and
moves non-monotonically with depth: at eight copies, 0.915 at depth 10, 0.771 at
depth 50 and 0.869 at depth 400 under overdispersion, and 0.911, 0.607 and 0.990
respectively well-specified. The dip is interpretable rather than anomalous. At
low depth the posterior is diffuse and the folded all-mutant state carries
enough prior to be called by default, which is right for the wrong reason; at
middling depth the likelihood pulls away from it without being sharp enough to
separate an expected fraction of 0.99 from 0.875; at high depth the
well-specified process resolves while the overdispersed one plateaus. The
direction of the residual error is at least the cautious one -- the method
under-calls the unbuffered state rather than over-calling it, so it does not
manufacture resistance -- but under-calling it by 13% overdispersed, and by up
to 39% in the worst depth cell, is a real limit on reporting the unbuffered
state at high copy number.

Because the method now depends on a copy number supplied from outside it, the
obvious next question is what happens when that number is wrong -- real copy
number being a ratio from relative depth, where 4.0x may be three copies or
five. Measured the same way (`examples/calibrate_copy_number_error.py`,
`data/validation/copy_number_error_calibration.md`, reads generated at one copy
number and scored under another), the two error directions separate cleanly and
move opposite each other. Overestimating is cautious: misses rise with the
offset, to 0.123 averaged and 0.405 in the worst cell at two copies too many,
while the rate of falsely asserting that no wild-type copy remains falls to
0.002 or below. Underestimating is the dangerous one, and it has a property
worth stating plainly because it inverts the usual remedy: at a true four
copies read as two, the adjacent state -- one wild-type copy genuinely left --
is called unbuffered in 0.188 of cases at depth 50 and **0.210 at depth 400**.
It rises. An observed fraction near 0.75 falls between the 1/2 and 2/2 states
of a two-copy model, and additional reads make a misspecified posterior more
confident in the wrong state rather than less, so sequencing deeper is the one
response that makes this particular error worse. The well-specified generator
never exceeds 0.043 at that state and reaches 0.000 by depth 400, so it is
overdispersion together with misspecification, not misspecification alone, that
produces the failure.

Fixed offsets are not, however, what a caller faces, and the asymmetry above
invited an obvious mitigation -- round an ambiguous ratio up -- which we
proposed and then tested rather than shipped. Drawing the estimate instead from
a multiplicative error on the depth ratio
(`examples/calibrate_copy_number_distribution.py`,
`data/validation/copy_number_distribution_calibration.md`, 2,000 reps per cell,
relative error 0.05 to 0.20) **withdraws that rule**. Against rounding to
nearest, rounding up only at an ambiguous ratio moves the dangerous error by
-0.0010, -0.0020 and -0.0015 across the three error levels, with every 95%
interval crossing zero, and leaves the miss rate equally indistinguishable: the
rule is not harmful, it does nothing, because a multiplicative error puts most
of its mass away from the midpoint where the rule would fire. A blanket ceiling
is measurably worse, raising misses by 0.009 to 0.011 with intervals excluding
zero, buying roughly two cautious errors for each dangerous one avoided, and
halving the chance of supplying the right copy number at all -- worst when the
caller is good, since a well-estimated 4.02 becomes 5. What the distributional
model does show is that the overall behaviour is stable: the dangerous error at
the adjacent state runs 0.019 to 0.025 under realistic uncertainty against 0.009
to 0.031 at exact specification, so the integer-offset worst cases are real but
rare.

That model assumed an unbiased estimator, and a depth-ratio caller has
structural reasons to run low at high copy number -- mapping saturation,
reference bias, and normalising against a genome-wide median that the
amplification itself inflates -- which places it in the dangerous direction by
construction. Sweeping a relative downward bias confirms the cost and makes it
the clearest effect in these calibrations: at an error of 0.10 the dangerous
error rises from 0.0214 unbiased to 0.0253, 0.0293 and 0.0360 at biases of 5,
10 and 15%, monotone at every error level, with 95% intervals of [+0.0012,
+0.0066], [+0.0050, +0.0106] and [+0.0116, +0.0176] -- distinguishable rather
than suggestive, unlike every rounding effect measured here.

It also **reinstates the withdrawn rule conditionally**, which is more useful
than either the original proposal or its flat retraction. Against a caller
biased low by 10%, rounding up recovers copy-number accuracy of 0.625 where
rounding to nearest manages 0.455, and lowers the dangerous error from 0.0293 to
0.0228; against an unbiased caller the same policy collapses to 0.456 where
nearest manages 0.623. The two columns are near mirror images, because a ceiling
partially corrects a downward bias and manufactures one where none exists.
Rounding up is therefore justified when a caller is known to run low and harmful
when it is unbiased, and the deciding property is one a user usually cannot
establish. Round to nearest remains the default for that reason -- not because
rounding up never helps -- and the residual is stated rather than tuned away.

The reading we take from all of this is correspondingly narrow, and narrower
than the capability alone would suggest. `P(no wild-type copy)` may be reported
at a supplied copy number as evidence that a wild-type copy *remains*; it should
not be reported above roughly four copies as evidence that none does, which is
precisely the claim an amplified resistant isolate invites. The dosage label
above four copies may not be reported as though it were measured, and copy
number must come from depth-based inference rather than allele fraction, rounded
to nearest unless the caller is known to run low. What remains unmeasured is
narrower again: the bias modelled is a constant relative shift, while a real
caller's bias probably grows with copy number rather than scaling with it, and
these runs cannot separate the two. The *C. tropicalis* numbers above
are an illustration on published counts, not a validation -- no isolate in that
cohort has a measured allele count to check against, and the cohort is
registered NOT RUNNABLE for the association question because its amplification
and its substitutions are confounded 28 to 1.

### Orthogonal concordance
Genome-wide bcftools vs FreeBayes: 272,093 shared sites, 99.765%
weighted exact-genotype agreement, mean AF Spearman ρ = 0.945.
Panel-interval GATK/FreeBayes (5 isolates): exact agreement ≥99.8%
on shared sites (2 discordant genotypes in one isolate), AF
Spearman 0.88–1.00. Agreement is computed on shared sites only;
caller-only sites are neither agreement nor error. These are
caller-concordance figures, not accuracy against truth: neither
caller is a reference standard, so no precision or recall is
derived from them. DeepVariant (four batch4 isolates, PASS sites
only): GT exact agreement 86.0% (SRR1542425, 9,442 shared sites) to
97.5% (SRR1544621, 40,447 shared sites), with SRR1544598 at 88.6%
(12,538) and SRR1544616 at 93.0% (19,384) — the discordance is almost
entirely bcftools-het sites DeepVariant calls hom-alt (1,330 of
SRR1544616's shared sites) — while the DeepVariant read-count
posterior's MAP matches the bcftools GT at 98.3–99.3% across the four
(ECE 0.003–0.011), consistent with the FreeBayes calibration above
(`data/validation/comparative_benchmark.md` §C). Shared-site counts
differ because DeepVariant was called from full-length FASTQs while
the bcftools primary used the 7M-pair capped reads.

**The buffering call itself is robust to caller choice.** Concordance above is
measured on genotypes; the quantity this paper reports is the posterior, and it
was tested directly against a threshold fixed before either VCF existed. Of
57,791 shared biallelic SNVs on SC5314 the buffering call flips at **48**, a
discordance of **0.0008** against a permitted 0.05, with a median absolute
change in P(no wild-type copy) of 0.000003 and a 95th percentile of 0.0012. A
first reading of the 48 flips looked like a systematic bias and was wrong:
inspecting all 48 rather than the first five showed the direction balanced,
bcftools higher at 22 of them (`data/validation/caller_sensitivity.md`).

**The union denominator, and what the shared-site rate hides.** Because
the shared-site rate omits the majority of the disagreement, it is
reported here beside a union rate that counts a site reported by only one
caller as a disagreement about whether a variant is present at all
(`examples/orthogonal_union_concordance.py`). Genome-wide across the four
isolates, bcftools and FreeBayes agree on 99.848% of shared sites but
only **53.9% of the union**, the shared sites being 54.0% of it; against
DeepVariant the union rates are 18.4% and 15.4%, because DeepVariant
reports far fewer PASS variants on this genome (14,722 against 108,233
bcftools sites in SRR1542425) and the union is dominated by sites it does
not call. On the seven panel-interval isolates the pattern repeats:
99.5–99.6% on shared sites against 51.5–76.3% on the union. Caller
concordance on this material is therefore high *given* that two callers
both report a site and modest over the set of sites either reports, and
only the second statement constrains how many variants a pipeline might
be missing. Neither is accuracy against truth.

Comparing callers consistently required dropping explicit reference
calls, which the callers emit unevenly: bcftools and GATK report variant
sites only, FreeBayes emits 19,396 reference calls among 117,586 records
in SRR1542425, and DeepVariant emits 24,360 RefCall and 80,635 NoCall
records against 14,722 PASS variants. Treating a reference call as a
reported variant turns one caller's "no variant here" into a genotype
disagreement with another's heterozygous call; excluding them raises the
bcftools/FreeBayes shared-site figure from the 99.765% previously
reported to 99.848%, and is the reason the DeepVariant shared-site rates
quoted above are not lower still.

**Caller disagreement concentrates where the posterior is least
confident.** Grouping sites by how many of the three callers reported
them and taking the mean maximum posterior probability over the three
diploid states, computed from the primary caller's read counts, gives
0.9585 for sites one caller reported, 0.9833 for two and 0.9921 for all
three (genome-wide, 116,194 / 222,933 / 67,019 sites). The seven
panel-interval isolates reproduce the ordering independently: 0.9471,
0.9706 and 0.9817 (626 / 1,370 / 3,773 sites). The uncertainty the
library reports is therefore not decorative — it is low exactly where
independent callers fail to corroborate a site — and the caller-only
sites excluded from the shared-site rate are a population the posterior
already marks as doubtful rather than a hidden error rate. These seven
isolates span 3.4–13.5 heterozygous sites per kb within the panel
intervals, a four-fold range, addressing the heterozygosity-span
requirement the four genome-wide isolates (4.6–7.0 het/kb) do not meet
on their own.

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

### LOH atlas (Figure 3)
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

### LOH is spatially concentrated far beyond chance (post hoc)

The control above is the strongest result in this work, and reporting it
only as a control understates it. We therefore report it as a finding,
explicitly post hoc, with the reasons it cannot be read as a
pre-registered confirmation stated first.

**The direction was not predicted.** Control 1 was registered to ask
whether recurrently polymorphic LOH windows are *more* numerous than each
run's LOH burden predicts — an upper-tail question. The observation is
the opposite: 814 polymorphic windows against a null mean of 1366.9, in
the lower tail, meaning LOH is far more spatially *concentrated* than
random placement within runs. The switch to a two-sided p was made after
the pilot returned that direction, on the stated ground that an
upper-tail p of 1.0 would hide a strongly rejected null; that was
disclosed when made and is disclosed here. The result is a discovery, not
a confirmation, and it is not in the BH family.

**What survives.** The count holds against eight distinct null models, each
with 10,000 permutations on the 42 partition-A runs (universe 1,432
windows). Six are tabulated here; the two that match on the reference's
own repeat annotation are reported below, with the reasoning that
prompted them:

| null model | null mean | observed/expected | p |
|---|---:|---:|---:|
| label permutation | 1366.9 | 0.595 | 0.0002 |
| covariate-matched (GC, gene density, 20-mer mappability) | 1254.6 | 0.649 | 0.0002 |
| block permutation, 3 windows | 1225.7 | 0.664 | 0.0002 |
| block permutation, 5 windows (~50 kb) | 1222.4 | 0.666 | 0.0002 |
| block permutation, 10 windows | 1209.7 | 0.673 | 0.0002 |
| circular shift | 1226.2 | 0.664 | 0.0002 |

p = 0.0002 is the floor at 10,000 permutations, and it is the floor for a
specific reason: **the observed 814 falls below the minimum of all 10,000
permutations under every one of the eight nulls.** The lowest null minimum
across all eight is 1161, still 347 windows above the observation. The
effect size is stable between 0.60 and 0.67 of expectation, so the most
conservative null — block size 10, which preserves the most spatial
autocorrelation — still leaves the observation at 67% of expected.

**Net of the unmappable rDNA arm, the count falls and the effect size does
not.** Twenty-seven of the 814 concentrated windows are the withheld
mappability-suspect windows (next section): 1.9% of the universe carrying
11.6% of all LOH observations. Re-running the control suite with those 27
removed from the universe (1,405 windows,
`data/validation/atlas_negative_controls_A10k_net_of_mappability_suspects.md`)
gives 787 observed against null means of 1160 to 1309 across the nulls rerun
net of them (block size 5; the 3- and 10-window block sensitivities were not
rerun)
(label permutation 1308.7, fold 0.601; repeat-and-covariate matched 1160.4,
fold 0.678; block permutation 1185.7; circular shift 1190.6). Every null
again places the observation below its own 10,000-permutation minimum (the
lowest null minimum is 1,118). The rDNA arm therefore did not create the
concentration - the fold is unchanged at 0.601 against 0.595 - but it
contributed a disproportionate share of the LOH observations, and the
headline count is 787, not 814, once it is removed.

**It is robust, not novel, and the distinction matters.** That LOH
clusters in the *C. albicans* genome is expected: Todd et al. (2019)
showed that long repeat sequences drive CNV, LOH and inversions, and the
major repeat sequences act as hotspots for interhomolog recombination. We
are not reporting a new phenomenon. What this adds is a measurement of its
magnitude on 42 unselected public genomes under eight null models, where
the prior work established mechanism on targeted strains. The repeat
mechanism also supplied the most likely explanation, and a caution we have
now tested. Our mappability covariate is built from unique 20-mers, which
correlates with repeat content, so matching on it may partially condition
on the very feature that causes the concentration. We therefore built a
repeat-aware null from the reference annotation itself — the merged
`repeat_region`, `long_terminal_repeat`, `mobile_genetic_element` and
`centromere` features, 141 intervals over 233,845 bp, the annotation that
carries the MRS — rather than from the k-mer proxy. The two are not
interchangeable, which is what makes the control informative: distance to
the nearest annotated repeat correlates with unique-20-mer fraction at
Spearman rho 0.299, and windows overlapping a repeat average 0.896 unique
20-mers against 0.985 outside, so the proxy carries repeat signal but is
no substitute for the annotation.

Permuting within strata of annotated repeat overlap and distance gives a
null mean of 1365.4 (observed/expected 0.596); adding those two covariates
to the original three, a five-way match, gives 1226.0 (0.664). Both give
p = 0.0002, and the observed 814 again falls below the minimum of all
10,000 permutations, by 518 and 382 windows. The five-way
observed/expected is indistinguishable from the block permutations'
0.664-0.673, so conditioning on the annotated repeat landscape does not
attenuate the effect at all. The five-way match remains able to permute —
81 strata per run, median stratum size 15, 99.995% of labels movable — so
this is not a null forced toward the observation by fragmented strata.
What this removes is the repeat landscape as a *sufficient* explanation of
the concentration; it does not identify the explanation, and unannotated
repeats, segmental duplications and fine-scale aligner mappability remain
uncontrolled. The feature-coincidence test below sharpens this into a direction:
concentrated windows are *depleted* from every annotated repeat class,
most sharply from the MRS itself (2 against 13.6 expected), so the
repeat landscape is not merely insufficient as an explanation but
inverted.

**What it does not establish.** Windows are not independent beyond one
block; the mappability covariate is a sequence proxy rather than true
aligner mappability; local coverage correlation remains uncontrolled; and
the claim is about this sampled cohort of 42 public runs, not about
*C. albicans* as a species. Resistance-panel enrichment is unsupported in
every run, so this concerns the LOH landscape at large and says nothing
about resistance loci in particular. It describes where LOH falls, not
why (ANALYSIS_PLAN.md v1.11).

Every atlas figure above resolves to a committed table and the script
that wrote it in `data/validation/atlas_provenance.md`, which records the
SHA-256 of each artifact's committed bytes (not its working copy: this
repository normalises line endings, so several atlas tables sit on disk
with CRLF while git stores LF, and a working-copy digest would not
reproduce from a clone). Running `examples/atlas_provenance.py --check`
fails if any artifact a claim depends on goes missing or untracked. One
difference is recorded there rather than left to be discovered: the 1,432
recurrent windows and 3.8% median rate quoted above are the figures
*before* the mappability withholding, while the committed table and
summary hold 1,405 and 3.7% after it (1,432 − 27 = 1,405); the
panel-overlap count of 21 is unchanged, all 21 panel windows having been
retained.

**The result is not an artefact of the window size.** The concentration above
is computed on 10 kb windows, which invites the obvious question of whether a
different choice would dissolve it. Re-aggregating the same partition to 20 kb
and 50 kb and re-running each against its own permutation null (10,000
permutations, seed 20261214) leaves the direction, the magnitude and the
significance intact: 814 observed against a null mean of 1,366.9 at 10 kb
(fold 0.595), 270 against 559.7 at 20 kb (0.482), and 40 against 69.0 at 50 kb
(0.580), with p = 0.0002 at every scale. A 10 kb re-aggregation of the
committed table reproduces the 814 exactly, which is the sanity check that the
re-aggregation itself is sound. 5 kb is not evaluable from the committed 10 kb
tables and is reported as such rather than estimated
(`data/validation/window_sensitivity/`).

### Where the concentration is, and is not (post hoc)

The concentration result says that LOH clusters; it does not say where.
We tested the 814 concentrated windows for coincidence with identifiable
genomic features on the same partition-A atlas and the same reference
annotation (`examples/atlas_feature_coincidence.py`;
`data/validation/atlas_feature_coincidence.md` and `.json`, with input
and script provenance in the JSON). The classes were the annotated
centromeres (8 intervals), major repeat sequences (the GFF
`repeat_region` features, 11 merged intervals carrying the MRS that
Todd et al. report as an interhomolog recombination hotspot), long
terminal repeats (127), mobile genetic elements (12), the union of those
four, the 27 windows withheld as mappability-suspect (the rDNA arm), and
a derived subtelomere class (the first and last 50 kb of each chromosome,
16 ends, 800 kb). For each class we counted how many concentrated
windows it carries against a within-contig rotation null that preserves
each contig's label pattern, LOH-count distribution and spatial
autocorrelation exactly (10,000 permutations), and compared the
assessed-weighted LOH rate inside the class with the rate outside. Two
further nulls shuffled the same vectors within strata of unique-20-mer
and GC terciles (72 strata), and within those plus covered-fraction
terciles (183 strata). The statistics were Holm-corrected within that
family. The analysis is post hoc and descriptive, and the classes and
the direction were chosen after the concentration was seen.

**No annotated class carries the concentration.** The union of the four
GFF classes overlaps 151 windows (10.5% of the universe) but holds only
65 of the 814 concentrated ones, against 87.3 expected
(observed/expected 0.74, Holm p = 0.0068; overlap-weighted 0.35, Holm
p = 0.0042). The major repeat sequence is the strongest departure, and
it is in the opposite direction from the hotspot hypothesis: 2 of 814
against 13.6 expected (0.15, Holm p = 0.0042; weighted 0.02), with a
0.96% LOH rate inside against 10.78% outside (difference -9.8 pp; Holm
p = 0.0042 under the mappability/GC-matched null, and p = 0.0096
uncorrected under the coverage-inclusive one). All 11 MRS instances sit
at 0-7% LOH, nine of them at exactly zero, and 41 of 42 isolates have a
lower LOH rate at the MRS than elsewhere. Centromeres are similarly
LOH-poor (3.55% against 10.68%; Holm p = 0.0084 matched, 0.021
coverage-matched).

**The 27 mappability-suspect windows are the exception the headline
needed.** All 27 are concentrated; they are 1.9% of the universe and
carry 11.6% of all LOH observations (64.6% against 9.6% LOH), and every
one of the 42 isolates is LOH-positive there. Neither covariate explains
them: measured against the assembly these windows look *more* unique
than average (unique-20-mer fraction 0.989 against 0.975), because the
rDNA array is collapsed in the assembly while reads from its many copies
still multi-map, and their covered fraction is unremarkable (0.993
against 0.986). This is a mappability failure that neither the k-mer
proxy nor the coverage rule detects - only the withholding list does.

**The one class where LOH is elevated is derived, not annotated: the
subtelomeric 50 kb.** LOH there is 22.1% against 9.9% elsewhere
(+12.2 pp; positive in all 42 isolates, median per-run difference
+9.7 pp). It is significant under both matched nulls (Holm p = 0.0042
each) but not under the primary rotation null (Holm p = 0.081): two of
three nulls, not three. The gradient, stated as measured rather than as
a plateau, is 13.8% within 10 kb of a chromosome end, rising to a peak
of 29.7% at 40-50 kb and then falling, 23-28% through 90 kb, 17.6% at
90-100 kb, 15.7% at 100-200 kb and 7.9% beyond 200 kb; the LOH rate
also declines with distance to the nearest chromosome end at Spearman rho = -0.32 under the rotation null
(p = 0.035). It is a broad telomere-proximal elevation that peaks about
40-50 kb in and falls at the tips, not a plateau to the end. Three further checks narrow its
reading. Omitting any single chromosome end leaves the burden
difference at 0.093-0.137, so it is not the rDNA arm (observed 0.122).
No LOH window in the class is LOH in every assessing run - each carries
at least one heterozygous run - and het-call density there is 3.9 per kb
against 5.8 outside, lower but not the near-absence (0.1 against 5.8)
of the rDNA arm. And the LOH tracts near chromosome ends are longer than
interior ones (median 20 kb against 10 kb; 4.6% of them at least 100 kb
against 1.75%), but they do not run from the telomere: only 7.3% of end-proximal LOH bp
lies in tracts anchored at a chromosome end (a tract including the
terminal assessed window). Whole-arm loss or
break-induced replication is therefore not the explanation - the
elevation is carried by internal tracts lying near the ends, which is
a narrower mechanism question than a terminal event would pose. Re-binning the atlas to 20 and 50 kb leaves every
direction unchanged (MRS coincidence 0.00 at both sizes; subtelomeric
burden +9.2 and +3.2 pp). At 20 kb both survive the matched null (Holm
p = 0.007 and 0.004); at 50 kb the classes shrink to a handful of
windows and nothing there is significant.

**The same pattern in 88 independent runs.** The feature test was
defined on partition A, and the 94-run descriptive expansion (88 usable
runs, disjoint from both A and B) had never been used for it. Rerunning
it there reproduces every direction. The MRS carries 1 of 15.2 expected
concentrated windows (Holm p = 0.0042) and no isolate has a higher LOH
rate there than elsewhere (median -13.8 pp), the annotated union is
depleted (71 against 98.5, Holm p = 0.0042), and the subtelomeric burden
is larger, not smaller: +19.1 pp, positive in 87 of 88 isolates, Holm
p = 0.027 under the primary null and 0.0042 under both matched nulls -
significant under all three, where partition A was not. The sequence
associations repeat as well (unique-20-mer fraction rho 0.35, GC 0.26,
distance to contig end -0.34). This is out-of-sample replication, not a
pre-registered confirmation: the classes and the direction were chosen
on partition A, and the expansion had already been used descriptively for
the concentration. Terminal anchoring stays a minority there (9.7% of end-proximal LOH bp
against 7.3% in A), so the exclusion of whole-arm or break-induced events
replicates as well. Pooling the two partitions (130 disjoint runs) gives
the combined estimate: MRS -11.7 pp (Holm p = 0.0042 under the primary
and matched nulls, 0.187 coverage-matched), subtelomeric +16.9 pp (Holm
p = 0.0196, 0.0042 and 0.0042 - all three), annotated union 88 against
113.8 (Holm 0.0042). Of the 130 isolates, 129 are positive at the
subtelomere and 129 negative at the MRS. What this establishes is that
the localization is not a property of one partition's 42 runs.

Two sequence associations frame the reading: LOH rate rises with
unique-20-mer fraction (rho 0.37) and with GC (0.29), both at the
permutation floor, which is the direction the paralog-artefact caution
predicts. None of this identifies a mechanism. It establishes what the
concentration is not - not the annotated repeat landscape, not
centromeres, and specifically not the MRS hotspot - and that its one
positive feature is telomere-proximal. That lead has now been followed
and did not confirm: see *Telomere-proximal LOH does not confirm in a
second species* below.

### Telomere-proximal LOH does not confirm in a second species

Registered in `ANALYSIS_PLAN.md` v1.21 on 2026-12-21, before the
*C. tropicalis* atlas existed, with the scaffold-end classification fixed
first and the direction stated in advance so a failure to replicate would be
reportable. It is reported here the way it came out, from a single attempt
on the frozen cohort (39 runs with QC, 34 usable at the 90% coverage gate).

**The direction replicated and the test did not.** LOH in the terminal 50 kb
of the eight terminal ends runs at 7.42% against 2.98% outside --- a burden
of +0.0443, 1.895 times the rotation-null mean, positive in 25 of 34
isolates (median per-run delta +0.034). But the primary within-contig
rotation null gives p = 0.2908, Holm 1.0, and the matched mappability/GC
null gives p = 0.4462, Holm 1.0.

**The registered thresholds for withholding a verdict were cleared**, so none
is withheld: 42 of 42 class windows carry at least 10 assessed runs against a
floor of 25, and 34 usable runs against a floor of 20. We record the outcome
as **not confirmed**.

**The decision rule did not anticipate this outcome, and we say so rather
than choose a flattering neighbour.** *Confirmed* required the primary Holm
below 0.05; *consistent but not confirmed* required both matched nulls below
0.05; *contradicted* required a non-positive burden. A positive burden
reaching no threshold satisfies none of the three. We treat that as a
drafting defect in v1.21.

**The cause is power.** The class is 42 windows of 1,465 --- a 2.87% window
share carrying 6.91% of the LOH --- and the rotation null spans -0.0124 to
+0.0863 against an observed +0.0443, so a burden near twice the null mean
still sits inside the null's spread. This is therefore not evidence against
telomere-proximal LOH; 25 of 34 isolates positive is suggestive and no more.
The consequence for this paper is firm: **no cross-species confirmation of
the telomere-proximal pattern is claimed.** The *C. albicans* observation
stands on its own data and remains single-species and post hoc.

### Ford cohort (Figure 4)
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
hard-count thesis has been validated, rather than rescuing it. Leave-one-series-out on the combined primary gives rho in
[-0.083, 0.322] (`data/validation/cohort_combined_directional.md`): no
single series carries the sign. A post hoc locus-level look at the two McTaggart series
(`data/validation/mctaggart_mechanistic.md`) shows why: PA2062's endpoint
acquired homozygous *ERG3* A255T (AF 1.0, P(no WT) = 1.0) absent from the
baseline called VCF, but with no FungAMR record --- the Ford acquisition
route at a locus a database-matched count cannot see; PA0188's matched
set is unchanged (baseline already homozygous *ERG11* E266D at MIC 0.5),
consistent with its published absence of a nonsynonymous azole-gene
mutation. The combined null therefore bounds the *endpoint definition*
as much as the biology. Across the 12 series, acquisition dominates loss: buffer losses are
zero in 11 of 12 series (patient 14, with 1 loss, excepted), so
Δunbuffered is driven mainly by already-unbuffered alleles
arriving, not by buffered alleles losing their wild-type copy. Three
independent instances make the same point at single loci: Ford patient
9's *ERG11* K143R arrived homozygous (buffer losses 0 across a 1024-fold
MIC rise); Coste DSY348 carries homozygous *ERG11* S405F prospectively
confirmed after the zygosity rule was written; and McTaggart PA2062's
endpoint acquired homozygous *ERG3* A255T (P(no WT) = 1.0, novel to
FungAMR; previous paragraph). Presence and hard-call representations
report all three simply as present — and, in the same Ford isolates,
report buffered heterozygous F126L identically to homozygous K143R.
Separating acquired-unbuffered from buffered acquisition is the
measurement this library adds, and it is exercised identically by all
three cohorts.
Secondary endpoints (Ford-only unless stated; BH), each with its
bootstrap interval: endpoint unbuffered vs log2 MIC ρ = 0.587 (95% CI
0.295 to 0.806, adjusted p = 0.0012); het density ρ = −0.748 (95% CI
−0.962 to −0.142, adjusted p = 0.033); ΔLOH bp ρ = 0.419 (95% CI −0.367
to 0.915, adjusted p = 0.297) and buffer losses ρ = 0.233 (95% CI −0.116
to 0.627, adjusted p = 0.700), both null. On the combined 12-series
cohort the same first endpoint is ρ = 0.418 (95% CI 0.114 to 0.684,
adjusted p = 0.024). The probabilistic sensitivity is ρ = 0.596 (95% CI
0.006 to 0.924) Ford-only and ρ = 0.466 (95% CI −0.135 to 0.870) combined.

Because unbuffered variants are a subset of the matched resistance
variants, that secondary endpoint admits the reading that it detects
variant burden rather than zygosity; holding the matched count fixed,
the partial correlation is ρ = 0.474 (Freedman-Lane permutation
p = 0.0043, **95% CI 0.041 to 0.762** by bootstrap over isolates,
n = 37), against ρ = 0.394 for the matched count itself. **The interval
only just excludes zero, and on the combined 12-series cohort it does
not: ρ = 0.300, 95% CI −0.055 to 0.632, p = 0.074.** The confounder-adjusted
association is therefore positive and marginal on the Ford isolates and
not separable from zero once the other series are included, which is a
weaker statement than the point estimate alone suggests. This sensitivity
was added after the results were known and is recorded as such in the
deviations (ANALYSIS_PLAN.md v1.4); it is not in the BH family and does
not alter the null primary.

Prediction 3: 19/47 resistance loci in LOH vs 10.36 expected
(ratio 1.84, permutation p = 0.0007, **95% CI 1.060 to 2.848** by
isolate-cluster bootstrap; 1.834 with CI 1.046 to 2.846 on the combined
cohort). Loci within an isolate share its LOH landscape and are not
independent, so the interval resamples whole isolates; a locus-level
interval would be too narrow. **Its lower bound sits just above 1.0**, so
the enrichment survives clustering but is not comfortably clear of no
enrichment.

One patient supplies 5 of the 19 observations across 16 serial
isolates of itself, so we also reduced the cohort to one isolate per
patient, a rule fixed before running
(`data/validation/prediction3_sensitivity/`). Over 200 seeded draws
the magnitude survives -- median ratio 1.73 against 1.84 for the full
cohort, and 85% of draws above 1.0 -- but the significance does not,
with median p = 0.071 and only 46.5% of draws reaching p < 0.05 at 11
isolates instead of 42. Taking each patient's earliest isolate instead
gives 1 observation against 1.93 expected (ratio 0.52, p = 0.96); with
fewer than two loci expected that reduction has no power to resolve
anything, and we report it rather than select the reduction that
favours us.

That claim is now quantified rather than asserted, by the same design-
sensitivity method used for the serial-cohort nulls: simulate under a
known true ratio, run the registered Bernoulli test unchanged, count
rejections (`examples/prediction3_power_sensitivity.py`; post hoc, and
not observed power - the observed ratio does not set the alternative).
The per-locus probabilities are taken from the real designs. **The
full cohort reaches 80% power at a ratio of 1.75, so the observed 1.84
was detected with 89.5% power** - an adequately powered detection
rather than a fortunate one. The earliest-isolate reduction reaches
80% power only at a ratio of **5.5**, and at the observed 1.84 it has
**21.7%** power: it could not have found this effect however real, and
its p = 0.96 is therefore uninformative about whether the effect
exists. A random one-per-patient draw retaining 20 loci rather than 14
reaches 80% power at 2.08 and has 66.2% power at 1.84. At a true ratio
of 1.0 every design rejects 3.3-3.5% of the time against a nominal 5%,
slightly conservative as a discrete statistic should be.

That reframes the draw distribution. Individual draws carry roughly
20-66% power at the full-cohort ratio depending on how many loci they
retain, so **46.5% of draws reaching p < 0.05 is close to what a real
effect of that size would produce** - it is consistent with the full-
cohort estimate rather than evidence against it. **What it is not is a
resolution of the clustering question.** An underpowered reduction
cannot adjudicate whether the full-cohort estimate is inflated by
repeated loci within patients; it can only fail to, which is what it
did. The concern stands unresolved rather than answered, and a cohort
with more patients, not more isolates per patient, is what would
settle it. The honest summary is that the point estimate is not an
artefact of one patient, and that the p-value is carried by the
repeated sampling of patients. Mixed model (all 37 isolates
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

### Cross-sectional replication in *C. tropicalis*: the registered primary holds, weakly

Registered in `ANALYSIS_PLAN.md` v1.13 before any read was downloaded
(plan SHA-256 `f7eebe18...`), with the direction fixed in advance so
that a failure to replicate would be reportable. It is reported here
the way it came out. Of 83 isolates, 80 were called; three produced no
VCF (SRR20760354, SRR20760412, SRR20760338) and are excluded, not
zero-filled.

**Both frames are positive.** The reconstructed national-survey
primary gives Spearman rho = 0.245 at n = 50 (p = 0.039, two-sided
permutation, 10,000 permutations; patient-cluster bootstrap 95% CI
0.223-0.465). The all-isolate secondary gives rho = 0.285 at n = 80 (p
= 0.004; CI 0.152-0.428). This is the only positive pre-registered
cross-species replication in this work.

**Three reasons it is weak evidence, two of them registered before the
result.** First, v1.13 predicted that most isolates would enter the
correlation at zero, and they did: the unbuffered count takes only the
values {0,1} across the 50 primary isolates, so a rank correlation
designed for a count is carried by a binary split against 7 distinct
MIC values. Second, the survey frame is a reconstruction by year of
isolation - Table S1 names no survey - which yields 52 isolates, of
which 50 survive calling. Both limitations were stated in advance
rather than after the fact. Third, and not anticipated: **6,335 of
10,000 bootstrap resamples were valid**, so 37% were discarded for
having no variation in the binary predictor. Degenerate resamples do
not drop out at random, and that CI's lower bound (0.223, against a
point estimate of 0.245) is narrower than the data support.

**The cleaner frame is the weaker one.** The secondary's smaller p is
the less trustworthy number: Keighley et al. added azole-resistant
Singaporean isolates deliberately, and enrichment inflates precisely
this correlation, with 7 of their 11 resistant isolates sitting in the
enriched group. The marginal primary (p = 0.039) is the frame closer
to a population sample. A reader who wants one number from this
subsection should take the weaker one.

**What it establishes.** That the buffering premise is not specific to
*C. albicans*, in the one species where an independent public cohort
with per-isolate MICs exists at all. **What it does not.** An effect
size worth quoting, a dose-response in the count, or anything about
architecture: a binary predictor cannot separate one unbuffered locus
from several, which is the quantity the method exists to estimate.

### Scott tolerance replication

The frozen per-variant protocol
(`data/validation/scott_replication_protocol.md`, SHA-256 recorded in
the output) was executed on all 35 protocol runs (17/17 serial cases
usable, no missing isolates;
`data/validation/scott_buffering_replication.md`). The primary
endpoint, Δ(expected unbuffered count) vs ΔSMG across serial cases,
is **negative**: rho = −0.593, 95% CI (−0.830, −0.166), permutation
p = 0.0145 (n = 17 cases). The direction predicted by the buffering
thesis is positive — a serial isolate that loses its remaining
wild-type copies at panel loci should gain tolerance — so the frozen
primary endpoint does not replicate in Scott et al.; it is reported
as measured, not reinterpreted. The hard-count analogue is
inestimable (Δhard unbuffered is zero in every case, so the rank
correlation is undefined), and the remaining secondaries are null
after Benjamini–Hochberg correction across the three: ΔLOH bp
rho = 0.090 (95% CI −0.436 to 0.550, p = 0.735, BH p = 0.735) and
Δheterozygous density rho = −0.167 (95% CI −0.668 to 0.432,
p = 0.521, BH p = 0.735). The isolate-120 truth case passes exactly
as pre-specified: mycoamr reports *ERG251* W145\* as heterozygous
with zero matched FungAMR records (panel-novel) and
P(no wild-type copy) ≈ 0 (1.5e-07); the same isolate also carries a
homozygous *ERG251* R310Q call (P(no WT) ≈ 1.0), reported
descriptively. Tolerance (SMG) is analysed separately from the Ford
MIC endpoint throughout; nothing is pooled, and MIC does not vary in
this cohort (100/101 at 0.5 mg/L), so no MIC replication is attempted
or claimed. The other 66 manifest isolates were called as a
separate full-cohort resource under a recorded deviation
(`data/validation/ANALYSIS_DEVIATIONS.md`, 2026-12-17): 64/66
complete (two ENA fetch failures); they do not enter these numbers.

### Evidence strength and the surviving wild-type copy (post hoc)

**Descriptive and post hoc. Not pre-registered, not an endpoint, not in
any multiplicity family, and recorded as a deviation**
(`examples/buffered_prevalence.py`; 2026-12-18 entry in
`ANALYSIS_DEVIATIONS.md`). It is reported because it bears on the
instrument's premise from a direction the serial endpoints cannot reach,
and because it needs no MIC and so is not bound by the ceiling above.

The mechanism this measures is textbook, and we claim no part of it. A
heterozygous resistance allele masked by its wild-type partner, and
unmasked when LOH makes it homozygous, is documented for *FUR1* and
5-flucytosine, for *MDR1*, and for *ERG11* G464S, where heterozygous and
homozygous strains could not be distinguished on fluconazole agar.

The magnitude has begun to be published, and by the group that maintains the
database we rely on. Jay *et al.* (bioRxiv 10.64898/2026.10.28.762049,
posted 29 October 2026; preprint, not peer reviewed) genotype 1,153
*C. albicans* isolates and report that common Erg11 and Fks1 substitutions
are predominantly homozygous with their genes frequently overlapping LOH
tracts, while *UPC2* A643V and G648D are exclusively heterozygous with no
gene-overlapping LOH; their Extended Data Fig. 5b/5c give per-carrier
heterozygous and homozygous proportions, and gene-level LOH overlap, for 49
high-confidence substitutions. We therefore do not claim that the
distribution of resistance variants across zygosity states is unexamined,
and this work should be read as quantifying and calibrating a signal that
has been described rather than as establishing that the signal exists.

Three things that paper does not do are what this instrument is for. Its
predictive models set zygosity aside deliberately -- an isolate counts as a
carrier "regardless of zygosity or the number of variants present" -- so the
quantity is described but not used to predict. Zygosity enters as a
two-level genotype code rather than a posterior with a stated uncertainty,
and gene-level LOH overlap "did not require the entire gene or the
substitution itself to lie within the tract", so a carrier can be counted as
LOH-overlapping while the substitution's own site retains heterozygosity.
And the joint per-variant probability that **no wild-type copy remains** --
across zygosity, dosage, phase and compound heterozygosity together -- is
not computed there, nor, to our knowledge, anywhere else. That quantity, and
its calibration, is the contribution we claim.

How often that matters is now counted rather than asserted. Across 82
*C. albicans* run accessions, **every one** carries compound heterozygosity
in at least one panel gene — 442 gene instances, not one of which has a
phase set in its input, because short-read callers emit none. Of 2,376
heterozygous calls in those genes, an expected 1,504.8 — **63.3%** — have no
reference-identical copy once same-gene partners are accounted for at the
measured prior (`examples/compound_het_prevalence.py`,
`data/validation/compound_het_prevalence.md`; post hoc and descriptive, no
association tested, and an expectation over a modelled prior rather than a
count of confirmed cases). Partner eligibility is deliberately independent
of the database — a novel partner counts, because whether a wild-type copy
remains is a property of the gene rather than of FungAMR's coverage — and
restricting partners to curated substitutions instead gives 15.8 of 43, or
36.7%, which is reported as a database-conditioned sensitivity. On either
definition these are calls every tool in Table 1 reports as buffered.

That question cannot be asked of the field's reference database, which is
the gap this instrument fills. FungAMR release `FungAMR_070425` has 35,792
records across 30 columns, and **not one column records zygosity, allele
fraction or copy number**; free text mentions zygosity in 130 records,
0.36% of the total, all in `notes`. Meanwhile 24,602 records, 68.7% of
the database, concern diploid species — *C. albicans*, *C. tropicalis*,
*C. parapsilosis*, *C. dubliniensis*, *C. orthopsilosis* — in which
zygosity decides whether the reported variant does anything at all. A
resistance call drawn from FungAMR is therefore zygosity-blind by
construction rather than by oversight, and the quantity that would close
the gap, P(no wild-type copy), is not merely unrecorded but unrepresentable
in the schema. This is a claim about a database and so is cheap to refute:
`examples/fungamr_zygosity_gap.py` recomputes every figure in this
paragraph, free-text mentions included, precisely so the claim cannot be
dismissed by pointing at the notes column.

Across 191 called VCFs, 285 FungAMR-matched resistance-variant
observations (one per run/gene/mutation) in 157 isolates were classified
by P(no wild-type copy): a wild-type copy was taken to remain at
<= 0.1 and to be gone at >= 0.9, with everything between reported as
uncertain rather than assigned to the more favourable side. Pooled,
121/285 (42.5%) retain a wild-type copy. **That pooled figure should not
be quoted,** and it is given only so it cannot be quoted innocently: the
spectrum is dominated by *ERG11* D116E (70), V437I (56), E266D (40) and
K128T (37), which are common polymorphisms rather than resistance
mutations, and FungAMR's signed confidence grades them in the weak tail.
Restricted to resistance-direction records of strength <= 2 — the
canonical set, Y132H, S405F, G450E, K143R, Y257H — it is 12/82 (14.6%).

What survives is the gradient rather than the level. A wild-type copy
remains in 6.5% of strength-1 observations (2/31), 19.6% at strength 2
(10/51), 55.1% at strength 3 (38/69) and 53.0% at strength 8 (71/134):
Spearman rho = 0.301 between evidence strength and a remaining wild-type
copy, isolate-cluster bootstrap 95% CI 0.195–0.404, isolate-level
permutation p = 0.0002 (5,000 each, seeds 0 and 1). Observations repeat
within an isolate (median 2), so both the interval and the test resample
or permute whole isolates; 285 observations are not 285 independent
units. The mutations the literature is most confident confer resistance
are those found with no wild-type copy remaining, and presence-based
annotation reports all four strata identically.

**This is consistent with the buffering thesis and is not independent
confirmation of it.** Evidence strength is not independent of study
design: strongly evidenced mutations were characterised largely in
resistant clinical isolates, which are selected for homozygosity, while
weakly evidenced ones are polymorphisms recorded in carriage surveys, so
part of the gradient reflects which isolates each class was discovered
in rather than biology alone. That confound cannot be removed with these
data. Two checks that could have invalidated the result were run: the
matched-substitution set is balanced across zygosities by construction
(v1.5), and excluding it moves the pooled figure to 45.5% of 264 rather
than collapsing it; and the resistance-call filter already drops records
whose signed confidence points away from resistance, so variants
catalogued as non-resistant are not counted. Per-observation rows are
deposited (`data/validation/buffered_prevalence_observations.tsv`) so
the aggregate is checkable against them.

### Does P(no wild-type copy) predict MIC? A registered test, and a null

**Pre-registered and run once.** Registered as `ANALYSIS_PLAN.md`
v1.18 (plan SHA-256 `6c146cb0...d18f35`) before the analysis was run,
with the decision rule and the null branch fixed in advance. Unlike
the subsection above, this is an endpoint: it asks whether the
quantity this instrument exists to produce earns its complexity.

The preceding result shows that a wild-type copy often remains where
presence-based annotation reports none. That is a statement about
annotation, not about phenotype. The registered question is the harder
one: does P(no wild-type copy) predict fluconazole MIC *better than
the binary resistant/susceptible call that other tools already emit*?
If it does not, the probabilistic machinery is a more careful way of
saying what a simpler method already says.

No improvement was detected - in three registered tests across two
registrations, none of which met its rule. Whether the increment is
*zero* is a separate question, and one these cohorts cannot settle:
"What this does and does not establish, quantified" below gives the
design sensitivity, and `examples/p_no_wt_equivalence.py` the
equivalence bounds. Neither licenses a claim of absence. The first two are v1.18's, and v1.18 named two
cohorts:
the *C. tropicalis* national-survey frame as the primary, and the
matched-substitution set (v1.5, n = 25, balanced across zygosities by
construction) as the secondary. Only the latter held both calls and
MICs at registration, and it is reported first below because it was
analysed first; the primary frame's variants were still being called
then, and its result follows.

In the matched-substitution set, adding P(no wild-type copy) to a
binary-genotype model of log2(MIC) did not meet the registered positive
rule:
Freedman-Lane p = 0.419 (Holm-adjusted 0.419), and delta-AIC = +1.24
*favouring the reduced model*. Leave-one-isolate-out error is
unchanged to three decimal places - RMSE 2.143 with the binary call
alone against 2.145 with P(no wild-type copy) added - so the extra
predictor bought no out-of-sample accuracy at all. The pre-specified
secondary, substituting allele fraction for the binary call, was more
clearly null (p = 0.976, delta-AIC = +2.00).

**The positive point estimate must not be read as encouraging.** The
added coefficient is 1.256, but its isolate-bootstrap 95% interval
runs from 0.116 to 2.2x10^6 - seven orders of magnitude, because P(no
wild-type copy) and a binary call are near-collinear at n = 25 and the
increment is barely identified. An interval that wide is not weak
evidence of an effect; it is the absence of an identifiable one.

**What this does and does not establish, quantified.** It does not
establish that P(no wild-type copy) is uninformative about resistance,
and the design sensitivity says how far it falls short. Holding the
real design matrix - the same 25 isolates and the same two predictors,
so the collinearity is carried rather than assumed away - and
simulating under the registered alternative, the registered test
reaches 80% power only at an increment of b2 = 4.4, against an
observed 1.26: the cohort could detect an effect *3.5 times larger
than the one estimated*, and nothing smaller. In interpretable units
it could detect only a shift of 1.22 in log2(MIC) per standard
deviation of the identifying part of the predictor, a 2.3-fold change
in MIC per standard deviation. The simulation is calibrated: at a true
increment of zero it rejects 4.5% of the time against a nominal 5%
(`examples/p_no_wt_power_sensitivity.py`, 400 simulations of 499
permutations per grid point; post hoc, and deliberately not observed
power).

**And the intervals rule nothing out (post hoc).** Design sensitivity
asks what the cohort could have detected; equivalence asks what the
estimate excludes, and the two can disagree. Taking one two-fold
dilution step as the smallest increment worth reporting -- |b2| = 1.0 on
log2(MIC), the granularity of broth microdilution itself, so an effect
below it could not be acted on even if real -- **none of the five arms
across the three registrations supports equivalence**. The registered
*C. albicans* primary runs [0.116, 2.2 x 10^6], its secondary
[-53.2, 19.0], the *C. tropicalis* primary [0.000, 2.857] and its
secondary [0.000, 2.867], and the pooled discordance cohort
[-1.49 x 10^5, 9.5 x 10^4]. Every one reaches past the bound, most by
orders of magnitude. The nulls therefore say that no improvement was
detected and that these cohorts could not have detected one of
reportable size; they do not say the increment is zero, and this paper
does not claim it is. The bound is post hoc and was set knowing the
coefficients: it rests on an assay-granularity argument that does not
depend on them, but it is weaker than a registered bound would have
been, and nothing above rests on it alone
(`examples/p_no_wt_equivalence.py`, `--check` reproducible).

The reason is visible in the predictors rather than in the sample size
alone. Summed to one value per isolate, P(no wild-type copy) has an
R^2 of 0.886 on the binary count it is tested against, a variance
inflation factor of 8.8, and the two differ by a mean of 0.08 copies;
the identifying part has a standard deviation of 0.28 on a scale where
the residual spread of log2(MIC) is 2.04.

**That mean of 0.08 is two isolates, and naming them turns the caveat
into a design specification.** Summed per isolate, the difference
between P(no wild-type copy) and the binary count is -0.999988 in
SRR12130697 and -0.999933 in SRR13587756; the other 23 isolates differ
by less than 10^-4, most of them by exactly zero, so the mean absolute
deviation is exactly 2/25. In this cohort the probabilistic endpoint is
never higher than the count, and it is one copy lower in each of these
two isolates. The cohort therefore asks whether reclassifying two
isolates improves MIC prediction, not whether a probabilistic measure
does. This is a property of the cohort's composition, not of its size,
and more isolates of the same kind would not fix it: P(no wild-type
copy) departs from the count only where a resistance call retains a
wild-type copy - a heterozygous resistance allele, an intermediate
allele fraction, or LOH covering part of the locus - and a cohort
assembled around resistant isolates is enriched for the opposite,
saturated homozygous calls where the posterior is 1 and the method
reduces to counting. A cohort selected for discordance would put
identifying variation in most isolates. That is a selection criterion,
not a resource ask, and it is what the registered call-level design
(v1.19) is for.

**The honest conclusion is
therefore not that P(no wild-type copy) adds nothing, but that this
cohort cannot answer the question** - the registered endpoint was
underpowered by a factor of three and a half, and we report it as a
bounded limitation rather than as a negative result about the
instrument. The identical out-of-sample error points the same way and
is subject to the same limit: at n = 25 with an identifying signal
that small, leave-one-isolate-out error could not have separated the
models either.

**The registered primary frame has since been analysed, and it is null
too - but it fails the opposite way.** The *C. tropicalis*
national-survey frame (n = 50) became analysable once its cohort VCFs
were integrated, and the frozen script was run on it unmodified. The
increment again missed every arm of the positive rule: Freedman-Lane
p = 0.102 (Holm-adjusted 0.102) against a threshold of 0.05, an
isolate-bootstrap 95% interval of 0.000 to 2.857 that does not exclude
zero, and delta-AIC = -0.26 against a threshold of -2. The
pre-specified secondary was more clearly null (p = 0.471, delta-AIC =
+1.58). Both of v1.18's registered arms are therefore negative by the
rule fixed before either ran, and that is what we report; the third
test, registered separately as v1.23, follows below and is negative
too.

The direction of failure differs, and we state it because it is the
only part of these two results that is not simply absent. In the
matched-substitution set the increment was wrong-signed by AIC and
bought no out-of-sample accuracy. In the primary frame the point
estimate is positive, AIC moves the right way without reaching the
threshold, and leave-one-isolate-out error falls by 9.3% - RMSE 1.199
with the binary call alone against 1.088 with P(no wild-type copy)
added. **This is not evidence for the endpoint.** A nominal p of 0.102
and an interval touching zero are what they are, and we do not convert
an improvement in cross-validated error into a claim the registered
rule refused; we note it because reporting only the arms that failed in
the expected direction would misrepresent the pair.

**The same two-isolate pathology recurs, which is what makes it a
design finding rather than two accidents.** Of the 50 isolates in the
primary frame, exactly two carry a matched resistance call at all:
SRR20760357 (binary = 1, P(no wild-type copy) = 1.000, log2 MIC = 6)
and SRR20760377 (binary = 2, P(no wild-type copy) = 0.316, log2 MIC =
8). The other 48 sit at zero on both predictors. The mean absolute
difference between the two predictors across the frame is 0.034
copies - smaller than the 0.08 of the matched-substitution set - on a
scale where log2(MIC) has a spread of 1.66. So this cohort, like the
other, asks whether reclassifying two isolates improves MIC prediction.
One of those two cuts against the model: SRR20760377 carries the
highest MIC in the frame while being the more buffered of the pair, so
P(no wild-type copy) would have ranked the cohort's most resistant
isolate below a presence-based call. With two informative points we do
not read a mechanism into that, and we decline to read one into the
favourable isolate either.

The two frames fail for opposite reasons, and together they specify
what a cohort would need. A set assembled around resistant isolates is
saturated with homozygous calls, where the posterior is 1 and the
method reduces to counting; a national-survey frame is dominated by
isolates carrying no resistance call at all, where both predictors are
zero. Neither supplies isolates that *differ* in zygosity at
resistance sites, which is the only configuration in which this
endpoint can be identified. That is a selection criterion, and it is
not satisfied by enlarging either frame.

**We then built the cohort that specification describes, and it was null
too.** The criterion was not invented for the purpose: v1.19 had already
fixed it, declaring itself not evaluable with "fewer than 3
heterozygous calls with P(no WT) < 0.95". Applying it to every variant
call in the project - 162 isolates carrying 157 matched resistance
calls with an assessed posterior - returns 55 heterozygous calls, **all
55 of them discordant**, in 33 isolates, every one in *ERG11*. Thirteen
of those isolates also carry a published E-test fluconazole MIC, giving
17 discordant calls across 8 patients. The discordant isolates were
never scarce; they had simply never been pooled, because each cohort
was defined by provenance rather than by the quantity the test needs.

Registered as v1.23 before the fit and reported here whichever way it
fell: Freedman-Lane p = 0.236 under patient-level sign-flipping,
delta-AIC = +1.13, and an increment coefficient of **-9.07** with a
cluster-robust standard error of 7.36 - negative, which is the opposite
of the direction buffering predicts, and under one and a half standard
errors from zero. The patient-bootstrap interval runs from about
-149,000 to +95,000 over 10,000 resamples. That interval is the result:
the increment is not weakly estimated, it is barely estimated at all.

**Two caveats belong with it rather than after it.** First, this
registration is weaker than the other two and the plan says so: the
cohort's marginal MIC distribution was visible during the feasibility
scan that motivated the section, so the design was specified by someone
who had seen those values, though no model had been fitted and no
association inspected. Second, because every call is heterozygous by
selection, `hard_het` is constant and the reduced model collapses to an
intercept; the question becomes whether P(no wild-type copy) explains
MIC among calls a hard genotype call cannot distinguish at all. Both
points were stated in the registration, before the fit.

**Selecting on discordance did not produce spread, and that is why.**
The 17 posteriors are 0.000 nine times, 0.001 once, 0.053 four times,
0.190 once and 0.262 twice: standard deviation 0.0887, maximum 0.262,
and **none above 0.30**. The outcome meanwhile spans eleven log2 units.
At the single value P = 0.000 the MICs are 0.125, 1.5, 2, 4, 96, 96,
128, 256 and 256. A criterion written to guarantee identification
selects, in practice, calls piled against zero rather than spread across
the interval - because a heterozygous call in a gene under strong
selection is usually either freshly arisen or incidental, not poised
halfway.

**The composition of those calls points at curation, not at zygosity.**
Of the 17, five are V437I, three D116E, three F126L, two K128T, and one
each of G450E, E266D, G307S and F449S. The polymorphisms this paper
already sets aside are the bulk of them: K128T and D116E carry MICs of
0.25 and 0.75, susceptible by any breakpoint, while V437I appears at
0.125, 1.5, 4, 96 and 96, which is no gradient at all. The three
highest MICs in the cohort - 256, 256 and 128 - are F126L calls sitting
at a posterior of exactly zero. So the negative point estimate is
susceptible polymorphism carriers holding the larger posteriors while
the high-MIC calls hold the smallest. A panel that matches K128T and
D116E alongside F126L cannot separate buffering from benignity at the
call level, because the heterozygous calls it finds are mostly the
benign ones.

**Three registered tests, three nulls, and all three fail upstream of
the model.** v1.18's two cohorts had no identifying variation; v1.23's
identifying variation is concentrated in polymorphisms. None of the
three is evidence that a remaining wild-type copy is phenotypically
inert - that would require a cohort in which resistance-conferring
mutations themselves occur heterozygous often enough to compare, which
no public collection we can reach supplies.

What the tests do establish is procedural: the claim was registered
three times with fixed rules, every arm was run, and every arm was
reported whichever way it fell - including the one whose cross-validated
error improved and the one whose coefficient came out backwards. What
they establish substantively is narrower than the instrument's original
pitch and should be stated as the finding rather than as a concession:
**on public data this is an annotation-correctness instrument, not a
phenotype-prediction one.** It measures when a presence-based call is
reading an allele that retains a wild-type copy - a quantity with a
measured evidence-strength gradient (rho = 0.301, permutation
p = 0.0002, isolate-clustered) - and it does not, on any cohort reachable
from here, improve fluconazole MIC prediction over counting. A reader
entitled to ask whether ploidy-awareness is worth its cost should read
this section before the calibration results, not after.

The design fault is identifiable and has been registered rather than
repaired in place. Summing P(no wild-type copy) to one value per
isolate discards the within-isolate variation that identifies the
increment, which is also why the interval above is uninformative.
`ANALYSIS_PLAN.md` v1.19 registers a call-level model with cluster-
robust inference for the C. tropicalis cohort, whose variants are not
yet called. It is registered for that cohort only: re-testing the
matched-substitution set under a design chosen after seeing this null
would be post hoc, and is not done.

### A protein language model measures substitution severity for ERG11

Two registered arms asked whether ESM-2 650M masked-marginal log-likelihood
ratios discriminate resistance-associated *ERG11* substitutions from the rest,
and both returned null (v1.28, v1.30). That was an error in how the question was
posed rather than a property of the model. FungAMR's confidence-strength-3 rows
for *C. albicans* *ERG11* are a deep-mutational-scanning panel: 3,819
substitutions against each of six azoles, every row carrying a continuous
selection coefficient, parseable in 22,914 of 22,914 rows and spanning -1.122 to
+0.645. The binary label both earlier arms used is essentially the **sign** of
that number, with 95.0% sign agreement and a median of +0.145 for the resistance
label against -0.351 for sensitivity. Both arms therefore thresholded a
quantitative measurement and pooled six drugs into one label.

v1.31 was registered against the continuous coefficient before any correlation
was computed, reusing the v1.28 scores unchanged -- no re-scoring, no model
change, no revisited filtering. Because substitution effects are dominated by
which position is mutated, the registered primary is the **within-position**
Spearman correlation, computed after removing per-position means from both
variables and retaining positions with at least three substitutions.

**The registered signal threshold was met in six of six drugs, where four were
required** (Table S-ESM). Within-position rho was +0.3968 for clotrimazole
(bootstrap 95% CI +0.3677 to +0.4244), +0.3857 fluconazole, +0.3825
isavuconazole, +0.3843 itraconazole, +0.3616 posaconazole and +0.3562
voriconazole (CI +0.3259 to +0.3858). A leave-one-out residue-identity baseline
reached +0.2784 to +0.3326, and the ESM advantage over it excluded zero in all
six drugs, with difference CIs from +0.0263 to +0.0961 up to +0.0506 to +0.1112.
A label-shuffled control gave +0.0005, inside the pre-committed +/-0.03.

Two faults in our own control were found and fixed before this was reported, and
both had favoured ESM. The first baseline was fitted on the coefficients it was
then correlated against, reading +0.4871 and beating ESM -- which under the
registered rule would have returned UNINFORMATIVE. The second computed identity
on one drug and compared it against ESM's best drug, with no test that the gap
exceeded noise. Both are recorded in `data/validation/ANALYSIS_DEVIATIONS.md`.

**Within-position rho exceeded the raw correlation in every drug**, which is the
opposite of the registration's stated expectation: position was masking the
signal rather than inflating it. The nearest published comparator (Harrison
*et al.*, *PLoS Genet* 22(3):e1012091, 2026) predicts a binarised MIC >= 8
endpoint for fluconazole alone from Rosetta `cartesian_ddg` features with
XGBoost, reports no baseline comparison, performs no within-position analysis,
and states that none of its models is highly accurate. Its top-site claim is
pooled across sites and so cannot separate a site effect from a within-site one.

This is a methods result on an external database and makes **no claim about any
isolate in this study**. What it establishes is that the severity half of a
severity-by-zygosity composite is measurable, which is a precondition for the
composite and not the composite itself.

## Discussion

mycoamr's contribution is a measurement instrument, not a new
algorithm or database: calibrated genotype/LOH posteriors joined into
`P(no wild-type copy)`, inside an importable, provenance-carrying
library with primary R parity. What that instrument measures is not a
refinement of what existing representations already report. On
synthetic pairs the two standard representations fail in opposite
directions and neither is informative: presence-only scores cis pairs
at 0.000 and trans at 1.000, hard genotype thresholds score cis at
1.000 and trans at 0.000, and each is a constant rather than a
detector. The joint quantity is the only one correct in both (0.999
and 0.992), and where phase cannot be resolved it is at chance with
everything else (0.497), which is the boundary of the claim rather
than a caveat on it. The manuscript's evidence is ordered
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
aneuploidy/CNV inference (per-site dosage only), and the per-site dosage
label does not identify copy number above diploid -- measured, not assumed,
in `data/validation/extended_dosage_calibration.md`; tolerance not
modelled (Scott SMG endpoint handled separately and executed per its
frozen protocol; see Results); promoter/non-coding variants recognised but not
interpreted; phase limited to fragment length; LOH vs coverage-gap
ambiguity without a coverage track; cohort n = 10 series is
underpowered for the primary endpoint (80% power only at a mean
sample ρ ≈ 0.75 by design sensitivity), and the combined n = 12
analysis including McTaggart (whose endpoints fall below the 95%
coverage rule for genome-wide LOH totals) is null as pre-registered
expectation allowed.

**This endpoint cannot be rescued from public data, and we state the
ceiling rather than leave it to be inferred.** A structural survey of the
public archive on 2026-12-18 — querying ENA for every *C. albicans* WGS
run and resolving series by subject and collection date rather than by
strain name, which is what a name-based join cannot do
(`examples/serial_cohort_sweep.py`; 4,516 runs across 192 studies, 58 with
more than one collection date) — returns subject-resolved serial sets in
exactly one study, PRJNA926612 (47 child subjects with at least two
visits, 146 paired runs). That cohort is nonetheless unusable for this
endpoint: its companion susceptibility report gives fluconazole MICs of
0.25–1 mg/L with 100% of 114 *C. albicans* isolates susceptible
(Alkhars et al. 2023), so the outcome does not vary, which is the Scott defect
again. A serial design requires both terms to move, and across the
archive there is essentially no further *C. albicans* material in which
the MIC does. The realistic ceiling is the 12 registered series plus
three non-blind Coste 2007 groups, against the ~36 series the hard-count
endpoint needs at the observed effect; the Coste groups are excluded from
the primary because their genotypes and MICs were already inspected, the
source authors published the association themselves, and zygosity there is
confounded with group (ANALYSIS_PLAN.md v1.8, v1.9). Closing this gap is a
data-collection problem — it needs serial isolates with primary MIC
measurement — and not an analysis one.

**What the LOH concentration result does and does not change.** The
spatial concentration of recurrent LOH is the strongest result here
and the one we were least entitled to expect: control 1 was registered
to ask whether recurrently polymorphic windows are *more* numerous
than chance, and they are a third to two-fifths fewer (33% to 40%
below the null means), beneath the minimum of 10,000 permutations
under each of eight null models. Read conservatively it says that
heterozygosity is lost in preferred places rather than uniformly,
which is a statement about genome architecture and not about
resistance. Where those places are is now partly measured: not the
annotated repeats or the centromeres, and least of all the MRS
recombination hotspot, the most LOH-poor class tested (0.96% against
10.78%); the one positive feature is telomere-proximal, at 22% against
10% and higher in every isolate. That narrows the architecture claim without identifying its mechanism:
the end-proximal LOH tracts are internal rather than running from the
telomere, so whole-arm loss or break-induced replication is not the
explanation either; the telomere-proximal elevation replicates in 88
independent runs; and the independent-species prediction was registered in
advance (plan v1.21) rather than suggested by the result, **and it did not
confirm** (burden +0.044, Holm p = 1.0 under both nulls), so the
architecture claim rests on one species. Its interest for this work is conditional and we state the
condition: *if* LOH recurs at preferred locations, then whether a
given resistance locus ever loses its wild-type copy is partly a
property of where that locus sits, not only of how strongly the drug
selects. That would make buffering status partly predictable from the
reference genome before any isolate is sequenced, and it is a testable
claim rather than a demonstrated one: a window's cross-run LOH frequency, measured in the atlas, should
predict how often a resistance locus lying in that window is found
homozygous in a cohort the atlas did not see. We state it that way
rather than by contrasting polymorphic against non-polymorphic
windows: a polymorphic window has an intermediate LOH rate by
construction, so the non-polymorphic comparator pools windows that are
almost never lost with windows that are almost always lost, and no
direction follows from that contrast. We built that test and could not run it. Every resistance locus
observed in the serial cohorts falls inside a single 10 kb atlas
window: 14 distinct positions spanning about 1 kb of ERG11 in the Ford
cohort, and 15 across the combined cohort. The predictor therefore has
no variance, and the difference of zero the test returns records an
empty comparison rather than a failed prediction
(`data/validation/loh_architecture/`). This also supplies the mundane
reason the registered panel-enrichment control was unsupported at
Holm-adjusted 1.0: with observations in one window there is nothing
for an enrichment test to resolve. Deciding the question needs two things we do not have together: a
cohort carrying resistance variants in several genes at once, and an
LOH atlas built on the same assembly as that cohort. The C. tropicalis
cohort supplies the first, and the second is now registered rather
than absent: plan v1.16 registers a C. tropicalis LOH atlas on
ASM633v3 --- the same assembly the cohort is called against --- with
the architecture test's three-way decision rule fixed in advance, and
v1.20 registers its design sensitivity before any result exists.
**That test has now been run, once, on the completed atlas, and is not
evaluable.** The atlas side is adequate --- 34 runs across 34 distinct
studies, no run shared with the cohort --- but across 83 isolates the cohort
carries covered resistance loci at only two distinct positions, falling in
**one** 10-kb atlas window against the registered floor of three. The primary
difference of 0.0, with identical mean atlas frequencies of 0.0294 inside and
outside LOH, is the degenerate value a comparison returns when both arms are
the same window; v1.16 fixed in advance that this outcome is declared and not
reported as a null, because the *C. albicans* attempt met it first. So the
architecture question is undecided on two cohorts rather than one, and we
claim nothing either way. Deciding it needs a cohort whose isolates carry
resistance variants across several genes, which neither the Ford serial
cohort nor the Keighley survey supplies. For any pairing across assemblies the
script refuses rather than reporting the empty result it would produce. Both
are properties of the available data and not of the method. The result meanwhile
remains post hoc, in a direction we did not register, with the repeat
and mappability caveats recorded in Results. It is offered as a
hypothesis the instrument makes addressable, not as support for the
buffering thesis.

The cross-sectional endpoint does not escape this, and we tested that
rather than assuming it. Unbuffered count against log2 MIC needs only
isolates with variable MICs, not pairs, so it has a weaker data
requirement by design and might have admitted an independent replication
where the serial primary could not. It does not
(`examples/cross_sectional_mic_sweep.py`, with a per-study verdict in
`data/validation/cross_sectional_mic_sweep/verdict.md`). ENA carries no
susceptibility field at all — none of the 196 returnable fields for a run
is an MIC or antifungal column — so MICs exist only inside publications
and every candidate must be mined by hand. Of the 28 *C. albicans* WGS
studies holding 40 or more isolates, 26 are ruled out and 2 remain
unresolved on uninformative titles: 8 are laboratory-evolved adaptor
panels and 6 engineered strain sets, which have MIC spread but are not
independent clinical isolates; others have no susceptibility testing at
all, no per-isolate MIC, or sibling colonies from one bloodstream
population rather than independent isolates; the largest candidate of all,
a 378-isolate genome-wide association study of drug responses, is
unpublished and deposited no phenotype attributes. Meanwhile the one
panel with tabulated per-isolate fluconazole MICs spanning 16 to
>256 mg/L phenotyped 27 isolates and sequenced 7, and every isolate in it
is azole-resistant, so the susceptible half of the axis is missing.

The cause is biological rather than archival, which is why it constrains
future work and not merely this manuscript. Fluconazole resistance is
rare in unselected *C. albicans*, so a survey large enough to sequence
widely reports near-complete susceptibility and has no spread to
correlate against — two independent cohorts here, 158 isolates between
them, are 100% susceptible — while a study built around resistant
isolates is both small and conditioned on the outcome. Many sequenced
isolates and variable MICs are anti-correlated in the public record. Our
expectation that the weaker design requirement would be the easier one to
satisfy was wrong: it is weaker in design and harder in practice, and
both endpoints now need susceptibility testing commissioned alongside
sequencing rather than recovered from the archive (ANALYSIS_PLAN.md
v1.10).

Scott et al. do not rescue
that endpoint: MIC is invariant there (100/101 at MIC50 0.5 mg/L),
so Scott is a separate tolerance (SMG) replication whose
per-variant primary endpoint is signed but uninterpretable, its exposure
sitting at the numerical floor (Results); the
bulk replication verifies transcription only, and the per-variant
result does not rescue or reinterpret the Ford MIC endpoint. There is likewise no direct head-to-head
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
under v1.5 were called (26/26) and the endpoint executed on all 26:
its own pre-registered stratum audit declares it untestable (17,327
strata from 26 isolates are not independent units;
`data/validation/matched_substitution.md`). The Scott *ERG251* W145\* label
is scored as the isolate-120 truth case (heterozygous, panel-novel;
Results), outside the 18-combination FungAMR truth subset. Intervals on
single-digit denominators remain wide and are reported with their counts.

### The mechanism this instrument assumes has been tested experimentally

The quantity `P(no wild-type copy)` is only worth measuring if losing the
wild-type copy matters, and that premise has been tested directly by allele
replacement in diploid *Candida* — not by us, and not in this paper. Four
published series bear on it, and they agree.

In *C. albicans*, Coste *et al.* (2006) recovered hyperactive *TAC1* alleles
from resistant isolates and reported that "Both hyperactive alleles TAC1-5 and
TAC1-7 were codominant with wild-type alleles and conferred hyperactive
phenotypes only when homozygous" — a wild-type copy masking a gain-of-function
allele, which is the buffering premise stated as a result. Heilmann *et al.*
(2010) engineered the reciprocal experiment at *UPC2*: replacing one allele
with *UPC2*^A643T^ "resulted in *ERG11* overexpression and increased
fluconazole resistance, which was further elevated when the A643T mutation was
also introduced into the second *UPC2* allele", and they draw the selective
consequence explicitly — "a change from heterozygosity to homozygosity for the
mutated allele confers a selective advantage in the presence of the drug".
Dunkel *et al.* (2008) found the same at *MRR1* and stated it as their
conclusion: the majority of overexpressing strains "had become homozygous for
the mutated *MRR1* alleles, demonstrating that the increased resistance level
conferred by two gain-of-function alleles provides sufficient advantage to
select for the loss of heterozygosity in the presence of fluconazole both in
vitro and within the host".

The most direct test is the most recent. Hartuis *et al.* (2024) used CRISPR-Cas9
in *C. parapsilosis* to build heterozygous and homozygous versions of seven
substitutions across *ERG11*, *ERG3*, *MRR1* and *TAC1* in two genetic
backgrounds, specifically "to gain further insights into ... the influence of
allelic dosage to antifungal resistance". Their result was uniform:
"Homozygous mutants displayed higher fluconazole MIC than their heterozygous
relatives, whatever the SNP and the genetic background considered", with up to
a ">170 fold-MIC increase for the homozygous mutant".

The same gradient appears in clinical isolates where no one engineered
anything. Kim *et al.* (2022) followed a persistent *C. parapsilosis* lineage
and found that two isolates carrying heterozygous *MRR1* S614P had a
fluconazole MIC of 16 mg/L while ten carrying it homozygously had 64 to
>256 mg/L — a ten-against-two comparison within one clonal background, with
the homozygotes appearing later and under drug exposure.

Two of these also report *how* functional homozygosity arises, and it is not
only recombination. Coste *et al.* found that loss of *TAC1* heterozygosity
"can occur by recombination between portions of chromosome 5 or by chromosome
5 duplication", and Dunkel *et al.* obtained "evidence for complete loss of one
chromosome and duplication of the chromosome containing the mutated *MRR1*
allele". A chromosome-level gain changes allele dosage while leaving the
genotype call unchanged, which is why copy number at the resistance locus's
chromosome is a covariate in the analysis registered here rather than an
afterthought.

None of this is validation of mycoamr. It is validation of the premise that
makes the measurement meaningful, obtained independently and before it, and it
sets the boundary of what remains unshown: that a *probabilistic* treatment of
zygosity predicts MIC better than the binary one these papers used.

### Why the cohorts do not exist: a structural anticorrelation, not bad luck

Five registered cohort tests have now failed upstream of their models (v1.7,
v1.18, v1.19, v1.23, v1.24). Reporting them as five separate disappointments
would understate what they jointly show, because they fail for one reason that
can be stated precisely.

A test of this quantity needs two things at once: isolates that **retain
heterozygosity** at a resistance locus, and an outcome that **varies**. Across
the public archive these are anticorrelated:

| cohort | retains heterozygosity | outcome varies |
|---|---|---|
| CHIF-NET, Gong 2023 (n = 48) | **no** — 36 of 48 at zero reference reads, depths 87–155x | **yes** — ten two-fold dilutions of fluconazole MIC |
| Bloodstream survey, Scott 2026 (n = 101) | **yes** — 0.3–0.65% heterozygous positions, mean 0.45% | **no** — 100 of 101 at fluconazole MIC50 0.5 |

The mechanism is the sampling process rather than chance. An isolate enters a
resistance study *because* it is resistant, and by that point loss of
heterozygosity at the target has usually completed, so the predictor is
invariant. An isolate enters a surveillance or population study without regard
to phenotype, and is therefore almost always susceptible, so the outcome is
invariant. **The buffered intermediate state this instrument measures is
precisely the state that public sequencing under-samples, and it is
under-sampled for a structural reason.**

This is not an untested conjecture about the archive. All 646 ENA
*C. albicans* studies were swept (2,449 eligible runs at draw time) and yielded
essentially no further serial material with varying fluconazole MICs. Of the
specific candidates: the SENTRY surveillance collection deposited no reads at
all and sequenced five isolates drawn entirely from the non-susceptible tail; a
146-run paediatric oral series (PRJNA926612) resolves to 47 subjects with
repeat visits but its companion susceptibility paper reports 0.25–1 ug/mL,
100% susceptible, in aggregate only, with no isolate-to-accession mapping; and
a catheter-biofilm collection is susceptible by standard methods and resistant
in urine, so MIC there is not a property of the genotype.

A cohort that would satisfy the design needs isolates sampled without reference
to resistance phenotype, primary MIC measured per isolate and mapped to
accessions, sufficient azole exposure in the source population for the MIC
distribution to have a tail, and heterozygosity retained at a resistance locus
in at least five isolates. The first and third requirements are in tension with
each other, and that tension is the difficulty. **Such a cohort is a collection
protocol, not a database query**, which is why we state this as a boundary on
what public data can answer rather than as a question still open to searching.

## Limitations

**Nothing in this paper is validated experimentally.** No
allele-replacement, isogenic or transformant series was built here. Every
claim is an inference from sequence to phenotype, and the distinction that
matters is between the premise and the instrument. The premise — that a
heterozygous resistance allele is buffered by its wild-type homologue — has
been tested directly by others, in both *C. albicans* and *C. parapsilosis*,
by exactly the experiment this work does not perform: construct the
heterozygote and the homozygote in a common background and measure each
(Discussion; Coste et al. 2006; Heilmann et al. 2010; Hartuis et al. 2024).
**The instrument has not been.** That a probabilistic treatment of zygosity
predicts MIC better than the binary one those papers used is the claim this
paper advances, and no controlled genetics bears on it; its calibration rests
on concordance with recorded MICs. A reader should treat the method as a
hypothesis generator, and should note that every experimental series cited
here used a binary het/hom contrast, which is the comparator the method claims
to improve on rather than evidence that it does.

**The posterior is robust to caller choice; the site set is not.** The
preceding robustness check is bounded in a way that matters more than the check
itself. Two callers agree closely about the posterior *where both call a site*,
and disagree substantially about *which sites to call*: **17,295 sites — 23.0%
of bcftools' biallelic SNV calls on SC5314 — are absent from freebayes'
output, and 4,995 (8.0%) are absent the other way.** The registration excluded
private sites from the primary for a sound reason, since a site one caller never
emits has no posterior to compare, but the consequence for a user is real: swap
caller and the quantity scored at each shared position barely moves, while the
set of positions scored at all changes by roughly a fifth. The robustness
claimed here is therefore a property of the measurement and not of the pipeline
that feeds it, and anyone relying on genome-wide counts rather than on a named
locus should treat caller choice as a variable. This is flagged, not resolved.

**The priors are fixed, not fitted.** `p_no_wild_type_copy` carries
`priors=(0.6, 0.3, 0.1)` over the three genotype states and
`loh_residual_het=0.02`, and both are constants chosen a priori rather than
estimated from any cohort here. The zygosity windows come from one source —
the two shipped presets are both `scott2025`, with `hom_ref <= 0.05` — so the
allele-fraction thresholds that decide every call trace to a single published
protocol rather than to a per-dataset calibration. A dataset whose depth,
error profile or contamination differs from that protocol's would need the
windows re-derived, and the package does not do this automatically. The
sensitivity of the headline metric to these constants is reported for the grid
that was run and is not a proof of robustness outside it.

**Denominators are small and several endpoints are untestable.** The complete
truth set evaluates 14 rows. Conflicts that the zygosity rule resolves
numbered two labels when the rule was written and three once DSY348 was
called. The v1.5 matched-substitution endpoint executed on all 26 registered
isolates and its own pre-registered audit then declared it untestable, because
17,327 strata drawn from 26 isolates are not independent units. Intervals on
single-digit denominators are wide, are reported with their counts throughout,
and should not be read as estimates of population performance.

**Calling is reference-based and single-reference.** One assembly per species,
no pangenome, no graph. Variants in sequence absent from the reference are
invisible, and copy-number and aneuploidy are inferred from relative depth
rather than resolved. This matters directly for the buffering thesis: a
chromosome-level gain changes allele dosage without changing the genotype
call, and the depth covariate used to detect it is a blunt instrument.
Structural rearrangement at a resistance locus would be missed entirely.

**MIC is a proxy for the thing clinicians care about.** No outcome data —
treatment response, persistence, mortality — enters anywhere in this paper.
Breakpoint-based interpretation inherits every limitation of the breakpoints
themselves, and the cohorts used here were assembled for surveillance or for
mechanism studies, not sampled to represent any patient population.

**The thesis applies to diploids, and to amplified loci only in one
direction.** Buffering requires a second copy, so the argument does not extend
to *C. auris*, *C. glabrata*, *A. fumigatus* or *Cryptococcus neoformans*,
which are haploid, and the tool's ploidy-aware machinery reduces to
conventional annotation for them. Above two copies the machinery now runs, but
asymmetrically: Results (Amplified loci) finds that at a supplied copy number
it detects a retained wild-type copy almost perfectly and confirms that none
remains at 0.77 to 0.87 at eight copies, so an amplified locus can be reported
as buffered with confidence and should not be reported as unbuffered on this
evidence alone -- the reading an amplified resistant isolate most invites is
the one the calibration least supports. The copy number must also be supplied
from depth and rounded to nearest unless the caller is known to run low;
underestimating it is the one error in these calibrations that additional
sequencing makes worse rather than better, and a systematically low caller is
the only factor tested here that moves the dangerous error distinguishably,
raising it by up to 0.0146. Within diploids the
evidence is concentrated in *C. albicans* and *C. tropicalis*; *C.
parapsilosis* enters only through re-analysis of published zygosity, and *C.
dubliniensis* and hemizygous-*ERG11* backgrounds were not examined at all.

**The fourth registered cohort test returned NOT EVALUABLE, by one isolate.**
The v1.24 allele-dosage analysis of the CHIF-NET cohort has since been run, once,
on all 48 isolates with its registered seed and 10,000 permutations. Its
registered floor was five calls with P(no wild-type copy) < 0.95; the cohort
produced **four**. Every other floor cleared: 48 of 48 isolates called against a
minimum of 30, and MIC strata of 20 resistant, 17 dose-dependent and 11
susceptible against a minimum of three.

Neither threshold was moved. Four against a required five converts this to a
running test with a one-character edit that would not appear in the output, and
both the count and the 0.95 cut were fixed before any genotype in this cohort
existed. The hypothesis is therefore neither supported nor refuted by it.

The saturation is a property of the cohort rather than of the calling, inspected
only after the verdict: 42 of 48 isolates sit at allele fraction >= 0.98 and 36
have **exactly zero reference reads** at the *ERG11* call, at depths of 87 to
155. The four heterozygous calls are unambiguous rather than marginal, with
P(no wild-type copy) = 0.0000 at allele fractions 0.287 to 0.562. Three of those
four are susceptible while carrying a functionally-supported resistance
substitution, which is the configuration the buffering hypothesis predicts, and
the fourth is resistant at 128 ug/mL, which it does not explain. Four
observations with one contrary are not evidence and are not offered as any; a
registered floor of five exists precisely so that four cannot be written up as a
trend.

**Some analyses cannot be re-run from a clean clone.** Reference genomes and
intermediate VCFs — 21 to 94 MB per directory — are deliberately not carried
in the repository, so `capability_cases.py`, `compare_fungar_expansion.py` and
`classify_ctropicalis_ends.py` need their inputs regenerated before they will
run. Each directory now records which accessions to fetch and what is tracked
in their place, and the per-case reports carry the database version, declared
ploidy and zygosity windows behind every published number. Regenerating them
takes hours per accession. One aggregate output, `capability_cases.json`, did
not name its own inputs, unlike the project's other validation artifacts; it now
records the path, size and SHA-256 of all four VCFs behind each pair, which
cannot reproduce inputs the repository does not carry but does let a regenerated
copy be checked against the bytes the published numbers came from. Closing that
gap exposed a second one: `capability_cases.py` could not be run at all. Its
constructed trans example built a stub phase report with a `compound` attribute,
while `transitions.phase_for` reads `compound_genes` -- a rename that removed a
`getattr` fallback, itself a documented fix for an earlier silent bug, and broke
this caller without any test noticing, since examples sit outside the gate and
the artifact was already on disk. The stub is now built from the library's own
`PhaseReport` and `CompoundHet`, so a further rename fails loudly; rebuilding it
reproduces every previously published value in that artifact unchanged.

## Acknowledgements / Funding / Competing interests / Contributions

Acknowledgements: none. Funding: no specific funding was received
for this work. Competing interests: the author declares no competing
interests.

**Ethics and data provenance:** every isolate analysed here was cultured
from a person, and every sequencing run was already public in ENA or the
SRA before this study read it. No human subjects were recruited,
consented, sampled or contacted, and no new sequencing was performed;
this is a secondary analysis of deposited microbial genome data. Ethical
approval for the collection of each isolate rests with the original
depositing study under that study's own institutional review, and is
documented in that study's publication; no separate approval was sought,
on the judgement that secondary analysis of already-public,
de-identified microbial sequence data is not human-subjects research.
The analysed genome is *C. albicans*: variants are called against a
*C. albicans* reference, so host reads largely fail to map and are not
analysed, and the derived quantities (allele fractions, zygosity
posteriors, fungal LOH tracts) carry no human genotype. No attempt was
made to re-identify any subject or to link archive identifiers to
external sources, and no raw reads are redistributed. Cohort-by-cohort
provenance, including the surveyed-then-excluded mother-infant cohort
PRJNA926612, is in `docs/DATA_PROVENANCE_AND_ETHICS.md`. Author contributions: H.S. conceived and designed the
study, developed the software, performed the analyses, interpreted
the results, and wrote the manuscript.

## References
- Ford CG et al. (2015) *eLife* — LOH and acquired fluconazole resistance in serial *C. albicans* isolates. doi:10.7554/eLife.00662
- Scott et al. (2026) *Microbial Genomics* 12(2) — serial bloodstream isolates, LOH/aneuploidy, ERG251 tolerance. doi:10.1099/mgen.0.001659
- Vande Zande P et al. (2024) *PLoS Pathogens* — stepwise CNV then KSR1 LOH. doi:10.1371/journal.ppat.1012497
- Després PC et al. (2025) *Genetics* — allele-specific CRISPR induction of LOH. doi:10.1093/genetics/iyaf154
- Gador-Whyte et al. (2026) *Microbial Genomics* 12(5):001710 — fungal AMR databases/tools review.
- FUNGAR (2026) *BMC Bioinformatics*. doi:10.1186/s12859-026-06636-4
- Bergin S et al. (2023) *bioRxiv* 2023.12.13.571446 — preprint of the above. Cited only for the GWAS methods, which treat heterozygous and homozygous variants alike as present; in the published version the GWAS moved to supplementary material. **Preprint, not peer reviewed.** doi:10.1101/2023.12.13.571446
- Bergin S, Doorley LA, Rybak JM, Wolfe KH, Butler G, Cuomo CA, Rogers PD (2024) *Antimicrobial Agents and Chemotherapy* 68(6):e01619-23 — 42 clinical *C. parapsilosis* isolates; per-isolate fluconazole MICs and variant zygosity in Table 1 ("Homozygous variants are shown in bold"); CDR1B copy-number variation. doi:10.1128/aac.01619-23
- Coste A, Turner V, Ischer F, Morschhäuser J, Forche A, Selmecki A, Berman J, Bille J, Sanglard D (2006) *Genetics* 172(4):2139-2156 — hyperactive *TAC1* alleles are "codominant with wild-type alleles" and confer hyperactivity "only when homozygous"; loss of *TAC1* heterozygosity occurs by recombination on chromosome 5 or by chromosome 5 duplication. Read from source 2026-12-25. doi:10.1534/genetics.105.054767
- Dunkel N, Blaß J, Rogers PD, Morschhäuser J (2008) *Molecular Microbiology* 69(4):827-840 — *MRR1* gain-of-function followed by loss of heterozygosity; two mutated alleles "provide sufficient advantage to select for the loss of heterozygosity in the presence of fluconazole both in vitro and within the host", including by chromosome duplication. Read from source 2026-12-25. doi:10.1111/j.1365-2958.2008.06309.x
- Gong J, Chen X-F, Fan X, Xu J, Zhang H, Li R-Y, Chen SC-A, Kong F, Zhang S, Sun Z-Y, Kang M, Liao K, Guo D-W, Wan Z, Hu Z-D, Chu Y-Z, Zhao H-M, Zou G-L, Shen C, Geng Y-Y, Wu W-W, Wang H, Zhao F, Lu X, He L-H, Liu G-M, Xu Y-C, Zhang J-Z, Xiao M (2023) *Microbiology Spectrum* 11(1):e03807-22 — 370 CHIF-NET *C. albicans* isolates with CLSI broth-microdilution MICs for nine antifungals and substitutions in twelve resistance-associated genes (Supplementary Table S1), analysed beside 181 published genomes. Cited for its LOH methods, which classify every site as homozygous-reference, heterozygous or homozygous-nonreference across 741,793 sites in 551 isolates on a fixed 0.15–0.85 allele-frequency window, and for the absence of zygosity from the resistance-allele table. doi:10.1128/spectrum.03807-22
- Hartuis S, Ourliac-Garnier I, Robert E, Albassier M, Duchesne L, Morio F et al. (2024) *Antimicrobial Agents and Chemotherapy* 68(6):e00022-24 — CRISPR-Cas9 heterozygous and homozygous mutants of seven substitutions in *ERG11*, *ERG3*, *MRR1* and *TAC1* across two *C. parapsilosis* backgrounds, built to assess "the influence of allelic dosage"; homozygotes exceeded heterozygotes for every SNP in both backgrounds, up to ">170 fold-MIC increase". Read from source 2026-12-25. doi:10.1128/aac.00022-24
- Heilmann CJ, Schneider S, Barker KS, Rogers PD, Morschhäuser J (2010) *Antimicrobial Agents and Chemotherapy* 54(1):353-359 — *UPC2* A643T raises fluconazole resistance from one allele and "further elevated" from two; a change from heterozygosity to homozygosity "confers a selective advantage in the presence of the drug". Read from source 2026-12-25. doi:10.1128/AAC.01102-09
- Jay A, Bédard C, Pageau A, Gagnon-Arsenault I, Bautista C, Kus JV, McTaggart L, Dingle TC, Shokoples S, De Luca DG, Bharat A, Dufresne PJ, Fijarczyk A, Landry CR (2026) *bioRxiv* — population genomics of 1,153 *C. albicans* isolates; per-isolate MICs for six antifungals, descriptive zygosity and gene-level LOH overlap for 49 substitutions, zygosity excluded from the predictive models. Posted 29 October 2026. **Preprint, not peer reviewed.** doi:10.64898/2026.10.28.762049
- Kim TY, Huh HJ, Lee GY, Choi MJ, Yu HJ, Cho SY, Chang YS, Kim W-B, Lee S-Y, Shin JH (2022) *Antimicrobial Agents and Chemotherapy* 66(11):e00889-22 — persistent *C. parapsilosis* lineage in which two isolates with heterozygous *MRR1* S614P had fluconazole MIC 16 mg/L and ten with it homozygously had 64 to >256 mg/L. Read from source 2026-12-25. doi:10.1128/aac.00889-22

**Supplementary Table S4. Top retained recurrent atlas windows** (after
withholding 27 mappability-suspect windows, listed in
`data/atlas_merged/atlas_mappability_suspect_windows.tsv`): NC_032091.1:
1530000-1540000 (rate 0.654, 53/81) is the highest retained window; no
retained window reaches >=70% LOH. Next: NC_032091.1:1520000-1530000 and
1730000-1740000 (0.605, 49/81), NC_032096.1:2150000-2160000 (0.605, 49/81).
Top panel-overlapping retained windows: NC_032091.1:1330000-1340000
(0.469, MRR1), NC_032091.1:1040000-1050000 (0.370, CDR2),
NC_032091.1:1050000-1060000 (0.358, CDR2). Full lists in
`data/atlas_merged/atlas_recurrent_windows.tsv` (1,405 retained of 1,432).

**Supplementary Table S5. *ERG251* variants in the four batch4 isolates**
(`data/validation/missed_calls_benchmark.json`): identical pattern in all
four (R310Q hom-alt AD 0,56-83; non-coding hom-alt 0,62-83; S14N het
ref 20-52/alt 20-46; P(LOH) ~1e-35 at the locus in every isolate).
Shared-background polymorphisms, not the Scott tolerance-driving W145*
allele (pending VCF); *ERG251* has no FungAMR rows and is reported as
novel throughout.


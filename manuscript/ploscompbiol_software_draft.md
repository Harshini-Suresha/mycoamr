# mycoamr: a ploidy-aware probabilistic library for annotating antimicrobial-resistance variants in fungi

**Target:** PLOS Computational Biology, **Software** article.
**Structure** follows the journal's Software section order and the worked
precedent of Legrand et al. (2026), *pyhgf*, PLOS Comput Biol 22(6): e1014340.

> DRAFTING NOTE, to be deleted before submission. Every number below is quoted
> from a committed artifact in this repository and the artifact is named beside
> it. Any figure not yet measured is marked **[PENDING]** and must either be
> measured or cut — it must not be softened into prose. The capability-gap
> measurement of MycoSNP-NF and snippy is currently pending.

---

## Abstract

*(target <= 300 words, no citations; ends with the repository URL)*

Most human fungal pathogens are diploid or polyploid, and several are
obligately heterozygous: *Candida albicans* carries several heterozygous
single-nucleotide variants per kilobase as its normal state. A resistance
mutation there is not simply present or absent. On one homologue with a
wild-type copy on the other, that copy can buffer it; once the wild-type copy
is lost, through loss of heterozygosity or a second hit in trans, it cannot. Existing annotation tools report
presence or absence and discard the zygosity, allele fraction and phase that
decide which situation holds, because they inherit representations designed
for haploid bacterial genomes.

We present mycoamr, a library that keeps that information and reasons about it
probabilistically. From a called VCF it computes a calibrated per-variant
genotype posterior, a hidden Markov model posterior over loss of heterozygosity,
and a joint quantity we call P(no wild-type copy), decomposed into
homozygous-alternate and trans components under an explicit block-switch model.
It ships as Python and R packages over a shared implementation, reads standard
VCF, and needs no re-calling of existing data.

Across 81 *C. albicans* isolates and 7,141 resistance-gene calls, 68.6% of
those calls are heterozygous (95% CI 64.8-72.4%), so the discarded information
exists for roughly two calls in three. The posteriors are calibrated rather
than merely plausible: simulation-based calibration gives a uniform probability
integral transform over 36,000 windows, and the genotype posterior agrees with
an orthogonal caller to an expected calibration error of 0.003-0.011.

From read-backed pairs we also measure how fast phase itself becomes
unknowable: a block-switch probability of 0.0271 per heterozygous-site step.
Two nearby heterozygous resistance variants in one gene are therefore in cis,
leaving a wild-type copy, about 97% of the time at 300 bp.

mycoamr installs with `pip install mycoamr`. Source code, documentation and
the analyses reproducing every figure are at
https://github.com/Harshini-Suresha/mycoamr.

---

## Author summary

*(PLOS requires 150-200 words, non-technical, first person)*

Fungal infections that no longer respond to antifungal drugs are a growing
clinical problem. When we sequence a fungus to find out why, we look for
mutations known to cause resistance. But most fungi that infect people carry
two copies of their genome, not one, and the tools we use to interpret those
sequences were built for bacteria, which carry a single copy. Those tools
answer only whether a mutation is there. For a two-copy organism that is the
wrong question: a resistance mutation on one copy may be masked by a healthy
copy on the other, while the same mutation becomes consequential once the
healthy copy is lost.

We built mycoamr to ask the better question. It takes the output a laboratory
already produces and estimates, with an honest statement of uncertainty, the
probability that no healthy copy of a gene remains. We show that these
probabilities are trustworthy by testing them against simulations where the
answer is known and against a second, independent analysis of real clinical
isolates. The software is free, open and available for both Python and R.

---

## 1 Introduction

*(the gap in available tooling, as pyhgf frames it)*

- Fungal AMR is a growing clinical problem; sequencing-based interpretation is
  routine.
- The organisms are diploid or polyploid. *C. albicans* is obligately
  heterozygous, 3.2-9.9 het SNPs/kb.
- Consequence: presence/absence is not the decision-relevant quantity.
  The quantity is whether a wild-type copy survives.
- Existing tools (FUNGAR, ChroQueTas, TheiaEuk, MycoSNP-NF, Pathogenwatch,
  FunResDB) take reads/assemblies/VCFs and emit presence/absence. **Table 1**
  records, per tool and from primary sources, whether heterozygosity, allele
  fraction, phase, LOH state and a calibrated posterior survive. **[PENDING:
  the MycoSNP-NF and snippy rows are being measured by direct execution; until
  that lands they are stated from configuration only, and the table must say
  so.]**
- What is missing is not another caller but a *representation*: a layer that
  consumes an ordinary VCF and preserves what ploidy makes meaningful.
- We present mycoamr and, following the standard for a software contribution,
  demonstrate that its posteriors are calibrated rather than merely produced.

## 2 Design and implementation

### 2.1 Computational framework

The three quantities and how they compose:

1. **Genotype posterior.** Beta-binomial over {hom-ref, het, hom-alt} from
   reference and alternate depth, with an explicit error rate and
   concentration. Defaults: priors (0.6, 0.3, 0.1), error_rate 0.01,
   concentration 20.0 (`src/mycoamr/zygosity/`).
2. **LOH posterior.** Hidden Markov model along each contig over
   heterozygous-call density in windows. LOH is the *absence* of heterozygous
   calls, not the presence of homozygous ones — a distinction the
   implementation enforces, and the reason a naive homozygosity scan
   misidentifies tracts.
3. **P(no wild-type copy).** Joint over the above plus partner variants in the
   same gene, decomposed as `hom_alt_component + trans_component`. The trans
   term uses a block-switch model
   `P(trans) = asymptote * (1 - (1-2q)**steps * exp(-2d/block_bp))`
   with `trans_switch_q = 0.0271` per het-site step, measured rather than
   assumed (`data/validation/buffering_calibration.md`), falling back to the
   large-separation asymptote 0.5 when phase is unresolved.

Design commitments worth stating because they are what makes the library
usable rather than merely correct:

- **Input is a called VCF.** No re-calling. Existing cohorts are analysable
  as they stand.
- **Refusal over guessing.** Where depth, ploidy or phase cannot support an
  estimate the library returns a refusal with a reason rather than a number.
- **One implementation, two languages.** The R package calls the same Python
  core, so the two cannot drift; a test asserts the versions match.

### Listing 1 — the core quantity *(verified to run, 2026-12-23)*

```python
from mycoamr.zygosity import posterior_from_counts
from mycoamr import p_no_wild_type_copy

posterior = posterior_from_counts(ref_depth=18, alt_depth=22)
# ZygosityPosterior(hom_ref=6.0e-06, het=0.99998, hom_alt=1.6e-05)

estimate = p_no_wild_type_copy(posterior, p_loh=0.12)
estimate.probability          # 2.1e-05
estimate.hom_alt_component    # 2.1e-05
estimate.trans_component      # 0.0
estimate.caveats              # () - nothing withheld at this locus
```

### Listing 2 — annotating a VCF

```python
import mycoamr as ma

result = ma.annotate_vcf(
    "isolate_120.vcf",
    species="Candida albicans",
    declared_ploidy=2,
)
result["calls"]        # calls, zygosity, allele fraction, caveats
result["provenance"]   # database release and zygosity thresholds
```

### Listing 3 — the same analysis in R

```r
library(mycoamr)
calls <- annotate_vcf("isolate_120.vcf",
                      species = "Candida albicans",
                      declared_ploidy = 2)
scores <- calibration_scores(calls$posterior, calls$truth)
```

> TO DRAFT: a figure in the shape of pyhgf's Fig 1 — the three components
> (genotype posterior, LOH posterior, partner phase) feeding the joint
> quantity, with the decomposition shown.

## 3 Results

### 3.1 Zygosity is present in most resistance-gene calls

The argument for keeping zygosity depends on how often it is there to keep. We
measured this across every called *C. albicans* VCF in the repository: 81
isolates drawn from eight published cohorts, identified as *C. albicans* by
contig identity rather than by cohort label, carrying 7,141 resistance-gene
variant calls across 28 genes.

**68.6% of resistance-gene calls are heterozygous** (95% CI 64.8-72.4%), taking
the isolate as the unit of independence, because calls within one isolate share
a genome. Pooling all calls and ignoring that clustering gives 66.4% with a
narrower interval, which we do not use. One of the eight cohorts was assembled
by matching substitutions and is therefore constructed rather than sampled;
excluding it leaves 55 isolates and gives **64.5% (95% CI 60.3-68.6%)**. The
estimate is insensitive to that choice.

So a presence/absence annotation discards the information that decides whether
a wild-type copy remains for roughly two out of every three resistance-gene
calls. This is not a corner case, and it is not a claim about enrichment:
*C. albicans* carries 3.2-9.9 heterozygous SNVs per kilobase genome-wide, so a
high fraction follows from the organism's biology. That is precisely the point.
The mismatch between a haploid presence/absence representation and an
obligately heterozygous diploid genome is structural, not incidental.

**Exploratory, not pre-registered.** Zygosity is not uniform across genes. On
the 55-isolate set, genes with at least 30 calls span 22.5% to 91.7%. Tested
within isolates, which removes isolate-level heterozygosity as a confounder, the
efflux pump CDR1 is more often heterozygous than the azole target ERG11 in 25 of
the 38 isolates carrying calls in both, against 5 in the other direction and 8
tied: a mean difference of 42.7 percentage points, two-sided sign test
p = 0.00032. The direction matches documented azole-selected loss of
heterozygosity at ERG11, so we report it as a positive control for the method
rather than as a finding. An earlier pooled analysis put ERG11 lower still, at
29.8%; that figure was an artifact of the constructed cohort and is not
reported here. This comparison was chosen after inspecting the per-gene ranking
and its p-value is uncorrected for the 28 genes that could have been compared.

All figures reproduce from `examples/zygosity_of_resistance_calls.py`, which
refuses to run unless it first re-derives a committed per-isolate annotation
exactly.

### 3.2 How fast phase becomes unknowable, and what follows for interpretation

Read-backed phasing answers within a sequencing fragment and is silent beyond
it. The compound-heterozygote question — is the second hit on the other
homologue? — is usually asked at separations where no read spans both sites, so
existing tools do not answer it rather than answering it badly. We measured the
decay instead.

Using read-backed pairs from four isolates with retained alignments, we counted
cis and trans verdicts as a function of the number of intervening heterozygous
sites and fitted four competing models by AIC. A block-switch model in
heterozygous-site steps wins, with a switch probability **q = 0.0271 per
het-site step** (AIC 23407.1), over a flat trans probability (23848.4), a
per-base-pair block (25981.8) and a joint step-and-distance fit (23400.6, which
also returns an explicit block length of 13,108 bp). Predicted and observed
trans fractions agree across eight distance bins:

| het-site steps | observed | model |
|---|---|---|
| 1 | 0.043 | 0.027 |
| 3 | 0.102 | 0.104 |
| 5 | 0.140 | 0.161 |
| 8 | 0.198 | 0.232 |

The model over-predicts at longer range, visible from step 5 onward. We report
the discrepancy rather than refitting to hide it; the conservative reading is
that trans probability beyond roughly eight het-site steps is an upper bound.

**A phase horizon for *C. albicans*.** Converting steps to base pairs at the
species' heterozygosity of 3.2–9.9 het SNVs/kb gives a practical statement about
how far phase can be trusted. Trans probability stays below 5% within roughly
190–590 bp, below 10% within 400–1,250 bp, and reaches 20% only at 0.9–2.9 kb.

This has a direct consequence for how a heterozygous pair should be read.
For a heterozygous resistance variant with a heterozygous partner in the same
gene, at an assumed P(LOH) of 0.05:

| separation | P(no wild-type copy) |
|---|---|
| ~100–300 bp | **0.027** |
| ~300–900 bp | 0.077 |
| ~0.8–2.5 kb | 0.180 |
| ~2–6 kb | 0.336 |

So two heterozygous resistance mutations close together in the same gene
**almost never remove both wild-type copies**. A report describing such a pair
as a compound heterozygote with both copies affected is wrong about 97% of the
time at 300 bp. That is actionable at the bench and in the clinic, and it is a
measurement rather than an assumption.

**Why the pre-registered buffering endpoints were null.** The fitted block
length, 13,108 bp, is longer than any resistance gene in the panel — ERG11 is
about 1.6 kb, CDR1 about 4.5 kb. A gene therefore sits inside a single phase
block in most isolates, so intragenic pairs are predominantly cis and the trans
route to losing the wild-type copy is rare at exactly the separations where
resistance genes place their variants. P(no wild-type copy) is consequently
seldom high by that route, which is a sufficient explanation for the null
cross-sectional and serial endpoints reported in section 4.1 without appealing
to the buffering idea being wrong. We offer this as an interpretation the
measurement supports, not as a result: it was not pre-registered, and a direct
test needs phenotyped cohorts the public record does not provide.

### 3.3 Standard workflow

Walk one isolate end to end: VCF in, panel match, per-variant posterior, LOH
track, P(no wild-type copy), refusals and why. Mirrors pyhgf 3.1.

### 3.4 The posteriors are calibrated

This is the load-bearing section and the direct analogue of pyhgf's parameter
recovery.

**Simulation-based calibration of the LOH HMM**
(`data/validation/hmm_sbc.md`): 200 replicates, 36,000 windows scored.
The randomised probability integral transform is uniform
(chi2 = 13.6, 9 df, p = 0.1361) and calibration ECE over posterior deciles is
0.0021. Stated limit, which the artifact already states and the manuscript
must repeat: this calibrates the posteriors *under the model family they
assume*; it does not validate the Poisson emission against real caller output.

**Real data, orthogonal caller** (`data/validation/comparative_benchmark.md`,
section C). DeepVariant against the bcftools primary, four *C. albicans*
isolates, PASS sites:

| isolate | shared PASS sites | posterior MAP vs bcftools GT | ECE |
|---|---:|---:|---:|
| SRR1542425 | 9,442 | 0.985 | 0.011 |
| SRR1544598 | 12,538 | 0.983 | 0.009 |
| SRR1544616 | 19,384 | 0.991 | 0.006 |
| SRR1544621 | 40,447 | 0.993 | 0.003 |

Stated limit: this is caller *agreement*, with the orthogonal caller as a
proxy for truth, not accuracy against truth. Say so in the caption.

**Graceful degradation under misspecification**
(`data/validation/zygosity_posterior_calibration.md`). Pooled ECE by
scenario: well-specified 0.006, binomial 0.005, empirical reference bias
0.006, biased het 0.023, high error 0.016, overdispersed 0.039. The
synthetic scenarios other than `well_specified` deliberately violate the
fitted model's assumptions; the posterior degrades rather than breaking.

### 3.5 What the representation buys, and what it does not

Report the derived-state comparison **with its weakness stated in the text,
not hidden**: a presence/absence representation cannot separate heterozygous
from homozygous-alternate states by construction, so its ~0.50 accuracy and
0.000 specificity on the synthetic grid quantify the size of the gap under a
stated prevalence but are partly definitional. This is said plainly here
because a reviewer will otherwise say it first.

The load-bearing claims are 3.1, 3.2 and 3.4, not this comparison.

## 4 Availability and future directions

- **Install:** `pip install mycoamr` (PyPI); requires Python >= 3.10, no
  compiler needed. The R package wraps the same core.
- Source, documentation, tutorials: https://github.com/Harshini-Suresha/mycoamr
- Archived release: Zenodo concept DOI **10.5281/zenodo.25265235**, version
  1.0.0. (pyhgf gave only a GitHub link; this exceeds the precedent.)
- Licence: OSI-compliant, required for a Software article.
- Tests: 1,217 pass in a clean clone, including a reproduce-from-clean-clone
  job that rebuilds the reported artifacts.
- Supplemental archive under 100 MB with source, build and usage
  documentation, and test data, as the article type requires.

### 4.1 Scope and limits — including what did not work

State directly, with the pre-registration cited:

- The telomere-proximal LOH hypothesis in *C. tropicalis* did **not**
  confirm (rotation null p = 0.2908, Holm 1.0; 42 of 1,465 windows —
  underpowered).
- The registered cross-sectional test of whether P(no wild-type copy)
  improves MIC prediction over a binary call was **null**
  (Freedman-Lane p = 0.4194, delta-AIC +1.24, n = 25).
- The registered serial within-host primary was also null (Spearman
  rho = 0.464, permutation p = 0.1800, 10 series; rho = 0.053, p = 0.8728 on
  12 combined series).

These are pre-registered with a plan SHA-256 and are public. They bound what
the library has been shown to *do for a clinical question*; they do not bear
on whether the posteriors are calibrated, which is this paper's claim. Saying
so plainly is both honest and the strongest available position, because a
reviewer will find the pre-registration regardless.

### 4.2 Future directions

Larger serially-sampled cohorts with paired susceptibility data; polyploid
and aneuploid extension (dosage calibration currently degrades at CN=3,
ECE 0.309, which is a stated boundary); integration with routine workflows.

---

## Submission checklist

- [ ] Abstract <= 300 words, no citations, ends with repository URL
- [ ] Author summary 150-200 words, first person, non-technical
- [ ] Title <= 200 characters; short title <= 70
- [ ] Section order: Title / Authors / Abstract / Introduction /
      Design and Implementation / Results / Availability and Future Directions
- [ ] Cover letter: how the Software criteria are met, and the adoption case
      argued from unserved need (the one place we are behind pyhgf)
- [ ] Figures TIFF/EPS 300-600 dpi — **waived until provisional acceptance**
- [ ] Supplemental source archive < 100 MB
- [ ] Data availability statement naming repository and DOIs
- [ ] At least four suggested reviewers
- [ ] Confirm the "< 3500 words" limit: pyhgf plainly exceeds it
- [x] `pip install mycoamr` resolves on PyPI. **Published 2026-12-23**,
      version 1.0.0 (wheel + sdist), MIT, requires-python >= 3.10.
      Verified by installing from the index into a clean venv: imports,
      reports 1.0.0, reproduces Listing 1 exactly (2.11e-05), and the
      `mycoamr` CLI entry point runs.

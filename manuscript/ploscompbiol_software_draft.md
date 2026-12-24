# mycoamr: a ploidy-aware probabilistic library for annotating antimicrobial-resistance variants in fungi

**Target:** PLOS Computational Biology, **Software** article.
**Structure** follows the journal's Software section order and the worked
precedent of Legrand et al. (2026), *pyhgf*, PLOS Comput Biol 22(6): e1014340.

> DRAFTING NOTE, to be deleted before submission. Every number below is quoted
> from a committed artifact in this repository and the artifact is named beside
> it. Any figure not yet measured is marked **[PENDING]** and must either be
> measured or cut — it must not be softened into prose. The capability-gap
> measurement of snippy is done (section 3.1), and the MycoSNP-NF row is
> resolved as unmeasurable by direct execution for a reason recorded there.

---

## Abstract

*(target <= 300 words, no citations; ends with the repository URL)*

Most human fungal pathogens are diploid, and several are obligately
heterozygous: *Candida albicans* carries several heterozygous variants per
kilobase as its normal state. A resistance mutation there is not simply present
or absent -- a wild-type copy on the other homologue can buffer it, until that
copy is lost. Existing tools report presence or absence, discarding the
zygosity, allele fraction and phase that decide which case holds.

We present mycoamr, which keeps that information and reasons about it
probabilistically. From a called VCF it computes a per-variant genotype
posterior, an HMM posterior over loss of heterozygosity, and a joint quantity
we call P(no wild-type copy). It ships for Python and R over one implementation.

Applying it corrects a parameter the field assumes. Models of compound
heterozygosity take the probability that two heterozygous variants lie on
opposite homologues to approach 0.5 at distance. Fitted to 12,890,743
read-resolved pairs across six genomes, that asymptote is 0.0970 (95% CI
0.0898-0.1041) -- 5.2-fold smaller -- and 0.5 is rejected decisively, with model
ranking unanimous across six leave-one-isolate-out folds. Two nearby
heterozygous variants in one gene are therefore in cis far more often than
current models imply.

That asymptote is no species constant. A clinical isolate from a separate
BioProject plateaus at 0.419, with aneuploidy excluded by a pre-registered test.
For an identical variant record the two priors put P(no wild-type copy) at 0.042
and 0.272, so a prior measured on laboratory-adjacent genomes cannot be assumed
to hold clinically.

Across 81 isolates and 7,141 resistance-gene calls, 68.6% are heterozygous
(95% CI 64.8-72.4%). The posteriors are calibrated: simulation-based calibration
gives a uniform probability integral transform over 36,000 windows, and expected
calibration error against an orthogonal caller is 0.003-0.011.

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
  fraction, phase, LOH state and a calibrated posterior survive.
- The snippy row is now measured rather than inferred, and the measurement is
  sharper than the configuration-based claim it replaces. Run on two *C.
  albicans* isolates (SRR1544598, SRR1544621), snippy 4.6.0 reports **zero
  heterozygous genotypes in 27,355 reported calls** -- every record in its
  `snps.vcf` is `1/1`. The same run's unfiltered `snps.raw.vcf` holds
  **135,987 heterozygous calls out of 169,048 (80.4%)**. The heterozygosity is
  therefore detected at the caller and removed before the user sees it, which
  is a stronger statement than an inability to represent it: the information
  exists inside the pipeline and is discarded by its filtering policy, not
  absent from the data. Since TheiaEuk wraps snippy 4.6.0, its row follows.
  Artifact `data/validation/genotype_benchmarks/snippy_genotype_measurement.json`.
  The MycoSNP-NF row remains stated from configuration, and the table says so.
  Three attempts to measure it by direct execution did not reach variant
  calling. The third is the informative one: every input FASTQ passed an
  explicit validation gate -- md5 against ENA, gzip integrity, and a parse
  yielding 6,950,531 and 10,718,017 reads -- so the reads were sound, and the
  pipeline then failed in `BWA_PREPROCESS:QC_REPORT` because that step requests
  `bioconda::pandas=1.5.2`, a package-channel pin that no longer solves. The
  failure lies in the pipeline's dependency specification rather than in the
  data or in our harness, and it blocks the measurement without bearing on the
  claim the row makes. Log retained as
  `data/validation/genotype_benchmarks/mycosnp_attempt3.log.gz`.
- What is missing is not another caller but a *representation*: a layer that
  consumes an ordinary VCF and preserves what ploidy makes meaningful.
- We present mycoamr and, following the standard for a software contribution,
  demonstrate that its posteriors are calibrated rather than merely produced.

## 2 Design and implementation

### 2.1 Computational framework

The layers and the points at which the library refuses to answer are shown in
**Figure 8**.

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

**Figure 2** shows what a hard genotype call discards, and **Figure 1** that the
posteriors behind it are calibrated.

The argument for keeping zygosity depends on how often it is there to keep. We
measured this across every called *C. albicans* VCF in the repository: 81
isolates drawn from eight published cohorts, identified as *C. albicans* by
contig identity rather than by cohort label, carrying 7,141 resistance-gene
variant calls across 32 genes. The genes are those the resistance database
carries for this species, which is wider than the 14-gene curated panel: calls
land in CMP1, MRR2, RTA3, SWI4 and others outside it.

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
and its p-value is uncorrected for the 32 genes that could have been compared.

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

**Long reads show the decay stops, and the model does not.** The fit above is
built from Illumina read-backed pairs, which run out of evidence at a few
het-site steps — exactly where we flagged the model as over-predicting. Oxford
Nanopore reads span far enough to test that extrapolation directly. We took
heterozygous sites defined by Illumina and resolved phase at them using ONT
alignments from the same isolate, out to 32 intervening het sites
(`data/validation/trans_prior/ont_phase_SRR24449796.summary.json`).

The observed trans fraction does not keep rising. It flattens:

| het-site steps | SC5314 | 988 | 987 | 991 | 995 | 993 | block-switch model |
|---|---|---|---|---|---|---|---|
| 1 | 0.038 | 0.044 | 0.042 | 0.042 | 0.042 | 0.043 | 0.027 |
| 2 | 0.053 | 0.062 | 0.060 | 0.060 | 0.060 | 0.061 | 0.053 |
| 8 | 0.078 | 0.095 | 0.092 | 0.092 | 0.092 | 0.088 | 0.180 |
| 16 | 0.084 | 0.103 | 0.098 | 0.098 | 0.099 | 0.095 | 0.295 |
| 32 | **0.089** | **0.110** | **0.104** | **0.105** | **0.105** | **0.100** | **0.416** |

Columns after SC5314 are the final four digits of BioSamples SAMN53807988,
SAMN53807987, SAMN53807991, SAMN53807995 and SAMN53807993.

By 32 het-site steps the model predicts 0.416 and the six isolates give 0.089
to 0.110 — an over-prediction of **3.8–4.7×**, with all six curves flat from
roughly step 16 onward rather than still climbing. The agreement between
isolates is closer than the gap to the model at every step beyond 4: the six
observed values at 32 steps span 0.021, while the distance from the highest of
them to the model is 0.306, around fifteen times that spread. The library's default of P(trans) = 0.5 for an unresolved pair,
which treats distant sites as independent, is wrong in the same direction and
by more.

The five further isolates are independent replications rather than
re-analyses: different strains (BioSamples SAMN53807988, SAMN53807987,
SAMN53807991, SAMN53807995 and SAMN53807993), different sequencing runs, 63,499
to 75,896 heterozygous sites, and ONT coverage subsampled from 99.1×, 75.8×,
61.7×, 61.5× and 59.8× to 35.4× in every case, matching the first isolate's
effective depth
(`ont_phase_replication_SRR36379603.summary.json`,
`ont_phase_replication_SRR36379475.summary.json` and
`ont_phase_replication_SRR36379805.summary.json`,
`ont_phase_replication_SRR36381676.summary.json` and
`ont_phase_replication_SRR36379894.summary.json`, each with its full per-pair
output alongside as a gzipped artifact). All runs used identical measurement
parameters, fixed before any replication isolate was selected.

**A seventh isolate does not replicate it, and we report it as measured.**
SAMN17317142 (ONT SRR13441294, 310.1× subsampled to the same 35.4×, 80,974
heterozygous sites) gives 0.272, 0.314, 0.386, 0.406 and 0.419 at 1, 2, 8, 16
and 32 steps. At 32 steps that sits within 0.003 of the block-switch model's
0.416, but this is not agreement: the curve is nearly flat, rising 0.147 across
the whole range from an already-high 0.272, where the model rises from 0.053.
The two curves cross rather than coincide.

The step-1 value is what marks this isolate out, and the per-pair counts say
what it is not. Two heterozygous sites one step apart are adjacent in the
genome and are usually carried on a single ONT read. An obvious explanation
would be that this isolate is divergent from the SC5314 reference, so that some
of its Illumina heterozygous calls are mapping artifacts in paralogous or
repetitive regions — positions that are not heterozygous sites at all. The data
rule that out. Collapsed paralogues make reads *disagree*, raising the
ambiguous and insufficient categories, and those barely move: 4.8% ambiguous
and 0.3% insufficient against 3.1–3.4% and 0.1–0.3% across the other six. What
changes is the confident calls themselves. At one step this isolate returns
20,690 trans verdicts against 55,469 cis, where the others return 2,678–3,075
trans against 58,211–69,857 cis — close to a sevenfold excess of trans among
pairs the reads resolve cleanly.

Adjacent heterozygous sites in trans mean the two variant alleles sit on
opposite homologues. Finding a quarter of adjacent pairs in that configuration
is a statement about the genome rather than about the measurement: it is what
two substantially divergent haplotypes look like, each carrying its own private
variants, rather than one haplotype carrying a block of them. Depth is not the
explanation either, since this isolate's coverage was subsampled to the same
35.4× as every other. We therefore read SAMN17317142 not as a failed
measurement but as an isolate whose phase architecture genuinely differs from
the six, which makes the non-replication more substantive rather than less.

**The competing explanation, tested and excluded.** Divergent haplotypes are
not the only architecture that raises the trans fraction. A third copy of a
chromosome does too: on a trisomic chromosome, pairs of heterozygous sites can
be resolved onto different copies and scored in trans without the two parental
homologues being unusually divergent. *C. albicans* tolerates aneuploidy
readily, so this is the first alternative a reader should demand be ruled out.
We pre-registered the test before running it, with thresholds fixed in advance:
a chromosome counts as aneuploid only if its median allele balance falls in a
trisomy band of 0.28-0.40 *and* its mean depth exceeds the genome median by a
factor of 1.30, both conditions required. Trisomy predicts allele balance near
0.33 or 0.67 with raised depth; haplotype divergence predicts allele balance
near 0.50 with flat depth. The two make opposite predictions, so the test
discriminates.

SAMN17317142 shows no aneuploidy on any chromosome. Across its eight
chromosomes the median allele balance spans 0.4725-0.4925, every one inside the
diploid band, and depth ratios to the genome median of 171.8x span 0.985-1.227.
No chromosome met either criterion, let alone both. A second isolate drawn from
the replicating set, SAMN53807991, was processed identically as a control and
behaved the same way: allele balance 0.4762-0.4977, depth ratios 0.945-1.170,
no aneuploid chromosome. The control earned its place by catching a shared
feature that would otherwise have looked specific: `NC_032096.1` carries
elevated depth in both isolates (1.227 and 1.170), which is repeat content in
the reference rather than a property of SAMN17317142.

What survives the test is the divergence reading. The two isolates differ not
in ploidy but in heterozygous-site count, 100,745 against 75,480 -- about a
third more sites at the same diploid allele balance, which is what two more
divergent homologues produce. One blind spot remains and is stated rather than
buried: a balanced tetrasomy, present at 2:2, reads as diploid under both
criteria and would not be detected here.

We did not register an exclusion criterion for replication isolates before
these data existed, so this isolate is **not excluded** and is reported here as
a result. The honest statement of the finding is therefore narrower than the
six-isolate table alone would suggest: the plateau replicates across six
isolates drawn from two BioProjects — SC5314 from PRJNA967712 and five isolates
from PRJNA1377917 — and did not replicate in a seventh, from PRJNA692229. On the evidence above that is a limit on generality
rather than an artifact, and it is the main open question attached to this
result: the plateau may be a property of related laboratory-adjacent isolates
and not of the species: five of the six come from one project, and the
seventh, which differs, is a named clinical strain (CHN1) from another. One divergent clinical isolate cannot settle how common
its architecture is, and we do not claim it does. A test on a fourth
BioProject is in progress: FDAARGOS_656 (SAMN11056371, PRJNA231221) is a
clinical isolate carrying both Illumina and PacBio, the only such isolate
outside the projects used here, and it is reported whichever way it falls.

The methodological consequence does not wait on that test. A prior measured
on laboratory-adjacent genomes cannot be assumed to hold for a genome whose
divergence from the reference is unknown, which is the normal case
clinically, and the difference is not marginal: for an identical focal call
at 30 reference and 30 alternate reads with one heterozygous partner, the
two measured priors put P(no wild-type copy) at 0.041 and 0.266, a 6.4-fold
difference driven by nothing but the prior. We therefore treat the packaged
value as a default to be replaced rather than a species constant, and the
software provides the replacement:

```bash
mycoamr calibrate --bam sample.bam --vcf sample.vcf.gz --ref calb.fa
```

reports the isolate's own adjacent-site prior together with the fraction of
candidate pairs that resolved at all, and refuses to return a prior from a
measurement too poorly resolved to support one — a BAM that cannot phase its
own heterozygous sites yields a confident-looking ratio over whichever
minority of pairs happened to resolve, which would substitute one unsuitable
prior for another. The same calculation is available as
`mycoamr.calibrate_trans_prior`, and `--from-measurement` re-derives a prior
from any of the archived measurements, so the per-isolate priors reported
above can be reproduced from the deposited artifacts without access to the
reads.

Two readings are available and we cannot separate them here. Either phase
blocks are longer than the Illumina-range fit implies, so the block-switch
model's extrapolation is simply too steep; or a residual fraction of pairs is
unphaseable for reasons that do not grow with distance — mapping in repetitive
sequence, for instance — and the plateau height reflects that floor rather than
true recombination. The measurement constrains the consequence either way: for
interpretation, a distant heterozygous partner is far more likely to be in cis
than either the fitted model or the independence default assumes. The next
section characterises the plateau height directly, which is the condition we
set for taking the discrepancy further than a caveat.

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

### 3.2b A measured phase law, and what it replaces

The plateau above is a statement about a model being wrong. The full per-pair
artifacts allow a stronger one: the 276,000 records behind each isolate's curve
carry cis and trans counts per step, so the decay can be fitted directly rather
than compared against. Pooled across the six isolates this is **12,890,743
read-resolved heterozygous pairs**.

We fitted five functional forms by binomial maximum likelihood and compared
them two ways — AIC on the pooled data, and leave-one-isolate-out
cross-validation scoring the held-out isolate's log-likelihood per resolved
pair (Fig 9).

| model | params | pooled AIC | held-out negLL/pair |
|---|---|---|---|
| floor + switch | 3 | 7,846,818 | **0.304445** |
| saturating exponential | 2 | 7,848,484 | 0.304509 |
| block-switch, asymptote fitted | 2 | 7,848,484 | 0.304509 |
| power law | 2 | 7,850,456 | 0.304586 |
| block-switch, asymptote fixed at 0.5 | 1 | 8,166,224 | 0.316836 |

The ordering is identical for every one of the six held-out isolates
separately, so it does not depend on pooling. The saturating exponential and
the free-asymptote block-switch agree to six decimal places because they are
the same function reparameterised, which is a check on the fitting rather than
a result.

**The recommended form is the two-parameter one, not the one AIC selects.**
AIC prefers the three-parameter floor-plus-switch model, but its out-of-sample
advantage is 0.000065 negative log-likelihood per pair — 190 times smaller than
the 0.012391 by which the published fixed-asymptote model is beaten. On nearly
thirteen million observations AIC over-selects; cross-validation shows the
third parameter buys essentially nothing on an isolate it has not seen. We
therefore report

<p align="center"><em>P</em>(trans | <em>s</em> het-site steps) = <em>A</em> (1 &minus; e<sup>&minus;<em>s</em>/&tau;</sup>)</p>

with **A = 0.0970** (between-isolate sd 0.0068; 95% CI 0.0898–0.1041) and
**&tau; = 2.26 het-site steps** (sd 0.106). Per-isolate values of A span
0.0842–0.1038 and of &tau; 2.096–2.345, so the plateau height is a constant of
these six genomes to within about 7%. That constancy is a property of this set
rather than of the species, and the scope matters: SAMN17317142, whose phase
architecture differs (§3.2), plateaus at 0.419 — more than four times the fitted
asymptote — and is excluded from this fit for that reason. Within
laboratory-adjacent genomes the law is tight; across a divergent clinical
genome it does not carry, which is why the packaged value is a replaceable
default rather than a species constant.
The published model's assumed asymptote of 0.5 is **5.2× the measured value**.

This answers the question the previous section left open. Of the two readings
offered there, the fitted &tau; of 2.26 steps is the discriminating number:
phase does not decay slowly to a high ceiling, it reaches its ceiling within
two or three heterozygous sites and then stops. That is the signature of a
floor — a fixed subpopulation of pairs that are in trans irrespective of
separation — rather than of a block structure whose extrapolation was merely
too steep.

**What the asymptote means.** Phase here is measured against a single reference
haplotype. A heterozygous call marks a position at which the non-reference
homologue differs, and two variants on the same homologue are mutually in cis.
An asymptote near 0.10 is therefore consistent with roughly 90% of
heterozygous variants lying on the non-reference haplotype, which is what a
largely intact pair of divergent homologues would produce. We offer this as
the interpretation the number supports, not as an independent measurement of
haplotype structure.

It bears directly on the quantity the library exists to compute. If two
heterozygous variants are in trans only about a tenth of the time even at
unlimited separation, then a pair of heterozygous resistance mutations removes
both wild-type copies far less often than the independence default of 0.5
implies — and the buffering argument of section 3.2 becomes quantitative
rather than directional.

We have **not** changed `DEFAULT_TRANS_SWITCH_Q`. Adopting this law would alter
the behaviour of a released version, and the measurement that justifies it
rests on six isolates from two BioProjects, at one matched depth (35.4×),
with phase measured by an ONT design whose error profile differs from the
Illumina pairs the original default was fitted to. The law is reported here and
the library's default is left where users' existing results were computed;
changing it is a versioned decision, not a consequence of this analysis.
Analysis code, numeric results and the figure are in
`data/validation/phase_law/`.

### 3.3 Where loss of heterozygosity actually happens

The atlas and its held-out replication are summarised in **Figure 4**, the
concentration test against the label-permutation null in **Figure 5**, and the
feature-class breakdown in **Figure 6**.

Everything above treats zygosity as a property of a call. It is also a property
of a *place*. If loss of heterozygosity were uniform along the chromosome, the
only thing that would matter about a resistance gene is its sequence. It is not
uniform, and the structure is strong enough to be worth reporting on its own.

We built an atlas of recurrent LOH in *C. albicans* short-read runs, scoring
fixed genomic windows for whether heterozygosity is retained or lost across
isolates. Two questions follow: does the pattern survive in isolates it was not
derived from, and does it track anything in the genome. The two are answered on
different builds of the atlas and we keep them apart: the replication test uses
the frozen A/B partition (90 runs), and the architecture analysis uses a later
expanded pooling of 130 runs
(`data/validation/atlas_feature_coincidence_pooled.json`; 1,432 windows, 1,079
of them polymorphic). The window grid is the same in both.

**It replicates out of sample.** The atlas was split into a discovery half and a
validation half *by study*, not by isolate, with the partition frozen before the
comparison (`data/validation/atlas_holdout_ab.json`; split seed 20261212, inputs
pinned by SHA-256). Splitting by study is the stricter choice and the necessary
one here: isolates from one sequencing batch share preparation and alignment
behaviour, so an isolate-level split would let the same batch inform both halves
and inflate agreement. Of 90 runs, 42 were usable for discovery and 39 for
validation. Of 814 candidate windows found in the discovery studies, **590
replicated in the held-out studies — 72.5%**.

**Recurrence is spatially concentrated, in both partitions separately.** Under
a within-contig rotation null with 10,000 permutations, the discovery partition
carries 814 polymorphic windows against a null expectation of 1,367 — fold 0.595,
p = 2.0 x 10^-4. Fewer windows carry the same quantity of LOH than chance allows,
which is what concentration looks like: the same places lose heterozygosity
repeatedly rather than LOH being spread thinly. The held-out partition was tested
the same way and agrees: 699 observed, fold 0.517, p = 2.0 x 10^-4
(`data/validation/atlas_negative_controls_{A,B}10k_stratified_gc_matched_v3_repeat.json`).
The concentration is therefore not a property of the half the atlas was built
from. It is also not a property of the window grid: re-aggregating partition A to
20 kb and 50 kb reproduces it (fold 0.482 and 0.580, p = 2.0 x 10^-4 at both;
`data/validation/window_sensitivity/window_size_sensitivity.md`).

Two builds of the discovery atlas exist, and the permutation above was run on the
later one, whose checksum differs from the build the holdout used. The quantity
is unchanged between them — both report 814 polymorphic windows of 1,432 and the
same fold of 0.595 — so the two results are comparable, but they are not
byte-identical inputs and we record that rather than imply one file.

**The concentration follows chromosome architecture.** LOH rate is enriched
subtelomerically and falls away toward the chromosome interior:

| distance from telomere | LOH rate |
|---|---|
| 0-10 kb | 0.170 |
| 10-50 kb | 0.32-0.36 |
| 60-90 kb | 0.29-0.31 |
| 100-200 kb | 0.188 |
| beyond 200 kb | **0.086** |

The trend is a broad decline inward rather than a monotone one: read at 10 kb
resolution it rises again at 30-40 kb and at 70-80 kb, and the outermost band
is not the maximum at all — 0-10 kb reads 0.170, below every band from 10 to
90 kb. We give that row rather than begin the table at 10 kb, because the
obvious reading of the dip is the mappability limit discussed below: short
reads align poorly in telomeric repeat, so calls of either zygosity thin out
there, and a window with few calls of either kind is one this method cannot
speak about. The claim is therefore a broad subtelomeric elevation peaking at
30-40 kb and falling at the tips, not LOH rate decreasing with distance from
the chromosome end across the whole range. This matches how the same pattern is
stated for partition A in the full paper, where it peaks at 40-50 kb and falls
to 13.8% within 10 kb.

LOH rate also rises away from the centromeres, from 0.030 in windows
overlapping a centromere to 0.127 beyond 50 kb. Both contrasts are roughly
four-fold (peak-to-interior, 0.360 against 0.086, is 4.2x), and both are
gradients rather than step changes, which is harder to produce by accident than
a single enriched category.

Depletion at repeats is exactly what a mappability artifact looks like, so the
tests were repeated against nulls matched on unique-20-mer content and GC, and
again with covered-fraction added as a third matching stratum. Under both, LOH
burden stays elevated in the terminal 50 kb (fold +3.18 and +3.30, Holm-adjusted
p = 0.0042 in each) and stays depleted at centromeres (fold -2.28 and -4.05,
Holm p = 0.0104 and 0.0076). Two results do *not* survive equally: the burden
excess at major repeat sequences is significant under mappability matching
(fold +3.88, Holm p = 0.0042) but not once coverage is matched (fold +1.66, Holm
p = 0.19), so we do not claim it. The `mappability_suspect` class, included as a
positive control for the artifact itself, behaves as it should — burden inflated
under both nulls (fold +4.71 and +2.92, Holm p = 0.0042) — which is the evidence
that the matched nulls are detecting the confound rather than absorbing it.

Two further checks bear on whether a few isolates or a few loci carry the
result, and neither suggests they do. Per run, LOH burden is elevated in the
terminal 50 kb in **129 of 130 runs** (median delta +0.166) and depleted at
centromeres in **120 of 130** (median -0.107); the `mappability_suspect` control
is positive in 130 of 130, as an artifact class should be. Dropping each feature
instance in turn — all 16 chromosome ends, all 8 centromeres — moves the burden
within [+0.136, +0.187] and [-0.101, -0.090] respectively, with no sign change.
The per-isolate consistency matters more than the permutation p-values here,
because it is what rules out a handful of unusual genomes driving a
genome-averaged statistic.

The shape of the LOH, not only its location, points somewhere specific. Tracts
of contiguous LOH within 200 kb of a chromosome end are no longer than interior
ones at the median (20 kb in both), but they are far more often *long*: 8.1% of
near-end tracts reach 100 kb or more, against 3.2% of interior tracts. The
subset actually anchored at the end is more extreme still — 211 tracts, median
36.2 kb, and **19.4% at 100 kb or more**, up to 286 kb. Long LOH anchored at a
chromosome end is the expected footprint of break-induced replication, in which
a break near the telomere is repaired by copying the homologue outward to the
end, and it is a mechanism already described in this species. We note the
correspondence and leave it there: these are window-derived tracts, not
breakpoint-resolved events, and anchored tracts carry only 9.1% of near-end LOH
bases, so the mechanism can at most account for a minority of the enrichment.

One QC result belongs with this. No window in any feature class is LOH in every
run (`universal_loh_windows: 0`, universal share 0.0 throughout). That matters
because the earlier version of this atlas did contain such windows, all on the
ChrR rDNA arm, where no run carries a heterozygous call because reads are not
uniquely placeable and the window scored near-total LOH while measuring nothing
(recorded under Deviations in `ANALYSIS_PLAN.md`). Their absence here is the
check that the withholding rule removed that artifact rather than merely
down-weighting it.

The two claims are not equally robust to window size, and the difference is worth
stating. Subtelomeric enrichment survives re-running the analysis on 20 kb
windows (fold +3.59 and +3.33, Holm p = 0.0042 under both matched nulls, positive
in 39 of 42 runs). At 50 kb it does not, but that comparison is uninformative by
construction: the class is *defined* as the terminal 50 kb, so at that window size
it collapses to roughly one window per chromosome end and the contrast has nothing
left to measure (per-run median exactly 0.000, 18 of 42 positive). Centromeric
depletion is the weaker of the two: it is significant at the primary 10 kb grid
only, and at 20 kb and 50 kb the direction persists per run (38 of 42 and 42 of
42) while significance does not (Holm p = 0.24 and 1.0). We therefore report
subtelomeric enrichment as the robust finding and centromeric depletion as
directionally consistent but grid-dependent.

This analysis is **exploratory**. The artifact records `post_hoc: true`: the
feature classes were chosen after the atlas existed. The holdout replication
above is the pre-specified component; the architecture result is not, and is
reported as a description of the genome rather than a tested hypothesis. One
asymmetry in the evidence should be read plainly: the leave-one-contig-out
jackknife in the artifact tracks the window-overlap statistic, not the burden
statistic the two claims above rest on. Burden robustness comes from the per-run
and per-instance checks just given, not from that jackknife.

**The resistance panel is not enriched, and position does not explain that.**
Within the same atlas, windows overlapping the curated panel show no excess LOH
(rate 0.124 against 0.106 elsewhere; observed rate delta 0.018 against a null
delta of 0.022 — if anything slightly less than chance). Given the architecture
result, the obvious reading is that the panel's genes simply sit in the LOH-cold
interior. They do not. Of the 12 panel genes carrying a usable name in the
reference annotation, **none lies within 100 kb of a telomere**, but neither do
most genes: the panel's median distance to the nearest telomere is 466 kb
against a genome-wide median of 446 kb, and in 20,000 draws of 12 genes from the
same chromosomes a random panel is at least this interior 45% of the time
(`data/validation/panel_gene_position.json`; seed 20261224). Zero of 12 within
the elevated band is likewise unremarkable, with 1.6 expected and p = 0.18.

The panel null therefore survives a control it could easily have failed. Azole
and echinocandin resistance genes sit at ordinary places in the genome, and the
LOH architecture that governs the rest of the chromosome applies to them no
differently. That is a cleaner statement than the bare null was, because it
removes the positional confound rather than explaining the null away — but it is
still a null, and it is one of several (section 4.1).

**It does not yet generalise across species.** The same prediction was
registered for *C. tropicalis* (`ANALYSIS_PLAN.md` v1.21, registered before the
data existed) and returned **not confirmed**. The direction held — LOH 7.42%
inside the terminal 50 kb against 2.98% outside, burden +0.044, fold 1.90, with
25 of 34 isolates positive — but neither the rotation null nor the matched null
reached significance (Holm p = 1.0 for both). The registered decision rule had no
branch for a positive direction that clears no threshold; that gap is recorded as
a drafting defect in the plan rather than resolved after the fact
(`data/validation/ctropicalis_telomere_v1_21_verdict.md`). Telomere-proximal LOH
is, for now, a *C. albicans* result that a second species leans toward without
confirming.

### 3.4 Standard workflow

One locus, end to end, with every figure below produced by the code in Listings
1-3 at version 1.0.0 and reproduced in the Python and R companion documents.

A call with 30 reference and 30 alternate reads is as clean a heterozygote as a
caller will emit: the posterior puts 0.999988 on *het* and 1.66e-06 on *hom
alt*. Asked the question the clinic cares about — is any wild-type copy left? —
the library's answer depends on what else is known about the locus, and the
point of the section is that the answer moves a long way without the read data
changing at all:

| what is known about the locus | P(no wild-type copy) |
|---|---|
| the call alone, LOH unlikely (P = 0.02) | 0.0000 |
| the call alone, LOH likely (P = 0.80) | 0.0000 |
| a second resistance call 3 het-sites away | 0.0731 |
| a second resistance call 20 het-sites away | 0.3192 |
| that second call proven to be in *trans* | 1.0000 |

The first two rows are the honest limit of a single call. A confidently
heterozygous site has essentially no probability of having lost its wild-type
copy, and raising the LOH prior from 0.02 to 0.80 does not change that to four
decimal places — the prior acts multiplicatively on an already negligible
`hom_alt` term. Reporting this is deliberate: the LOH layer earns its place at
ambiguous calls and at compound loci, not at clean heterozygotes, and a reader
who expects the prior to dominate everywhere should see that it does not.

Rows three to five are where the representation does work a genotype cannot.
The second call is itself heterozygous, so neither variant alone removes the
wild-type protein; whether the isolate has a functional copy depends on whether
the two sit on the same homologue. At 3 het-site steps the block-switch model
gives P(trans | unresolved) = 0.0770 and the joint answer is 0.0731; at 20
steps the model gives 0.3360 and the answer is 0.3192. If phasing resolves the
pair into *trans*, the answer is 1.0000 — no wild-type copy at all. The same
two variant records therefore support answers spanning 0.0731 to 1.0000
depending only on phase, which is the quantity a presence/absence readout
discards.

Where the library cannot answer, it says so rather than defaulting. With no LOH
track supplied, the estimate carries `loh_assessed = False` and the caveat *"LOH
not assessed at this locus; estimate uses the genotype posterior without an LOH
update"*, so a downstream consumer can tell a computed 0.0000 from an
unassessed one. Section 3.6 lists the other refusals.

### 3.5 The posteriors are calibrated

This is the load-bearing section and the direct analogue of pyhgf's parameter
recovery.

**Simulation-based calibration of the LOH HMM** (**Figure 7**;
`data/validation/hmm_sbc.md`): 200 replicates, 36,000 windows scored.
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

### 3.6 What the representation buys, and what it does not

Report the derived-state comparison **with its weakness stated in the text,
not hidden**: a presence/absence representation cannot separate heterozygous
from homozygous-alternate states by construction, so its ~0.50 accuracy and
0.000 specificity on the synthetic grid quantify the size of the gap under a
stated prevalence but are partly definitional. This is said plainly here
because a reviewer will otherwise say it first.

The load-bearing claims are 3.1, 3.2 and 3.4, not this comparison.

### 3.7 Clinical significance, and the limit of what is shown

This section states what the representation is clinically relevant *to*. It does
not claim a clinical benefit; the pre-registered tests of that are null and are
reported in 4.1.

**The reference database omits the variable its own records depend on.** FungAMR
is the curated resource the field uses to interpret fungal resistance variants.
Across its 35,792 records it carries **no structured field for zygosity, allele
fraction or copy number**, and mentions zygosity in free text for 130 records,
0.36%. Meanwhile 24,602 of those records, 68.7%, concern diploid species in
which zygosity determines whether the reported variant can act at all. The gap
is not an argument about clinical practice but a countable property of the
resource, verifiable from the released table.

**The omitted information is present in clinical data at scale.** Section 3.1
measures it directly: 68.6% of 7,141 resistance-gene calls across 81 isolates
from eight published cohorts are heterozygous (95% CI 64.8-72.4%), and 64.5%
when the one constructed cohort is excluded.

**Using a laboratory prior clinically can understate the answer several-fold.**
The measured block-switch prior differs between laboratory-adjacent and
divergent clinical genomes (3.2). For an identical variant record the two put
P(no wild-type copy) at 0.042 and 0.272 -- a 6.5-fold difference produced by the
prior alone, in the direction of under-calling risk on the clinical genome. This
is why the packaged value is a replaceable default and the software measures its
own replacement.

**On real data the representation avoided asserting resistance it could not
support.** On the truth set, two ERG11 substitutions in a resistant isolate were
recovered and the same two in a susceptible isolate were not (TP/FP/FN/TN =
2/0/0/2; precision and recall 1.000, Wilson 95% CI **0.34-1.00**). Six further
resistance matches were returned carrying caveats rather than asserted. Four
evaluable calls cannot estimate accuracy and we do not present this as a
benchmark -- the interval is as wide as the point estimate is clean. It
illustrates the intended behaviour: evidence conflicts surface as caveats
instead of being resolved silently in either direction.

Together these bound the claim. The information zygosity carries is absent from
the field's reference resource, present in two of three clinical resistance
calls, and capable of moving the answer several-fold when the prior is taken
from the wrong genome. Whether acting on it improves a clinical decision is a
separate question, and one this paper does not answer.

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
  improves MIC prediction over a binary call was **null in both
  registered cohorts**: the matched-substitution secondary
  (Freedman-Lane p = 0.4194, delta-AIC +1.24, n = 25) and the
  *C. tropicalis* national-survey primary (p = 0.1019, delta-AIC -0.26,
  n = 50). The two fail in opposite directions -- the first costs
  out-of-sample accuracy, the second improves it by 9.3% without
  reaching any pre-committed threshold -- and both are limited by the
  same thing: only two isolates per cohort carry any identifying
  difference between the two predictors. The endpoint is reported as
  unidentified in these cohorts, not as refuted.
- A third registered test (v1.23) built the cohort those two failures
  specify -- every discordant call in the project, 17 calls over 13
  isolates and 8 patients, selected on v1.19's own criterion -- and was
  **null as well** (p = 0.236, delta-AIC +1.13, increment -9.07 against a
  cluster-robust SE of 7.36). Selecting on discordance did not produce
  spread: the posteriors pile against zero, none above 0.30, and the
  calls are dominated by ERG11 polymorphisms this paper already sets
  aside. Three registered tests have now failed upstream of the model.
  On public data this is an annotation-correctness instrument, not a
  phenotype-prediction one, and the paper states that as the finding.
- The registered serial within-host primary was also null (Spearman
  rho = 0.464, permutation p = 0.1800, 10 series; rho = 0.053, p = 0.8728 on
  12 combined series). **Figure 3** plots those transitions against the measured
  MIC change. It is shown because a null is easier to judge from the scatter
  than from a coefficient, and the scatter is what makes clear that the series
  are too few and too short to settle the question in either direction.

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

## Figure legends

**Figure 1. The zygosity posterior and the buffering joint are calibrated on
synthetic truth.** (A) Posterior probability assigned to the true zygosity
state across simulated allele-fraction and depth combinations. (B) The joint
quantity P(no wild-type copy) at synthetic sites carrying loss of
heterozygosity. Both panels use simulated data, where the generating state is
known; `fig1_calibration.png`.

**Figure 2. What a hard genotype call discards.** (A) Per isolate, the number of
resistance-gene calls whose zygosity collapses when a fixed genotype threshold
replaces the posterior. (B) Candidates that are unbuffered — no wild-type copy
remaining — yet invisible to a presence/absence readout. (C) The same question
against synthetic truth, where the answer is known: is any wild-type copy left?
`fig2_missed_calls.png`.

**Figure 3. Zygosity transitions against MIC change in serial cohorts.** Twelve
serial series; each point is a transition between successive isolates of one
patient, plotted against the change in measured fluconazole MIC.
`fig3_cohort.png`.

**Figure 4. The LOH atlas and its held-out replication.** (A) Fraction of
recurrent windows recovered in the held-out partition. (B) Usable runs at >= 90%
genome coverage in each partition, against the 45 logged per partition.
`fig4_atlas.png`.

**Figure 5. LOH is concentrated, not uniform.** Observed count of polymorphic
LOH windows against a label-permutation null. `fig_concentration.png`.

**Figure 6. Where the LOH concentration is, and is not (post hoc).** (A) LOH
burden at each annotated feature class, as the LOH rate inside the class minus
outside, with the pooled 130-run null mean marked. (B) The telomere-proximal
gradient, peaking at 40-50 kb. Note that the per-row p-values in panel A are
the **pooled, unmatched** Holm-adjusted values, which is what the panel label
states; the matched-null values quoted in section 3.3 are the ones the paper
claims, and they differ because matching on mappability, GC and covered
fraction is what separates a real enrichment from a coverage artifact.
`fig_features.png`.

**Figure 7. Simulation-based calibration of the LOH HMM.** Randomised
probability integral transform over 200 replicates and 36,000 scored windows.
Uniformity indicates the posteriors are calibrated under the model family they
assume. `fig_hmm_sbc.png`.

**Figure 8. Library architecture.** How a VCF enters, what each layer adds, and
where the library refuses to answer. `fig_architecture.png`.

**Figure 9. A measured phase law replaces an assumed asymptote.** (A) Observed
fraction of read-resolved heterozygous pairs in trans against the number of
intervening heterozygous sites, for each of the six dual-platform isolates
(points, one colour per isolate; ONT coverage subsampled to 35.4x in every
case). Solid line, the two-parameter saturating exponential fitted by binomial
maximum likelihood to all 12,890,743 resolved pairs pooled, A = 0.097 and
tau = 2.26 het-site steps. Dashed line, the published block-switch model with
its asymptote assumed at 0.5, which is 5.2x the measured value. (B)
Leave-one-isolate-out cross-validation: excess held-out negative
log-likelihood per resolved pair relative to the best model, with each isolate
in turn withheld from fitting and scored. The three-parameter floor-plus-switch
model is best by a margin of 0.000065 over the two-parameter saturating
exponential, while the fixed-asymptote model is worse by 0.012391 -- 190 times
larger. The ordering shown is the same for all six isolates scored separately.
`fig_phase_law.png`.

**Graphical abstract.** Each existing approach is exactly wrong in the case the
library is built for. `graphical_abstract.png`.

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

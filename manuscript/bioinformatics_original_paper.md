# Ploidy-aware probabilistic annotation of antifungal resistance variants

*Original Paper — Genome Analysis*

**Harshini Suresha**

King's College London, London, UK

Correspondence: harshini.suresha@kcl.ac.uk

---

## Abstract

### Motivation

Antifungal resistance annotation reports whether a catalogued resistance
mutation is present. In *Candida albicans*, an obligately heterozygous diploid,
presence is not the phenotypically relevant quantity: a heterozygous resistance
allele is buffered by its wild-type homologue, as allele-replacement
experiments show directly. No annotation tool reports whether any wild-type
copy remains; the parameters needed to compute it are assumed rather than
measured; and the magnitude of the effect on resistance phenotype has never
been quantified, in either direction.

### Results

mycoamr computes P(no wild-type copy) from read counts with calibrated
uncertainty, propagating allelic depth, declared ploidy, phasing and inferred
loss of heterozygosity. Two parameters that published practice assumes are
measured here instead. From 12 890 743 read-resolved heterozygous pairs the
unresolved-phase *trans* probability among read-resolvable pairs is 0.097 in
*C. albicans*, not the assumed 0.5, and substituting it cuts held-out error by
56% in six of six isolates. Fitting the long-range asymptote itself, rather
than reading it off a flat model that cannot represent the distance dependence
the data show, puts it at 0.163 (95% profile CI
[0.160, 0.372]) in *C. albicans* and
0.244 ([0.243, 0.433]) in
*C. tropicalis* — **below 0.5 in a model free to return 0.5, but bounded
rather than pinned**. Two pre-registered replications then asked whether that
number travels. In a second *C. albicans* study it does: 0.1083 (95% CI
[0.1076, 0.1090]) over 765 719 pairs, inside a window fixed in advance. In
*C. tropicalis* it does not: 0.1908 ([0.1902, 0.1913]) over 1 979 816 pairs,
far outside it. **The assumption of 0.5 is wrong in both species, by more than
any correction for multiplicity could absorb, but the
value is species-specific — so mycoamr ships the measurement, not the
constant.** The mean conversion tract is selected at 100 kb in six of six
folds, never the assumed 1 Mb. Expected calibration error against an orthogonal caller is
0.003-0.011, and across 81 811 sites called by two independent callers their
hard calls disagree at 6.3% while the posterior matches the other caller at
98.9%. In a pre-registered test on 28 *C. tropicalis* isolates of an
independent cohort, called with a second variant caller, the posterior beat a
model-free allele-fraction rule in 28 of 28 isolates (mean paired Brier
difference 0.0172, 95% CI [0.0168, 0.0176]). Seven pre-registered endpoints
returned nulls. The informative one bounds the central prediction: on the one
public cohort carrying both retained heterozygosity and phenotype variance,
119 *C. tropicalis* isolates powered to 1.125 MIC doublings, any effect of
P(no wild-type copy) on minimum inhibitory concentration lies below that
bound. Four of the remaining arms could not have reported an effect of any
size, which we diagnose rather than present as evidence of absence.

### Availability and implementation

mycoamr is open source and available at
https://github.com/Harshini-Suresha/mycoamr under the MIT license. An
archived release (v1.1.0) is available at https://doi.org/10.5281/zenodo.25265235.

### Contact

harshini.suresha@kcl.ac.uk

### Supplementary information

Supplementary data are available at *Bioinformatics* online.

---

## 1 Introduction

Azole resistance in *Candida* species arises through a small, well-catalogued
set of mutations, principally in *ERG11* and in the transcription factors that
regulate efflux (Ford *et al.* 2015). Current annotation tools report these as presence or absence:
a variant call matching a catalogued resistance mutation is reported as that
mutation, and the isolate is annotated accordingly.

For a haploid organism this is adequate. For *C. albicans* it is not.
*C. albicans* is an obligately heterozygous diploid that does not undergo
meiosis, and a resistance mutation arising on one homologue leaves the
wild-type allele on the other. The wild-type enzyme continues to be produced,
and the resistance phenotype is partially or wholly buffered. This is not a
hypothesis: it has been demonstrated directly by allele replacement, in
*C. albicans* and in *C. parapsilosis*, by constructing the heterozygote and
the homozygote in a common background and measuring each (Coste *et al.* 2006; Heilmann *et al.* 2010; Hartuis *et al.* 2024; Després
*et al.* 2025). An early and rarely cited
instance makes the point sharply: replacing a single *ERG11* copy in the
Darlington strain produced only a modest increase in resistance, while
homozygous substitution went considerably further (Kakeya *et al.* 2000).

The phenotypically relevant quantity is therefore not whether the mutation is
present but **whether any wild-type copy remains**. That depends on zygosity, on
copy number, on phase when two mutations occur in one gene, and on loss of
heterozygosity, which removes the buffering homologue and is a recognised route to azole resistance (Coste *et al.* 2007; Todd *et al.*
2019; Vande Zande *et al.* 2024; Scott *et al.* 2026). None of these is reported by any current annotation tool,
and the parameters required to combine them are, in current practice, assumed.

The same question is asked in human cancer genomics, and answered differently.
Tools exist there to decide whether a tumour retains a wild-type allele at a
variant site, and at least one reports it probabilistically. They are not
transferable: they require tumour purity and an external copy-number caller,
they model clonality rather than mitotic loss of heterozygosity in a stable
diploid, and they carry no resistance-variant catalogue. A bounded prior-art
search (Table 2; Supplementary Section S10) found no tool that reports a
zygosity posterior for a fungal resistance variant, and no published analysis
that treats fungal resistance annotation as a question about the surviving
copy rather than about the mutation's presence. Two recent preprints bear on this
reasoning without occupying it. One builds explicit diploid, zygosity-aware
representations into DNA language models (El Rashidy *et al.* 2025), which is
convergent in reasoning and disjoint in application: its tasks are ancestry
classification and gene expression, not variant effect, and it addresses no
resistance phenotype. The other predicts variant effects from genomic
foundation model embeddings without treating zygosity as an input (Pearce *et
al.* 2026), but stratifies one validation by it, and the split is the
premise of this work stated from the outside: among carrier cell lines,
predicted splice and nonsense-mediated-decay effects validated in 19 of 23
cases (83%) where the variant was present on all gene copies, against 28 of 59
(47%) in heterozygous carriers, which the authors attribute to the wild-type
allele diluting the mutant signal. **An independent group, using an unrelated
method on human disease variants, measures the effect we argue should be
modelled rather than tolerated as noise.** Their numbers rest on 23 and 59
carriers and on a splice and decay subset, so we read them as corroboration of
the premise and not as a quantity to calibrate against. A parallel effort
predicts antifungal resistance from population-genomic footprints (Jay *et
al.* 2026), a different route to the same clinical question that does not
model the surviving copy.

We set out to establish whether P(no wild-type copy) can be measured from
routine short-read data with stated uncertainty, and whether that measurement
improves prediction of azole resistance. **The first aim was achieved and the
second was not**, and we report both. The software, the pre-registrations, the
failed endpoints and the reasons they failed are released together.

---

## 2 Materials and methods

### 2.1 The annotation model

mycoamr annotates a VCF against FungAMR (Bedard *et al.* 2024), matching
variants by gene and protein-level substitution and carrying FungAMR's signed
confidence scale, in which positive values indicate resistance, negative values
sensitivity, and magnitude runs from 1 (strongest evidence) to 8 (weakest).
Annotation returns, for every matched variant, the posterior over genotype
states, P(no wild-type copy), and the caveats bearing on that estimate.
The modules that carry this out, and the evidence passing between them, are
shown in Fig. 1.

### 2.2 Probabilistic zygosity

Given reference and alternate read depths at a site, a beta-binomial posterior
over hom-ref, heterozygous and hom-alt states is computed, with the
overdispersion parameter fitted and priors (0.6, 0.3, 0.1) fixed a priori.
P(no wild-type copy) combines this posterior with the probability that the site
lies in a loss-of-heterozygosity tract, with a residual heterozygosity rate of
0.02 within tracts. Both constants are fixed rather than fitted, and their
influence on the headline metric is reported for the grid tested (Supplementary
Section S3).

### 2.3 Loss of heterozygosity

Loss of heterozygosity is inferred genome-wide, not per variant: heterozygous
site density is computed in 10 kb windows and compared against the genome
median by a two-state hidden Markov model. The inference therefore requires the
whole callset and cannot be reproduced from a variant subset.

### 2.4 Phase

When two mutations fall in one gene, whether they lie in *cis* or in *trans*
determines whether a wild-type copy remains. mycoamr resolves phase from
overlapping reads where coverage permits, and otherwise applies a prior. That
prior rises with separation from a per-heterozygous-site switch probability
*q* towards a long-range asymptote *a*: a pair *k* heterozygous-site steps
apart is taken to be in *trans* with probability *a*(1 - (1 - 2*q*)^*k*),
optionally damped by a per-base survival factor. Setting *a* = 0.5 recovers
the random-assignment limit, in which phase carries no information at long
range. We make *a* an explicit parameter rather than fixing it, and measure it
in Section 3.3.

### 2.5 Validation data and pre-registration

Validation used public *C. albicans* and *C. tropicalis* short-read data
(accessions in Supplementary Table S1). Every inferential endpoint was
registered in a version-controlled analysis plan before the data were
inspected, with its threshold, its primary comparison and its failure modes
stated in advance; the plan's SHA-256 is recorded in each result artifact.
Registered endpoints that returned nulls are reported here alongside those that
did not. Software is MIT, tested by 1,336 automated tests across six
continuous-integration jobs, and every numeric claim in this paper is backed by
a committed artifact whose integrity is checked by an automated provenance gate.

---

## 3 Results

### 3.1 Pipeline overview

mycoamr takes a VCF with allelic depths and a
coverage track, and returns for every FungAMR-matched variant a genotype
posterior, the probability that the site lies in a loss-of-heterozygosity
tract, and the joint P(no wild-type copy). The stages are described
in Section 2 and their individual validation follows.

### 3.2 The posterior is calibrated, and so is the LOH model

On synthetic data at depths from 10 to 200, the zygosity posterior tracks the
calibration diagonal, with expected calibration error falling from 0.024 at
depth 10 to 0.001-0.003 above depth 60 (Fig. 2). Scored against an
independent caller's genotypes on real data, expected calibration error is
0.003-0.011.

The loss-of-heterozygosity model is checked more strictly, by simulation-based
calibration under its own generative model: 200 replicates, 36,000 windows,
with the randomised probability integral transform binned into deciles. A
correctly implemented sampler returns a uniform histogram, and uniformity
cannot be rejected (chi-squared 13.6, 9 d.f., *P* = 0.1361), with calibration
error 0.0021 over the same deciles (Fig. 2c). This calibrates the posteriors
under the model family they assume and does not validate the emission
distribution against real caller output.

That limit has teeth: simulation-based calibration draws its data from the same
geometric prior it checks, so it cannot detect a prior that misses reality. We
therefore fitted the mean tract length on held-out studies rather than assuming
it. Over 80 isolates and 113,680 covered windows, leave-one-out fitting
selected 100 kb in all six folds and never the 1 Mb assumed, gaining 0.115 nats
per window against a pre-registered margin of 0.002. Yet only 385 windows
(0.34%) change call. The Poisson emission term dominates the posterior at these
heterozygous depths, so a transition prior wrong by an order of magnitude
leaves the output almost unaffected. This cuts against Section 3.3, where
measuring an assumed constant did change the answer, and the contrast is the
point: whether an unmeasured prior matters is empirical, not presumed. We leave
the default at 1 Mb so every artifact here reproduces byte-identically.

Calibration shows the posterior is well-behaved; it does not show the model
finds a tract it was not told about. We therefore simulated 200
genomes carrying one injected tract each, 500 kb to 1.5 Mb at uniformly drawn
positions, and asked whether the scan recovered them (v1.45, registered before
the harness existed). It recovered **200 of 200** at 50%
reciprocal overlap, placed their edges to a median of **2,720 bp**
-- below the 10 kb window, the finest the scan resolves -- and made no call
that failed to overlap the truth. Recovery was identical at the fitted 100 kb
prior, consistent with the insensitivity above. **This tests the inference, not
the biology.** The tracts come from the generative process the model assumes,
at a contrast real data will not always offer; we have no cohort with
orthogonally determined LOH boundaries, so recovery of real loss of
heterozygosity remains unestablished, and we claim only that the machinery is
sound.

### 3.3 The trans prior is far below the assumed 0.5 in both species, but its value is species-specific

The asymptote *a* of Section 2.4 is not, as far as we can establish, a
quantity anyone has measured. Read-backed assemblers resolve phase only where
reads overlap and claim nothing beyond read length [@patterson2015whatshap;
@edge2017hapcut2]. Population models of the Li-Stephens family accumulate a
per-step switch probability, so their long-range limit is random assignment,
with two distant heterozygous sites as likely in *trans* as in *cis*
[@li2003modeling]. The 0.5 we test against is therefore the limiting behaviour
of that model class, and the convention adopted where no information exists --
not a published measurement, and we do not claim otherwise. What is at stake is
whether phase really does randomise at long range in these genomes. We measured
*a*, and then tested whether the measurement predicts.

Across six isolates and **12,890,743 read-resolved heterozygous pairs**, the
*trans* probability among read-resolvable pairs is
**0.097 (95% CI 0.090-0.104)**.

**That figure is a near-range fraction, not the asymptote, and we report it as
such.** It comes from the flat model, which fits one constant to pairs at most
600 bp and eight heterozygous-site steps apart. In 14 of the 15 isolates with
committed per-bin records, a distance-dependent model fits better than flat --
by 119 to 2,461 AIC units -- so P(*trans*) demonstrably rises with separation
inside the measured range, and a flat average over close pairs must sit below
whatever it rises towards. None of the four models in our original set
estimates that limit: three of them hold it at 0.5 by construction.

We therefore fitted it (v1.47), as *a* in
P(*trans* | *k* steps) = *a*(1 - (1 - 2*q*)^*k*), with a per-base-pair term and
a profile-likelihood interval. **A model free to return 0.5 does not return
it.** The asymptote is **0.163 (95% profile CI
[0.160, 0.372])** in *C. albicans* and
**0.244 ([0.243, 0.433])** in
*C. tropicalis*, and this model beats all four earlier ones in **15 of 15**
isolates. In every isolate the fitted asymptote exceeds that isolate's flat
constant, by 1.3 to 1.5 fold, as the rise requires.

Two qualifications belong with those numbers. The intervals are
0.21 and 0.19 wide against a pre-registered cap
of 0.20, so **the asymptote is bounded below 0.5, not pinned**: against the
point estimates 0.5 is high by about 3.1-fold and 2.1-fold, and against the
upper confidence limits by only about 1.3-fold. And *a* is a model-based
extrapolation -- 99.9% of resolved pairs lie within 400 bp, so nothing here
observes long-range phase directly, and the interval does not cover error in
the functional form. The *C. albicans* asymptote rests on the three isolates
of the second study, whose per-bin records are committed; the original six
are not refitted. The estimate is stable: fitted on any five of the six
isolates it lies between 0.0950 and 0.1000.

**The measured value predicts held-out phase far better than the assumption
does.** Scoring by leave-one-isolate-out binomial log-loss per pair — fit on five
isolates, predict the sixth, score against its observed phase — the assumed 0.5
gives 0.693147 and the measured value gives 0.304551, **a 56.1% reduction, in six
of six held-out isolates** with almost no spread (Fig. 3). Held-out calibration
error across separation bins is 0.0065. This is the one place in this work where
a measured quantity is shown to improve prediction against ground truth on data
excluded from its own fit.

**The separation-dependence, however, does not earn its parameters, and we report
that because we pre-committed to doing so.** A constant fitted to the training
isolates scores 0.305617 against the saturating exponential's 0.304551 — an
advantage of 0.35%, below the 0.002 margin per pair fixed before the comparison
was run (registered endpoint v1.34). Most pairs lie at small separations where
the exponential has barely risen. **We therefore report a measured asymptote
rather than a law**: the level is worth a great deal and the shape is worth
almost nothing, and the two-parameter form is a convenient fit that
cross-validation does not support over a constant.

**Does the number travel? We registered two replications to find out, and
they disagree with each other in an informative way.** The six isolates above
are one species and, bar the reference strain, one study — two weaknesses, not
one. Endpoint v1.42 tests the source: three *C. albicans* isolates from an
unrelated BioProject (Scott 2026), 765 719 read-resolved pairs, pooled
asymptote **0.1083, 95% CI [0.1076, 0.1090]** — inside the [0.070, 0.130]
window fixed before the answer was known. Endpoint v1.41 tests the species:
twelve *C. tropicalis* isolates, 1 979 816 pairs, pooled asymptote **0.1908,
95% CI [0.1902, 0.1913]** — the primary criterion met, since that is nowhere
near 0.5, but **the secondary failed**, since it is nowhere near 0.097 either.
Leave-one-isolate-out, the measured value still beats the assumed 0.5 by
0.166 to 0.229 per pair in twelve of twelve. Holm across the two replication
primaries, as registered, leaves both standing.

**So the argument replicates and the constant does not.** Taking 0.5 as the
long-range asymptote is wrong in both species and in three independent sets of
isolates; taking 0.097 as a transferable default is wrong outside
*C. albicans*. We therefore do not recommend adopting 0.097. We recommend
measuring the prior per genome, which `mycoamr calibrate` exists to do, and we
note that the library already documented this non-transferability — its
reference constants differ 6.5-fold between a typical and a divergent genome —
before either replication was run. Within *C. albicans* the number is directly
usable, and the second study is evidence that it is not an artefact of the
original six isolates.

We report the failed secondary because we pre-committed to reporting it. The
window was fixed before the measurement existed and is not widened here to
accommodate 0.1908.

The library reflects this rather than only reporting it. `MEASURED_MEAN_TRACT`
and `MEASURED_P_TRANS_UNRESOLVED` ship the fitted tract length and the
*C. albicans* asymptote beside the conventional values, which are retained
only because the comparisons above are defined against them and are documented
as assumptions rather than recommendations; `p_trans_unresolved_for` returns
nothing for a species we have not measured, so a caller wanting 0.5 must name
it; and the caveat raised whenever an unresolved partner makes this prior
load-bearing now names `mycoamr calibrate` as the remedy. *C. tropicalis* is
deliberately absent from the shipped table while the single-study question
above is open.

### 3.4 Where independent callers disagree, the posterior does not

Hard genotype calls from bcftools and DeepVariant — one classical, one deep
learning — disagree at 6.3% of the 81,811 sites where both emit a call. The
read-count posterior's maximum *a posteriori* genotype matches the other
caller's call at **98.9%** of those same sites (Table 1). **The posterior
therefore agrees with an independent caller better than that caller's hard
calls agree with ours, in all four isolates with no exception.**

The advantage is largest where the callers agree least, rising from 1.8
percentage points in the best-agreeing isolate to 12.3 in the worst, while
calibration error rises only from 0.0031 to 0.0114. Four isolates cannot
establish a trend and the perfect rank ordering they give would arise by chance
one time in twelve; we report the direction because it is the one the
representation predicts, not as a demonstration. The disagreement is
concentrated at sites bcftools calls heterozygous and DeepVariant calls
homozygous-alternate, which is precisely the boundary the method exists to
resolve. This is agreement, not accuracy: neither caller is a reference
standard, and no precision or recall is derived from it.

**Scaled to 28 isolates, the direction holds; a registered slope test agrees.**
The caveat above -- that four isolates cannot establish a trend -- was
addressed by calling 24 further isolates with the same pipeline and scoring a
protocol registered before any of them existed. The posterior's agreement with
the orthogonal caller exceeds the callers' agreement with each other in **27
of 28 isolates**. The registered primary regressed `map_agreement` on
`gt_agreement` against a null of slope 1, which is what a posterior that
degrades on hard isolates exactly as the hard caller does would give: the
observed slope is **0.0079**, 95% bootstrap CI [-0.205, 0.086], so the upper
bound falls below 1 and both pre-committed criteria are met (the second
required an advantage in at least 24 of 28).

Two limits are owed. Three of the four original isolates come from one cohort
(Coste et al., 2007), a dependence recorded in the released input file and
carried into the scored result rather than resolved. And the test's criteria
are passed by a predictor that ignores the data entirely: a constant emitting
one answer has no variance, so its slope is zero and it beats the hard caller
on every isolate. v1.36 therefore shows the posterior does not track isolate
difficulty and is not the hard caller relabelled; it does not show the
posterior is accurate in absolute terms.

**A proper scoring rule closes that specific gap.** Against the orthogonal
caller's genotypes, the posterior's multiclass Brier score was compared with
climatology -- each isolate's own empirical genotype frequencies, which is the
best constant available and is fitted in-sample on the data it is scored
against. A constant predictor *is* climatology and scores exactly zero by
construction, so the control that passes the slope test fails this one before
any data is seen. The registered result is a mean Brier skill score of
**0.975**, 95% CI [0.968, 0.980], positive in **28 of 28**.

That number should not be read as a measure of the model's quality. A skill
score near 1 reflects how easy climatology is to beat once a predictor may
look at read counts: a crude allele-fraction rule with no model -- thresholds
at 0.2 and 0.8, flat 0.9/0.05 probabilities -- scores 0.919 and also beats
climatology on all 28. Against that harder baseline the posterior remains
ahead, by a mean paired Brier difference of 0.056 in 27 of 28 isolates, and
that is the comparison worth defending. It was computed after the registered
result and is therefore exploratory.

**The confirmatory version of that comparison is positive, at a third of the
exploratory effect.** It was registered with the comparator's constants, the
metric, both thresholds and the isolate set all fixed in advance, then run on
28 *C. tropicalis* isolates from an independent cohort (Fan et al., 2023) for
which no posterior had been computed. Because scoring a posterior built from
bcftools' own allele depths against bcftools' own genotypes would be circular,
the endpoint required a second caller: all 28 were called with DeepVariant
against the *C. tropicalis* MYA-3404 reference, and 28 of 28 yielded calls, so
the pre-committed floor of 24 for declaring the endpoint uninterpretable was
never approached. The posterior is ahead by a mean paired Brier difference of
**0.0172**, 95% bootstrap CI over isolates [0.0168, 0.0176], positive in **28
of 28** isolates; both pre-committed criteria -- a CI lower bound strictly
above zero, and an advantage in at least 24 of 28 -- are met.

The confirmatory margin is about a third of the exploratory 0.056, which is the
ordinary behaviour of an effect first measured on the data that suggested it.
What survived confirmation is the sign and its consistency, not the magnitude:
no isolate favours the thresholding rule, but both predictors score close to
0.92 against climatology and so agree far more than they differ. The claim this
supports is therefore narrow -- that the probabilistic treatment beats fixed
allele-fraction thresholding on a species for which its priors were not tuned,
by a small margin whose interval excludes zero -- and it says nothing about
that margin mattering clinically, nor anything beyond *C. tropicalis* at these
depths.

**Table 1.** Hard-call agreement between two independent callers, against the
read-count posterior's agreement with the same caller's genotypes, over sites
where both callers emit a call. ECE, expected calibration error.

| Isolate | Shared sites | Hard-call GT agreement | Posterior MAP vs other GT | Gap | ECE |
|---|---:|---:|---:|---:|---:|
| SRR1542425 | 9,442 | 0.8603 | 0.9836 | +0.1233 | 0.0114 |
| SRR1544598 | 12,538 | 0.8855 | 0.9778 | +0.0923 | 0.0085 |
| SRR1544616 | 19,384 | 0.9302 | 0.9908 | +0.0606 | 0.0057 |
| SRR1544621 | 40,447 | 0.9750 | 0.9927 | +0.0177 | 0.0031 |
| **Pooled** | **81,811** | **0.9375** | **0.9889** | **+0.0515** | — |

**The shared-site denominator flatters every number above, measurably.**
Restricting to sites both callers report discards those they disagree about
most. Over the union, where a site only one caller reports counts as
disagreement about whether a variant exists, DeepVariant and FreeBayes (Garrison and Marth, 2012) agree at
15.444% rather than 94.480%, shared sites being 16.3% of the union. The 98.9%
above therefore describes sites two callers already agree exist, and we report both
denominators. The posterior tracks that
structure: mean maximum confidence is 0.9585 at sites one caller reports,
0.9833 at two and 0.9921 at three, least certain exactly where callers
conflict. Neither rate is an error rate for mycoamr; both describe its input.

### 3.5 A trained network beats the analytic posterior, and the registered verdict is still negative

Whether a learned model would outperform the analytic posterior was registered
with a margin before the comparison ran: an improvement of 0.05 was required.
The network improved accuracy by **0.0117** — 0.9551 to 0.9668, bootstrap 95%
CI [+0.0105, +0.0130].

**That interval excludes zero. The network is reliably better. The registered
verdict is negative and is recorded as negative.** The margin was not moved
afterwards and the architecture grid was not widened. We report this because a
pre-registration that only ever returns the convenient answer is not a
pre-registration, and a reader weighing our other registered verdicts is
entitled to see one that went against the instrument we build.

The registration also predicted that any network advantage would be an artifact
of learning the offset distribution and would collapse out of distribution. The
opposite occurred: at copy numbers 10 and 12, never trained on, the network
scores 0.9480 against the analytic posterior's 0.8370. That arm was registered
to be reported separately and not pooled, and it localises the remaining
headroom at high copy number.

### 3.6 On synthetic truth, presence-based calling is no better than chance

Where genotypes are known, the comparison is unambiguous. On synthetic
variant-carrying sites, presence-only annotation reaches accuracy of
**0.48-0.52 at every depth tested**, with specificity of **zero** on
heterozygous sites: it asserts every carried variant, which is correct whenever
the variant is homozygous and wrong whenever it is buffered. Hard-threshold
genotype calling does better but still misses **9-17% of true homozygous-alternate
sites at depth 30 and above**, each of which is an unbuffered resistance call
reported as heterozygous.

Because no compared tool emits a zygosity posterior, we score the *derived
state* each representation can express — whether any wild-type copy remains —
rather than scoring tools on outputs they do not produce. The capability
comparison (Table 2) records what each tool reports: none emits a zygosity
posterior, a phase-aware compound heterozygote call, or a
loss-of-heterozygosity-aware resistance call.

### 3.7 In real isolates the two representations disagree at scale

Across **8,918,330 measured sites in 73 isolates**, **376,798 (4.22%)** hard
genotype calls disagree with the read-count posterior's maximum *a posteriori*
state, and **406,514 heterozygous calls (4.56%) carry a maximum posterior below
0.9** — sites where the called genotype is the most probable one but not
confidently so. The per-isolate disagreement rate is tightly distributed (median
3.79%, interquartile range 3.20-4.56%, maximum 12.46%), and the pooled rate is
unchanged from the four isolates on which this comparison was first run (4.03%),
so the effect is not a property of a small chosen set.

Panel-gene analysis identifies heterozygous variants that reach
P(no wild-type copy) >= 0.5 through a same-gene partner: unbuffered candidates
that no presence-based or genotype-based rule can surface, because the quantity
depends on the pair rather than on either variant alone. **This count depends
strongly on the unresolved-phase prior, and we report it at the value measured
in Section 3.3 rather than at the value the literature assumes.** These
isolates are *C. albicans*, so the applicable measurement is the *C. albicans*
one; Section 3.3 shows the value does not carry to *C. tropicalis*, and we do
not apply it there. At the measured
asymptote of 0.097 there are **88 such variants in 24 of the 73 isolates**; at the
assumed 0.5 there are 10,677 in all 73. The assumption inflates the count
121-fold and converts a minority phenomenon into an apparently universal one.
We report the smaller figure because it is the one our own measurement supports.

The disagreement and uncertainty counts above do not depend on this prior and
are unchanged between the two settings. All of these are counts of states a
hard-call representation cannot express, not accuracy against truth; no isolate
here has a known genotype and no precision or recall is derived from them.

One contrast makes the practical difference concrete. In the same resistant
isolates, *ERG11* K143R is homozygous-alternate with P(no wild-type copy)
approaching 1.0, while *ERG11* F126L is a buffered heterozygote at approximately
0.0. **A presence-based tool reports both identically.** One has lost its
wild-type copy and one has not (Fig. 4).

**Table 2.** Capability comparison against tools that annotate fungal
resistance variants, from a bounded prior-art search (December 2026; see also
Gador-Whyte *et al.* 2026). MARDy 2.0 (Webber *et al.* 2026) is an interactive
web platform over the same FungAMR evidence mycoamr consumes, not a VCF
interpreter. The comparison records what each tool reports, not how accurately
it reports it.

| Capability | mycoamr | Presence-based annotators | ChroQueTas | MARDy 2.0 | Oncology zygosity tools |
|---|:---:|:---:|:---:|:---:|:---:|
| Resistance-variant catalogue | yes | yes | yes | yes | no |
| Short-read VCF input | yes | yes | no (assembly) | no (web) | yes |
| Zygosity posterior with uncertainty | **yes** | no | no | no | yes |
| P(no wild-type copy) | **yes** | no | no | no | no |
| Phase-aware compound heterozygote call | **yes** | no | no | no | no |
| LOH-aware resistance call | **yes** | no | no | no | partial (clonality) |
| Requires tumour purity / external CNV caller | no | no | no | no | yes |
| Fungal species support | yes | yes | yes | yes | no |

### 3.8 The capability table, checked against the pipelines' own source and output

Two rows of Table 2 originally rested on a review rather than on the pipelines
themselves, so both were re-derived from source in December 2026. **One was
wrong in our favour, which is reported here because that is the direction a
reader should check hardest.** The table had recorded MycoSNP-NF as preserving
heterozygosity through haplotype-aware calling. It does not, on two independent
grounds in the shipped defaults: `conf/modules.config` passes `--sample-ploidy`
to GATK HaplotypeCaller with `params.sample_ploidy` set to **1**, at which a
heterozygous site cannot be represented at all; and the default genotype filter
requires `--min_percent_alt_in_AD 0.8`, which a true heterozygote near 0.5
fails even if ploidy is raised. Retaining heterozygosity needs two defaults
changed, not one.

TheiaEuk's row was right and is now primary-sourced: it calls snippy 4.6.0,
which takes no ploidy option because it reports one consensus allele per site.
Running it bears that out. Of **27,355 reported calls across two isolates, none
is heterozygous**, while the caller emits 135,987 heterozygous of 169,048 at
the raw pre-filter stage. Heterozygosity is detected and then discarded before
output, which is the sharpest available statement of the gap this work
addresses. An equivalent execution of MycoSNP-NF produced no calls and is
reported as inconclusive rather than counted as agreement.

This is a reading of defaults and of one execution, not a claim that the
capability is unreachable: a user can set ploidy to 2 and relax the filter.

### 3.9 Against the established fungal resistance caller, higher yield at equal precision

FUNGAR v2.0.3 (Antoniolli *et al.*, 2026) was run read-level on eight isolates spanning four patients and
a 250-fold MIC range (0.125 to 256 mg/l), under a protocol fixed in advance and
hashed into the result. Of 43 loci FUNGAR reports, **39 are shared**.

The residual discordance is smaller than it looks and asymmetric. Three of the
four FUNGAR-only and three of the eight mycoamr-only calls are one event: MRR1
S171P and L171P sit at the same codon in the same isolates with different
reference amino acids, one locus described twice. Netting it leaves **one
FUNGAR-only locus-isolate combination (ERG11 L238F) against five found only by
mycoamr within the genes FUNGAR itself screens** — three distinct substitutions,
MRR1 V27I, S757P and G947S. On the four combinations carrying truth labels both
tools score 2 true positives, 0 false positives, 0 false negatives and 2 true
negatives. **Within the resolution these data allow, mycoamr reports five times
the unique yield at identical precision**, though four labels support no general
accuracy claim for either tool and we make none. The five are read-backed at
stated allele fractions and are not independently verified; unique yield helps
only if the extra calls are real, which is exactly what these data cannot
settle.

The outputs differ even where they agree: every mycoamr call carries a zygosity
state and an allele fraction, FUNGAR's read support alone. FUNGAR emits no
zygosity, phase or loss-of-heterozygosity call, so those are not scored against
it in either direction.

**The assembly route cannot answer this question in principle.** ChroQueTas, the
other tool that annotates fungal resistance from sequence, consumes assemblies,
and an assembly represents a heterozygous site by a single consensus allele —
the information P(no wild-type copy) is computed from is destroyed before
annotation begins. Run on MEGAHIT assemblies of four isolates it returned
nothing for any of 44 protein-isolate combinations: its insertion guard trips on
the terminal stop codon in its own extracted proteins. The failure is
instructive rather than incidental. Its extraction had already recovered the
causal allele — extracted Cyp51 residue 143 is K in the susceptible progenitor
and R in all three fluconazole-resistant isolates, matching our read-backed
calls exactly — and the scoring step discarded it. The mutation was in hand and
never reached the report. **This is a documented property of one pipeline
combination on these inputs, not evidence that ChroQueTas is less accurate on
inputs it was tested with**, and we draw no accuracy conclusion from it.

### 3.10 Truth-set accuracy, an ablation of the conflict rule, and robustness to the upstream caller

Against the curated truth set of 14 drug-isolate rows, all 14 evaluable,
annotation gives 2 true positives, 0 false positives, 0 false negatives and 4
true negatives: precision and recall are both 1.000. **The honest reading of
that is the interval, not the point estimate**: with two positives the Wilson
95% interval on precision runs from 0.34 to 1.00, so these data exclude almost
nothing. Eight further resistance matches were returned caveated rather than
asserted and are not scored as positives.

The ablation is more informative than the headline, because it isolates one
component on the same calls and the same labels. Removing only mycoamr's
conflicting-evidence handling, so that a resistance-direction record matching
the drug is asserted outright, holds recall at 1.000 and drops precision to
0.500. The two false positives it introduces are variants for which FungAMR
holds records in both directions. This is an internal ablation, not a
comparison with other software.

| Rule | TP | FP | FN | TN | F1 |
|---|---:|---:|---:|---:|---:|
| mycoamr | 2 | 0 | 0 | 4 | 1.000 |
| Drug-matched record, conflicts ignored | 2 | 2 | 0 | 2 | 0.667 |

A reviewer may reasonably object that the posterior simply inherits whatever
the upstream caller decides. That was registered as v1.27 and tested before
either caller was run: `bcftools` and `freebayes` on the identical BAM and
reference give 57,791 shared biallelic nuclear SNVs, of which the buffering
call flips at **48**, a discordance of **0.0008**. The registered verdict is
**NEGATIVE**: the posterior is robust to caller choice, which is the direction
that favours the method and is reported here because it was registered, not
because of how it landed.

### 3.11 Loss of heterozygosity is spatially concentrated, at every window size

Because loss of heterozygosity removes the buffering homologue, where it
recurs across isolates is a question about where buffering is lost. We
assembled an atlas of heterozygous-site density in 10 kb windows across 42
studies, retaining windows assessable in at least three studies, and identified
**1,432 recurrent windows** with a median loss-of-heterozygosity rate of 3.8%
(1,405 windows and 3.7% after withholding low-mappability windows; the
panel-overlap count of 21 is unchanged).

Loss of heterozygosity in these windows is **concentrated far beyond chance**
against a permutation null matched for GC content and mappability (fold 0.595,
*P* = 0.0002, 10,000 permutations). A study-held-out replication, splitting
studies rather than isolates so that none contributes to both sides, reproduces
the concentration in the held-out partition (Fig. 5).

**The result is not an artifact of the window size.** Re-aggregating to 20 kb
and 50 kb and re-running each against its own null leaves direction, magnitude
and significance intact: fold 0.482 and 0.580 respectively, *P* = 0.0002 at
every scale, with the 10 kb re-aggregation reproducing the original count
exactly.

### 3.12 Annotation cost is linear and small

Annotating 104,366 records takes 1.236 s and 94.7 MiB peak memory, rising only
to 1.356 s with loss-of-heterozygosity inference and phasing enabled. Scaling
is linear from 1,000 to 50,000 records, so the inference is effectively free
relative to parsing, which dominates.

### 3.13 P(no wild-type copy) does not predict MIC: a registered null that bounds the effect

The central prediction — that P(no wild-type copy) predicts minimum inhibitory
concentration better than the binary rule — was registered with its threshold
and its primary comparison fixed in advance, and tested. **It returned a null.**

So did five further registered endpoints: a serial-isolate architecture test, a
telomere-proximal analysis in a second species, a cross-sectional replication in
*C. tropicalis*, a severity-weighted dosage arm, and allele dosage at *ERG11*
across the 119-isolate Fan 2023 global *C. tropicalis* cohort. That last arm
called all 119 registered isolates with no download failure and cleared every
not-evaluable floor, so it is an evaluable null rather than an underpowered
one: beta +0.379 for P(no wild-type copy) with a bootstrap interval of
[-0.266, +1.011], Freedman-Lane *P* = 0.282 and Delta-AIC +0.786, against
registered requirements of an interval excluding zero, *P* < 0.05 and
Delta-AIC <= -2.0. None was met. The point estimate is nominally in the
direction buffering predicts, but the interval crosses zero and the
direction field is `none`; reading the sign as weak support is what the
registered rule exists to prevent. Excluding censored MICs rather than
entering them at their boundary agrees (n = 111, *P* = 0.531). A sixth, v1.28, asked
whether a protein language model predicts *ERG11* resistance across 3,263
labelled substitutions and returned something sharper than a null. ESM-2 650M
scored AUROC 0.6108 and average precision 0.2675 against a no-skill floor of
0.2182, while a baseline knowing only *which residue position* was hit, with
the scored row left out of its own rate, reached 0.9415 and 0.8651
(Supplementary Section S8). The model is beaten by its own baseline, so the
endpoint is uninformative about the model rather than evidence against it, and
the position baseline is reported because it is the more useful finding. Each was registered before
its data were inspected, each threshold was left where it was set, and each is
reported with the plan hash under which it ran (Supplementary Section S7).
**Seven registered endpoints returned nulls and none was rewritten after the
fact. They are not, however, seven tests.** A null is informative only if the
design could have returned the other answer, and on four of the seven it could
not: the analysis below shows their registered decision rule was unsatisfiable
or nearly so, independent of any effect. Counting those four as failed tests
would overstate how much testing the archive actually permitted, so we count
them as arms that did not run. On the evidence here **one null is informative**
-- the v1.38 *ERG11* dosage arm, powered to 1.125 doublings on 119 isolates --
and it is the one the claim rests on. Equivalence testing on five arms
supports neither an effect nor its absence: every interval is too wide to
exclude anything of interest, which is the honest reading and is reported in
place of a claim that the effect is absent.

**On four of those arms the registered rule could not have fired, and we report
that against ourselves.** Asked what effect each arm could have detected, by
the same residual-resampling protocol used for v1.38 and registered before the
script was written, the four refittable MIC-regression arms reach 80% power —
against the significance condition alone — only at effects of 12.0, 25.5, 4.5
and 5.0 MIC doublings measured across each predictor's observed range, against
the 9.0 doublings of MIC actually present. Three of the four therefore required
an effect larger than the entire observed spread of the outcome. Worse, each
arm's registered rule requires three conditions together, and under all three
no arm reaches 80% power at any effect size tested, up to nearly twice the
outcome's range. Separating the conditions shows why: at that extreme the
significance and Akaike conditions both reach certainty while the bootstrap
confidence-interval condition sits at 0.335 in the *C. albicans* arms and at
**zero** in the *C. tropicalis* arms. The cause is the designs, not the test —
the *C. tropicalis* cohort offers only three distinct covariate patterns across
50 isolates, so 60% of bootstrap resamples are rank-deficient and the interval's
lower bound is pinned at zero, which is exactly its published value of
[0.0, 2.857]; in the *C. albicans* arms P(no wild-type copy) correlates with
the predictor it is added to at 0.941 and 0.986. A well-conditioned synthetic
design meets all three conditions at 1.000. The thresholds were left where they
were set, and that record stands; but leaving a threshold untouched is not the
same as having set it somewhere a result could reach, and on these four arms it
was not. We state this because it is the sharper criticism of the registration
than the one a reader would otherwise make, and because it makes no null into a
positive: it replaces "no effect was detected" with "this design could not have
detected one, and in two arms could not have reported one at all".

**Such cohorts are rare, and that rarity is structural.** Testing the
prediction requires a cohort with both retained heterozygosity and varying
resistance phenotype, and in the public archive these are largely
anticorrelated. Of two early candidate cohorts, one has ten MIC doublings of
phenotype variance and almost no heterozygosity (36 of 48 isolates have zero
reference reads at the relevant sites, at 87-155x coverage); the other retains
heterozygosity but has essentially no phenotype variance (100 of 101 isolates
at a single MIC). Isolates are sequenced either because they are resistant, by
which point loss of heterozygosity has usually occurred, or as carriage
surveys, which are phenotypically uniform. A sweep of 6,536 whole-genome runs
across four *Candida* species located only one cohort satisfying both
conditions. **The sampling that produces public fungal genomes does not
readily generate the cohort this prediction needs.**

**That one cohort was then tested, and the prediction failed on it.** We do not
offer the scarcity above as the reason this arm found nothing, because the Fan
2023 global *C. tropicalis* cohort has the contrast the thesis is about. Its
119 isolates split into 41 that have lost the wild-type copy at *ERG11*
(P(no wild-type copy) > 0.95, at a median 100x with a median of **zero**
reference reads) and 29 that retain it (P < 0.05, at a median 77x with a median
of 36 reference reads, made of deeply read balanced heterozygotes such as
30/23, 32/24 and 34/31), with 49 intermediate and only one isolate below 20x.
The predictor's full range is therefore biological rather than an artefact of
thin coverage, and it is crossed with eight MIC doublings of phenotype.

**And the arm was adequately powered.** Under a protocol registered before the
power script was written, resampling the real residuals of the registered null
model and scoring each simulation with the arm's own Freedman-Lane test
unmodified, this design reaches 80% power at an effect of **one MIC doubling**
between an isolate certain to retain a wild-type copy and one certain to have
none (power 0.035 at zero effect against a nominal 0.05, rising monotonically
to 1.000 by 1.75 doublings). The observed +0.379 lies where the design has 19%
power, and the bootstrap interval's upper limit of 1.011 agrees with that
bound.

That figure scores rejection on the registered significance condition alone,
which is what the power protocol specified; the endpoint's rule for calling a
result positive requires three conditions together, so the figure is a lower
bound on the effect the endpoint could have *reported*. Recomputing it against
all three conditions gives **1.125 doublings**, one grid step larger, with all
three conditions rising together (0.785, 0.787 and 0.792 at one doubling).
**Effects of 1.125 doublings or more are therefore excluded at 80% power, and
effects of one doubling at 75%. Effects smaller than that are not excluded**,
and we claim no more than that. The censored-excluded sensitivity
specification (n = 111) returns the same 1.125, so the agreement between it and
the primary is not an artefact of unequal power.

A null at modest sample size invites one question: is it a null, or a power
failure? The head-to-head endpoint's primary frame, 50 unselected
national-survey isolates, gave an increment of +2.103 MIC doublings at
Freedman-Lane *p* = 0.102, with held-out error falling from 1.199 to 1.088 --
which reads as an underpowered trend. v1.18 also registered an
enrichment-affected secondary over every isolate with a called genome, and we
report it here. Across **80** isolates -- adding the frames the cohort
was assembled for, which carry the MIC spread the national survey lacks -- the
increment falls to **+0.257** (95% bootstrap CI
-0.728 to 2.580,
*p* = 0.555), the AIC turns to favour the model *without*
P(no wild-type copy), and held-out error **rises**, from
1.019 to 1.046. Enlarging the cohort
by 60%, in the direction most likely to reveal an effect, removed the trend
rather than sharpening it. The null is therefore not an artefact of sample
size, and the bound above holds in the most favourable frame these data allow.

Whether buffering matters clinically is largely the question of whether losing
the last wild-type copy moves MIC by something of that order. On the one public
cohort able to ask, it does not. **The useful form of this result is a bound,
not an absence**: the effect of losing the last wild-type copy on fluconazole
MIC in *C. tropicalis* lies below 1.125 doublings, which is the first
quantitative bound on a magnitude the literature has asserted qualitatively and
never measured. We regard this as the most informative of the seven nulls
precisely because it is not explained by the data being unavailable, and as the
only one of them that answers the question it was asked.

**That evolution experiment now exists, and it returned a registered
negative.** One of the two designs named above was run: 47 *C. albicans*
lineages evolved in 0.7 ug/mL fluconazole against four untreated parents
(PRJNA1394484), called with DeepVariant and scored under a protocol registered
before a single read was downloaded. The pre-committed test was a one-sided
permutation test on the difference in mean P(no wild-type copy) across ten
azole loci, 10,000 permutations, requiring P < 0.05 and a difference above
0.10. It returned **P = 0.8055** with a difference of **-0.00045** (evolved
0.00097, parents 0.00142; 46 versus 4 after one download failure that is
reported and not replaced). **No shift was detected.**

Two qualifications are owed, and the second is the more informative. First,
the effect-size criterion was unattainable: the largest value of P(no
wild-type copy) anywhere in the cohort is 0.0057, so a difference of means
above 0.10 was impossible before any read was fetched. That threshold is left
where it was registered, but it carries no evidential weight in either
direction; only the permutation test does. Second, and more to the point, the
quantity sits near its floor in *every* lineage, evolved and parent alike.
This is not a difference that failed to appear between two populations
exhibiting the phenomenon -- it is a cohort in which the wild-type copy is
almost never lost at all, so the quantity has nearly no room to move.

**What this does and does not establish.** Two weeks of laboratory selection
at a single azole concentration did not measurably erode the buffered state in
these lineages. It does not refute selection-driven loss of the wild-type
copy, which this design lacked the dynamic range to detect, and it bears on
the biology rather than on the estimator: the orthogonal-caller and
calibration endpoints that test the method are reported separately. We report
it because it was registered; a null that is registered and then omitted is
the failure the registration exists to prevent.

### 3.14 Application: buffered resistance calls in a 157-isolate survey

Applied to 191 called VCFs, 285 FungAMR-matched resistance observations in 157
isolates were classified by P(no wild-type copy). Across all 285, a wild-type
copy remains in **121 (42.5%)**, is gone in 120 (42.1%), and 44 (15.4%) fall
between the 0.1 and 0.9 cut-offs and are reported as uncertain rather than
assigned to whichever side is more favourable. Restricted to the canonical
resistance set at confidence strength 2 or stronger, **12 of 82 observations
(14.6%) retain a wild-type copy** and would be reported identically by a
presence-based rule. This is a descriptive, post-hoc measurement and not a
registered endpoint.

A gradient accompanies it: a wild-type copy remains in 6.5% of strength-1
observations, 19.6% at strength 2, 55.1% at strength 3 and 53.0% at strength 8
(Spearman rho = 0.301, isolate-cluster bootstrap 95% CI 0.195-0.404,
isolate-level permutation *P* = 0.0002). **This is consistent with buffering and
is not independent confirmation of it**: evidence strength is not independent of
study design, since strongly evidenced mutations were characterised largely in
resistant clinical isolates selected for homozygosity while weakly evidenced
ones are polymorphisms from carriage surveys. That confound cannot be removed
with these data.

---

## 4 Discussion

The measurement works and the prediction is untested. Conflating the two
would misrepresent both.

One utility claim is established, and it is narrower than the one the
Introduction set out to test. Substituting the measured *trans* asymptote for the
assumed one reduces held-out prediction error by 56% against read-resolved ground
truth in every isolate tested. That is a measured improvement from computing a
quantity properly, and it concerns phase rather than phenotype. The same analysis
removed a claim: the separation-dependence we fitted does not improve on a
constant by enough to justify its second parameter, and we report an asymptote
rather than a law because the margin was fixed before the test ran.

What is established beyond that is that P(no wild-type copy) can be computed from
routine short-read data with calibrated uncertainty; that the loss-of-heterozygosity
model underlying it passes simulation-based calibration; that the quantity is
more stable across independent variant callers than the hard genotype calls it
replaces; and that a parameter the field has assumed for phasing
*C. albicans* is wrong by a factor of five, which we measured rather than
inferred. These do not depend on the clinical prediction holding.

What is not established is that the quantity predicts resistance phenotype
better than presence does. Seven registered endpoints returned nulls. For six
of them the cause lies upstream of the model: cohorts combining retained
heterozygosity with phenotype variance are scarce — the large susceptibility
surveys that do exist report no genomes (McTaggart *et al.* 2020; Alkhars
*et al.* 2023) — because the sampling that generates public fungal genomes
selects against their co-occurrence. We report this as a structural property
of the archive rather than as bad luck, having tested it twice across four
species and 6,536 runs. Scarcity is not, however, the whole account of those
six. On the four arms whose designs can be refitted, the registered decision
rule turns out to have been close to unsatisfiable on the cohorts it was
registered against, and on one of them unsatisfiable outright, because
P(no wild-type copy) is collinear with the predictor it was added to and the
cohorts supply too few distinct covariate patterns for a bootstrap interval on
the increment to exclude zero. A pre-registration can fail in this way without
any threshold being moved, and the remedy is to register the detectable effect
alongside the threshold, which we did for v1.38 and not for the arms that
preceded it.

**The seventh is not explained that way, and we do not explain it that way.**
The Fan 2023 cohort does carry the contrast, with 41 isolates that have lost
the wild-type copy at *ERG11* and 29 deeply read heterozygotes that retain it
across eight MIC doublings, and the arm was powered to detect a 1.125-doubling
effect at 80%. No effect appeared. We therefore do not claim that the
prediction is merely untested; on the one public cohort able to ask, an effect
of the magnitude that would make buffering clinically actionable is excluded.
**Stated as a bound rather than an absence: the effect lies below 1.125 MIC
doublings.** The buffering mechanism itself is not in question -- the
allele-replacement experiments stand -- and nothing here contradicts them. What
this cohort settles is the magnitude, which those experiments were never
designed to give and which the literature has carried qualitatively. Effects
below 1.125 doublings remain possible and this design could not have resolved
them. Readers should weigh the instrument on the measurement results
above, which do not depend on this prediction holding, rather than on an
expectation that it will hold once better cohorts appear.

**Limitations.** Nothing here is validated experimentally. The premise —
buffering — has been tested directly by others, by exactly the allele-replacement
experiment this work does not perform; **the instrument has not been**. Every
cited experimental series used a binary het/hom contrast, which is the
comparator the method claims to improve on rather than evidence that it does. A
reader should treat the method as a hypothesis generator.

The priors are fixed, not fitted, and the allele-fraction windows trace to a
single published protocol rather than to per-dataset calibration. Denominators
are small: the complete truth set evaluates 14 rows, and the pre-registered
matched-substitution endpoint ran on all 26 registered isolates before its own
audit declared it untestable, because 17,327 strata drawn from 26 isolates are
not independent units.

The posterior is robust to caller choice; **the site set is not**. Two callers
agree closely about the posterior where both call a site and disagree
substantially about which sites to call: 17,295 sites, 23.0% of one caller's
biallelic SNV calls, are absent from the other's output, and 4,995 (8.0%) the
other way. The robustness demonstrated in Section 3.4 is a property of the
measurement, not of the pipeline feeding it.

Finally, nothing in this work has been reviewed by anyone outside the author.
Internal consistency between the analysis code and the records is not evidence
of correctness, and an adversarial statistical review has been prepared and not
yet obtained.

---

## 5 Conclusion

Zygosity-aware annotation of fungal resistance variants is computable,
calibrated, and cheap, and it reports a quantity that presence-based annotation
cannot express. Whether it predicts phenotype better remains open, and the
obstacle is the composition of the public archive rather than the method. We
release the software, the pre-registrations and the failed endpoints together,
so that the first cohort combining retained heterozygosity with phenotype
variance can test the prediction directly.

---

## Figure captions

**Figure 1.** Software architecture. Evidence enters as a VCF carrying allelic
depth, optionally with an alignment and a coverage track, and a declared
ploidy (1). The `variants` module parses and places each call (2), which
`databases`, `annotate` and `panels` match against FungAMR and CGD to yield a
signed confidence that distinguishes resistance from sensitivity (3). The
`zygosity` module supplies the quantity this paper adds (4): a genotype
posterior from allelic depth, tracts of lost heterozygosity from a hidden
Markov model, read-backed phase where an alignment is available, and a
*trans* prior measured on the genome at hand rather than assumed. These
combine in `buffering` into P(no wild-type copy) with calibrated uncertainty,
which is aggregated and rendered by `cohort` and `report` and exposed through
the command line, the Python API and the R package (5). Module names are
those under `src/mycoamr`.

**Figure 2.** Calibration of the genotype posterior and of the
loss-of-heterozygosity model. (a) Reliability of the zygosity posterior on
synthetic data: observed accuracy against mean predicted confidence, point area
proportional to bin count, with 95% Wilson intervals. Most probability mass
falls in the highest-confidence bin; the sparse mid-confidence bins carry wide
intervals and little weight. (b) Expected calibration error against sequencing
depth, falling from 0.024 at depth 10 to 0.001–0.003 above depth 60.
(c) Simulation-based calibration of the loss-of-heterozygosity hidden Markov
model: randomized probability integral transform over 36 000 windows in 200
replicates, binned into deciles, against the uniform expectation. Uniformity
cannot be rejected (chi-squared 13.6, 9 d.f., *P* = 0.1361).

**Figure 3.** The measured *trans* asymptote predicts held-out phase. Observed
*trans* fraction against separation in heterozygous-site steps, pooled over
12 890 743 read-resolved pairs from six *C. albicans* isolates. The
replications in Section 3.3 are not shown here. (a) The measured asymptote
(0.097), a constant fitted to the same data, and the published block-switch
model whose asymptote is fixed at 0.5. (b) Leave-one-isolate-out held-out
negative log-likelihood per pair for the three predictors, showing the gap to
the assumption (0.693 against 0.305) and the near-absence of a gap between the
fitted constant and the saturating form (0.3056 against 0.3046).

**Figure 4.** Hard genotype calls and the posterior disagree at a consistent
rate across 73 isolates. (a) Distribution of the per-isolate rate at which the
caller's hard genotype disagrees with the read-count posterior's maximum *a
posteriori* state, over 8 918 330 measured sites; median 0.0379, with a single
isolate at 0.1246 retained rather than trimmed. (b) The same rate against the
number of sites measured per isolate, showing no systematic dependence on depth
of ascertainment; the two clusters correspond to sequencing batches.

**Figure 5.** Loss of heterozygosity is spatially concentrated, and the result
does not depend on window size. (a) Observed polymorphic windows across 42
studies against the mean of a GC- and mappability-matched permutation null
(10 000 permutations), at 10, 20 and 50 kb. (b) The ratio of observed to null at
each scale, with the permutation *P*-value, identical at all three; the concentration holds at every
scale tested.

---

## Supplementary Material

Supplementary data are available at *Bioinformatics* online.

- **S1** Sequencing accessions and cohort composition
- **S2** Full calibration grids across scenarios and depths
- **S3** Prior and threshold sensitivity
- **S4** Per-isolate annotation comparisons and missed calls
- **S5** Amplified loci and the allele-dosage path
- **S6** Loss-of-heterozygosity atlas: location, telomere analysis, held-out replication
- **S7** Registered endpoints in full, with plan hashes and equivalence bounds
- **S8** Protein language model analysis of *ERG11* substitution severity
- **S9** *C. tropicalis* replication and tolerance analysis
- **S10** Bounded prior-art search

---

## Acknowledgements

The author thanks the maintainers of FungAMR and of the public sequence archives
on which this work depends.

---

## Funding

No external funding was received for this work.

---

## Author contributions

Harshini Suresha (Conceptualization [lead], Data curation [lead], Formal
analysis [lead], Investigation [lead], Methodology [lead], Software [lead],
Validation [lead], Visualization [lead], Writing—original draft [lead],
Writing—review & editing [lead]).

---

## Conflict of interests

The author declares no conflicts of interest.

---

## Data availability

mycoamr is open source and available at
https://github.com/Harshini-Suresha/mycoamr under the MIT license. An
archived release (v1.1.0) is available at
https://doi.org/10.5281/zenodo.25265235. All validation artifacts, the analysis
plan with its full registration history, and the code reproducing every figure
are included in the repository. Every figure in this paper is regenerated by
`notebooks/manuscript_figures.ipynb`, which reads each plotted value from the
committed analysis artifacts at draw time and prints those values alongside the
figure it draws; no value is entered by hand. Continuous integration executes
that notebook on every change and fails if the figures it produces differ, byte
for byte, from the ones reproduced here. Sequencing accessions for every isolate
analysed are listed in Supplementary Table S1; all are public and were
downloaded from the European Nucleotide Archive and the NCBI Sequence Read
Archive. No new sequence data were generated for this study.

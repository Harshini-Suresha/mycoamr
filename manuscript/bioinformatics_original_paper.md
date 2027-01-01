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
unresolved-phase *trans* probability among read-resolvable pairs is
0.097 in *C. albicans*, not the assumed 0.5, and substituting it cuts held-out error on those pairs by 56% in six of six isolates — but in three genomes with long-read haplotype assemblies the *trans* fraction where short reads cannot resolve phase, which is where the parameter is applied, exceeds each genome's own resolved fraction by 0.08 (0.38 against 0.30), so the population the prior governs is not the one it is measured on; the mean conversion tract is
selected at 100 kb in six of six folds, never the assumed 1 Mb.
Pre-registered replications show the value does not travel: 0.1083 over 765 719 pairs in a second
*C. albicans* study, inside a window fixed in advance, but 0.1908 over
1 979 816 pairs in *C. tropicalis*. Fitting the long-range asymptote itself, which no model in the conventional set estimates, puts it **below 0.5 in both species even when the model is free to return 0.5** — 95% profile upper limits of 0.372 and 0.433. Those intervals are wider than the cap we registered for quoting a value, so we report the bound and not an estimate. An independent phasing tool run on the same reads
also excludes 0.5 and returns twice our value, so the assumption is wrong in
both species while the correct value is species- and
implementation-dependent, and mycoamr ships the measurement rather than the
constant. Across 81 811 sites called by two independent callers their hard
calls disagree at 6.3% while the posterior matches the other caller at
98.9%. Seven pre-registered endpoints returned nulls. The informative one
bounds the central prediction: on the one public cohort able to ask — 119
*C. tropicalis* isolates powered to 1.125 MIC doublings — any effect
of P(no wild-type copy) on minimum inhibitory concentration lies below that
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

Azole resistance in *Candida* species arises through a small,
well-catalogued set of mutations, principally in *ERG11* and in the
transcription factors that regulate efflux (Ford *et al.* 2015).
Current annotation tools report these as presence or absence: a variant call
matching a catalogued resistance mutation is reported as that mutation, and
the isolate is annotated accordingly.

For a haploid organism this is adequate. For *C. albicans* it is not.
*C. albicans* is an obligately heterozygous diploid that does not
undergo meiosis, and a resistance mutation arising on one homologue leaves the
wild-type allele on the other; the wild-type enzyme continues to be produced
and the resistance phenotype is partially or wholly buffered. This is not a
hypothesis: it has been demonstrated directly by allele replacement, in
*C. albicans* and in *C. parapsilosis*, by constructing the
heterozygote and the homozygote in a common background and measuring each
(Coste *et al.* 2006; Heilmann *et al.* 2010; Hartuis
*et al.* 2024; Després *et al.* 2025). An early and rarely
cited instance makes the point sharply: replacing a single *ERG11*
copy in the Darlington strain produced only a modest increase in resistance,
while homozygous substitution went considerably further (Kakeya *et
al.* 2000).

The phenotypically relevant quantity is therefore not whether the mutation is
present but **whether any wild-type copy remains**. That depends on
zygosity, on copy number, on phase when two mutations occur in one gene, and
on loss of heterozygosity, which removes the buffering homologue and is a
recognised route to azole resistance (Coste *et al.* 2007; Todd
*et al.* 2019; Vande Zande *et al.* 2024; Scott *et
al.* 2026). None of these is reported by any current annotation tool, and
the parameters required to combine them are, in current practice, assumed.

The same question is asked in human cancer genomics and answered differently:
those tools require tumour purity and an external copy-number caller, model
clonality rather than mitotic loss of heterozygosity in a stable diploid, and
carry no resistance-variant catalogue. A bounded prior-art search
(Supplementary Section S10) found no tool that reports a zygosity posterior
for a fungal resistance variant, and no published analysis that treats fungal
resistance annotation as a question about the surviving copy rather than about
the mutation's presence. Two recent preprints bear on this reasoning without
occupying it (El Rashidy *et al.* 2025; Pearce *et al.*
2026): the second stratifies one validation by zygosity and finds predicted
splice and decay effects validated in 83% of carriers where the variant was
present on all gene copies against 47% in heterozygous carriers, attributing
the gap to the wild-type allele diluting the mutant signal ---
**an independent group, using an unrelated method on human disease variants,
measuring the effect we argue should be modelled rather than tolerated as
noise**. We read that as corroboration of the premise, not as a quantity to
calibrate against. A parallel effort predicts antifungal resistance from
population-genomic footprints (Jay *et al.* 2026), a different route
to the same clinical question that does not model the surviving copy. The field's tooling has grown in two other directions over the same period — a curated platform for exploring antifungal resistance mutations (Webber *et al.* 2026), and a pipeline that calls them directly from metagenomic short reads (Antoniolli *et al.* 2026), widening the catalogue and the admissible input respectively. The pipeline is in the capability matrix of Supplementary Section S10 and retains none of the quantities this paper needs; the platform is a curated catalogue rather than a caller, so it is cited here as context and not scored there.

We set out to establish whether P(no wild-type copy) can be measured from
routine short-read data with stated uncertainty, and whether that measurement
improves prediction of azole resistance. **The first aim was achieved and
the second was not**, and we report both. The software, the
pre-registrations, the failed endpoints and the reasons they failed are
released together.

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
in Section 3.2.

### 2.5 Validation data and pre-registration

Validation used public *C. albicans* and *C. tropicalis* short-read data
(accessions in Supplementary Table S1). Every inferential endpoint was
registered in a version-controlled analysis plan before the data were
inspected, with its threshold, its primary comparison and its failure modes
stated in advance; the plan's SHA-256 is recorded in each result artifact.
Registered endpoints that returned nulls are reported here alongside those that
did not. Software is MIT, tested by 1,388 automated tests across six
continuous-integration jobs, and every numeric claim in this paper is backed by
a committed artifact whose integrity is checked by an automated provenance gate.

---

## 3 Results

### 3.1 From allelic depths to P(no wild-type copy), not a presence call

mycoamr takes a VCF with allelic depths and a
coverage track, and returns for every FungAMR-matched variant a genotype
posterior, the probability that the site lies in a loss-of-heterozygosity
tract, and the joint P(no wild-type copy). The stages are described
in Section 2 and their individual validation follows.

### 3.2 The trans prior is well below the assumed 0.5, but its value is species- and method-dependent

Phase is unobserved for most variant pairs, and where it is unobserved the
field assigns P(*trans*) = 0.5. That is the limiting behaviour of the
Li-Stephens model class (Li and Stephens 2003) and the convention where no information exists; it is
not a published measurement, and we do not claim otherwise. It is also
testable, because read pairs spanning two heterozygous sites resolve phase
directly.

Across six isolates and **12,890,743 read-resolved heterozygous pairs**,
the *trans* probability among read-resolvable pairs is **0.097
(95% CI 0.090-0.104)**, stable on any five of the six (0.0950 to 0.1000);
treating the isolate rather than the pair as the unit gives 0.0898-0.1041,
essentially the same interval (Supplementary Section S14).
Substituting it for 0.5 **reduces held-out prediction error by 56% in six of
six isolates** (Fig. 2) against read-resolved ground truth — the one utility claim
this paper establishes.

**The value does not travel across species.** Two replications were
registered with a window fixed in advance. In a second *C. albicans*
study it holds: 0.1083 (95% CI [0.1076, 0.1090]) over 765,719 pairs, inside the
window. In *C. tropicalis* it does not: 0.1908 ([0.1902, 0.1913]) over
1,979,816 pairs, far outside it. **Four further *C. tropicalis* studies then asked whether 0.1908 was the species' number or Fan 2023's.** Eleven isolates across those four studies pool to **0.2096** (95% Wilson CI [0.2090, 0.2102]) over 1,563,041 read-resolved pairs, inside a window fixed in advance around 0.1908, with 3 of 4 studies' own estimates inside it as well; the fourth misses by 28 parts per million and is counted as outside. The species reading survives. The assumption of 0.5 is wrong in both
species, but the correct value is species-specific, so mycoamr ships the
measurement rather than a constant.

**That figure is a near-range fraction, not the asymptote, and we report it
as such.** It comes from the flat model, which fits one constant to pairs
at most 600 bp and eight heterozygous-site steps apart. In 14 of the 15
isolates with committed per-bin records a distance-dependent model fits better
than flat, by 119 to 2,461 AIC units, so P(*trans*) demonstrably
rises with separation inside the measured range and a flat average over close
pairs must sit below whatever it rises towards. None of the four models in our
original set estimates that limit: three hold it at 0.5 by construction.

We therefore fitted it, as *a* in P(*trans* | *k*
steps) = *a*(1 - (1 - 2*q*)^*k*), with a
per-base-pair term and a profile-likelihood interval. **A model free to
return 0.5 does not return it.** The asymptote is
**0.163** (95% profile CI [0.160,
0.372]) in *C. albicans* and
**0.244** ([0.243, 0.433]) in
*C. tropicalis*, and this model beats all four earlier ones in
**15 of 15** isolates; in every isolate the fitted asymptote exceeds that
isolate's flat constant, by 1.3 to 1.5 fold, as the rise requires. Two
qualifications belong with those numbers. The intervals are
0.21 and 0.19 wide against a pre-registered cap
of 0.20, so **the asymptote is bounded below 0.5, not pinned**: against
the point estimates 0.5 is high by about 3.1-fold and 2.1-fold, and against
the upper confidence limits by only about 1.3-fold. And *a* is a
model-based extrapolation — 99.9% of resolved pairs lie within 400 bp, so
nothing here observes long-range phase directly. The *C. albicans* asymptote was first fitted on the three isolates whose per-bin records were committed, and has since been re-fitted on **seven** — adding a third study's four, 1,627,600 resolved pairs in all — giving **0.1716** [0.1695, 0.3787], inside the three-isolate interval. The original six behind 0.097 are not among them and are not refitted.

**An independent phasing tool agrees that 0.5 is wrong and disagrees about
the value.** WhatsHap 2.8 (Patterson *et al.*, 2015) — chosen over HapCUT2 (Edge et al. 2017) only because it reads our VCFs unmodified, not on accuracy grounds —, which solves
the weighted minimum-error-correction problem rather than counting read-level
majorities, returns 0.2033
([0.2028, 0.2038]) over
2,889,392 pairs — far below 0.5, and
**twice mycoamr's value**. Run on the same four BAMs, the same VCFs and
the same reference, mycoamr returns 0.1011, inside
its registered window and matching its value on two earlier cohorts, so the
gap is the method and not the cohort: every isolate falls in
1.97-2.06x. WhatsHap classifies 3.3 to 3.4
times more pairs, because its phase sets link transitively through chains of
overlapping reads while mycoamr requires direct read evidence per pair. The
extra pairs it admits are the more weakly linked ones, which by the distance
dependence above are the more often *trans*, so the gap has the
direction that dependence predicts. **The quantity is therefore
implementation-dependent at the factor-of-two level, and a user substituting a
measured value should measure it with the tool they will annotate
with.** Nothing in the gap rescues 0.5, which lies outside every interval
either tool produces.

**Against long reads, the phasing is right and the prior is applied to the wrong population.** The checks above all score short-read evidence against short-read evidence. We therefore phased heterozygous pairs from the two deposited haplotype assemblies of *C. albicans* NCYC 4144 (GCA_005890765.1 and GCA_005890695.1), built from PacBio reads by a different assembler, and scored matched Illumina reads for the same strain against them. Both assemblies cover 85.0% of the reference unambiguously. On the 312,655 pairs both the assemblies and the reads resolve, mycoamr agrees with the assembly on **99.87%**: where it reports a phase, an orthogonal determination confirms it. But on the 69,708 pairs the assemblies resolve and the reads **cannot** — the pairs the prior actually governs — the *trans* fraction is **0.3808** ([0.3772, 0.3844]), against this strain's *own* resolved-pair fraction of 0.2959 — a within-genome gap of **+0.0813**. **This was a registered endpoint and it failed**, against a bar of 0.25 fixed before the assemblies were aligned. A pre-registered replication on two further genomes (NCYC 4145 and NCYC 4146, selected by a rule fixed before measurement) reproduces the gap at **+0.0785** and **+0.0810**, each genome's unresolved 95% lower bound lying strictly above its own resolved fraction: **three genomes, the same +0.08**. The effect is a property of the species, not of one strain's assemblies. A pair is unresolved precisely because the evidence linking its sites is weak, and weakly linked pairs are more often in *trans*; the resolved population the asymptote is measured on is not the unresolved population it is applied to. The three comparators line up monotonically in how weakly linked the admitted pairs are — 0.10 for directly resolved pairs, 0.20 for WhatsHap's transitive sets, 0.3808 for pairs no short-read method links at all — which recasts the WhatsHap gap as one point on that gradient rather than mere implementation dependence. **0.5 remains excluded** by this method too, on exactly the pairs at issue. What does not survive is substituting the resolved-pair value for it, and this is why `DEFAULT_P_TRANS_UNRESOLVED` remains 0.5 with the measurement shipped beside it rather than in its place. We are explicit about the grounds, because accuracy is not among them: against 0.3808 the assumed 0.5 is wrong by +0.119 and this strain's own resolved value by −0.085, so the measurement is if anything the closer of the two. The default is kept because of the *direction* of the error. Higher *trans* raises P(no wild-type copy) and so raises the chance of calling resistance; understating it misses resistance, the worse clinical error — and that choice is consequential, since moving the parameter between 0.5 and the measured value moves 62% of resistance calls by more than 0.05 and flips 24% of buffered verdicts. The assemblies are themselves inferred, and the claim is that the two populations differ by about 0.08 wherever we can measure both — not that any single constant is correct for an unmeasured genome.

### 3.3 Where independent callers disagree, the posterior does not

Hard genotype calls from bcftools and DeepVariant — one classical, one deep
learning — disagree at 6.3% of the 81,811 sites where both emit a call. The
read-count posterior's maximum *a posteriori* genotype matches the
other caller's call at **98.9%** of those same sites (Supplementary Section S4):
**the posterior agrees with an independent caller better than that caller's
hard calls agree with ours, in all four isolates with no exception.** The
disagreement is concentrated where bcftools calls heterozygous and DeepVariant
homozygous-alternate, precisely the boundary the method exists to resolve.
This is agreement, not accuracy: neither caller is a reference standard, and
no precision or recall is derived from it.

**Scaled to 28 isolates the direction holds, under a test registered
first.** Twenty-four further isolates were called with the same pipeline
and scored under a protocol registered before any of them existed. The
posterior's agreement with the orthogonal caller exceeds the callers'
agreement with each other in **27 of 28 isolates**. The registered
primary regressed map agreement on hard-call agreement against a null of slope
1 — what a posterior degrading on hard isolates exactly as the hard caller
does would give: the observed slope is **0.0079**, 95% bootstrap CI
[-0.205, 0.086], so the upper bound falls below 1 and both pre-committed
criteria are met.

**Two limits are owed, and the second is the more serious.** Three of the
four original isolates come from one cohort (Coste et al., 2007), a dependence
recorded in the released input rather than resolved. And the test's criteria
are passed by a predictor that ignores the data entirely: a constant has no
variance, so its slope is zero and it beats the hard caller on every isolate.
That test therefore shows the posterior does not track isolate difficulty and
is not the hard caller relabelled; it does not show the posterior is accurate.

**A proper scoring rule closes that specific gap.** The posterior's
multiclass Brier score was compared with climatology — each isolate's own
empirical genotype frequencies, the best constant available, fitted in-sample
on the data it is scored against. A constant predictor *is*
climatology and scores exactly zero by construction, so the control that
passes the slope test fails this one before any data is seen. The registered
result is a mean Brier skill score of **0.975**, 95% CI [0.968, 0.980],
positive in **28 of 28**. That should not be read as the model's quality:
a skill score near 1 reflects how easy climatology is to beat once a predictor
may look at read counts, and a crude allele-fraction rule with no model ---
thresholds at 0.2 and 0.8, flat 0.9/0.05 probabilities — scores 0.919 and
also beats climatology on all 28. Against that harder baseline the posterior
remains ahead, by a mean paired Brier difference of 0.056 in 27 of 28, which
is the comparison worth defending; it was computed after the registered result
and is exploratory.

**The confirmatory version is positive, at a third of the exploratory
effect.** It was registered with the comparator's constants, the metric,
both thresholds and the isolate set fixed in advance, then run on 28
*C. tropicalis* isolates from an independent cohort (Fan et al.,
2023), all called with DeepVariant against the MYA-3404 reference — scoring
a posterior built from bcftools' own allele depths against bcftools' own
genotypes would be circular. The posterior is ahead by a mean paired Brier
difference of **0.0172**, 95% bootstrap CI [0.0168, 0.0176], positive in
**28 of 28**; both pre-committed criteria are met. The margin is about a
third of the exploratory 0.056, the ordinary behaviour of an effect first
measured on the data that suggested it. What survived confirmation is the sign
and its consistency, not the magnitude, and it says nothing about that margin
mattering clinically.


**The shared-site denominator flatters every number above,
measurably.** Restricting to sites both callers report discards those they
disagree about most. Over the union, where a site only one caller reports
counts as disagreement about whether a variant exists, DeepVariant and
FreeBayes (Garrison and Marth, 2012) agree at 15.444% rather than 94.480%,
shared sites being 16.3% of the union. The 98.9% above therefore describes
sites two callers already agree exist, and we report both denominators. The
posterior tracks that structure: mean maximum confidence is 0.9585 at sites
one caller reports, 0.9833 at two and 0.9921 at three, least certain exactly
where callers conflict. Neither rate is an error rate for mycoamr; both
describe its input.

**The comparator a reviewer will reach for is the caller's own genotype likelihoods, and the posterior beats them.** Every modern caller emits per-genotype likelihoods in the `PL` field, which predict exactly what the posterior predicts; if they are as well calibrated, the posterior adds nothing at the genotype level. Scored over 134,735 shared sites against DeepVariant's genotypes, with `PL` given the same priors as the posterior so that only the emission model differs, the posterior is ahead by a mean paired Brier difference of **0.1043** (95% bootstrap CI [0.0703, 0.1370]), in **4 of 4** isolates. Giving `PL` no prior changes the margin by about 0.002, so the result does not turn on which prior the comparator gets; both variants were registered in advance for that reason. **The absolute scores are poor for both predictors** — three of four isolates score worse than a uniform guess — because the scoring truth is another caller's opinion and any confident predictor is punished where the two callers confidently disagree. The claim is therefore strictly relative: given the same reads, the model extracts more than the caller's own likelihood does. GATK and Octopus were not available in this environment, so this is not a head-to-head against those callers.

### 3.4 Nine further analyses: more variants at equal precision, unchanged when the caller is swapped, seconds per isolate

Nine further analyses are summarised here and given in full in the
Supplementary Material, because none of them bears on the two claims this
paper makes. Each is pre-registered where it was registered at all, and each
supplementary section carries its artefacts and plan hashes.

**Against the established fungal resistance caller** (Supplementary Section
S4), mycoamr reports more resistance-associated variants at equal precision,
and the per-isolate comparisons and every missed call are tabulated there.
**On a truth set, with the conflict rule ablated and the upstream caller
swapped** (Supplementary Section S3), accuracy is unchanged by substituting
the caller, so the result is not an artefact of one calling pipeline. **In
real isolates the presence-based and zygosity-aware representations disagree
at scale** (Supplementary Section S4), while **on synthetic truth
presence-based calling is no better than chance** (Supplementary Section S11),
which is the cleaner statement of the same point. **A trained network beats
the analytic posterior** on held-out data, and its registered verdict remains
negative (Supplementary Section S11). **The capability table, checked line by
line against each pipeline's own source and output** rather than its
documentation, is given in Supplementary Section S12.
**Loss of heterozygosity is spatially concentrated at every window size**
(Supplementary Section S6), which is also where the atlas, the telomere
analysis and the held-out replication sit. **Applied to a 157-isolate survey**
(Supplementary Section S1), the buffered-call counts and cohort composition
are reported in full. **Annotation cost is linear in variant count and small**
-- end-to-end annotation of a 105,837-variant VCF takes about 1.4 s locally
with FungAMR cached, i.e. seconds per isolate.

### 3.5 P(no wild-type copy) does not predict MIC: a registered null that bounds the effect

The central prediction — that P(no wild-type copy) predicts minimum
inhibitory concentration better than the binary rule — was registered with
its threshold and its primary comparison fixed in advance, and tested.
**It returned a null.** So did six further registered endpoints: a
serial-isolate architecture test, a telomere-proximal analysis in a second
species, a cross-sectional *C. tropicalis* replication, a
severity-weighted dosage arm, allele dosage at *ERG11* across the
119-isolate Fan 2023 cohort, and a protein language model arm. Each was
registered before its data were inspected, no threshold was moved after the
fact, and each is reported with the plan hash under which it ran
(Supplementary Section S7).

**They are not, however, seven tests, and we report that against
ourselves.** A null is informative only if the design could have returned
the other answer, and on four of the seven it could not. By the
residual-resampling protocol registered before the script was written, the
four refittable MIC-regression arms reach 80% power — against the
significance condition alone — only at effects of 12.0, 25.5, 4.5 and 5.0
MIC doublings across each predictor's observed range, against the 9.0
doublings actually present; three therefore required an effect larger than the
entire observed spread of the outcome. Under all three registered conditions
together, no arm reaches 80% power at any effect tested. The cause is the
designs, not the test: the *C. tropicalis* cohort offers three
distinct covariate patterns across 50 isolates, so most bootstrap resamples
are rank-deficient and the interval's lower bound is pinned at zero.

**One null is informative.** The v1.38 *ERG11* dosage arm,
powered to 1.125 doublings on 119 isolates, called every registered isolate
with no download failure and cleared every not-evaluable floor: beta +0.379
for P(no wild-type copy), bootstrap interval [-0.266, +1.011], Freedman-Lane
*P* = 0.282 and ΔAIC +0.786, against registered requirements of
an interval excluding zero, *P* < 0.05 and ΔAIC <= -2.0. The
point estimate is nominally in the direction buffering predicts, but the
interval crosses zero; reading the sign as weak support is what the registered
rule exists to prevent. Excluding censored MICs rather than entering them at
their boundary agrees (n = 111, *P* = 0.531).

**The obvious rescue was pre-registered, run, and it removed the
trend.** The primary *C. albicans* frame (n = 50) gave +2.103
doublings at *P* = 0.102. Extending to the registered secondary frame
--- 80 isolates, adding 19 Australian and 11 enriched isolates, the direction
most likely to reveal an effect — the increment falls to **+0.2566**
(95% CI -0.7285 to +2.5797), Freedman-Lane *P* = 0.5546, ΔAIC
**+1.68**, which now favours dropping the term, and leave-one-isolate-out
error gets **worse** (RMSE 1.019 to 1.046). A 60% larger cohort in the
direction most likely to reveal an effect did not strengthen the trend; it
removed it. The registered secondary model itself returns **-1.1909 at
*P* = 0.0298** — nominally significant in the **wrong**
direction. We do not claim it, and we leave it on the record rather than drop
it.

Equivalence testing on five arms supports neither an effect nor its absence:
every interval is too wide to exclude anything of interest, which is the
honest reading and is reported in place of a claim that the effect is absent.
The language model arm is uninformative about the model rather than evidence
against it — ESM-2 650M reached AUROC 0.6108 and average precision 0.2675,
against 0.9415 and 0.8651 for a baseline knowing only which residue position
was hit (Supplementary Section S8).

Two of these arms turn out to have been unestimable rather than negative,
and the distinction matters because it is a property of the cohorts and not
of the biology. In the *C. albicans* frame only 2 of 25 isolates carry a
buffered call and 23 sit at an unbuffered fraction of 0.9 or above, giving a
variance inflation factor of 8.8 on the binary predictor and 36.3 on the
allele-fraction form; in the *C. tropicalis* frame there are 2 carriers in
total and 59.9% of bootstrap designs are rank-deficient. A carrier-only
reanalysis does not rescue either (rho = 0.03, *P* = 0.88; slope −1.72 with
interval −4.46 to +1.19), because the variation the test needs is not in
those isolates. The arms were also powered for the wrong target:
allele-replacement experiments put the homozygous-versus-heterozygous
increment at a median of 1.5 doublings — 12 isogenic comparisons spanning
1 to 3 doublings across four genes in two species (Supplementary
Section S14) — while the registered arms were built to detect 4.5 to 25.5
doublings.

That reframing suggests where the test should have been run, and one stratum
in the existing data meets it. Fixing a floor of at least eight buffered and
eight unbuffered carriers before writing the model, exactly one of four
candidate strata passes — Fan *et al.* (2023) *ERG11* `Y132F, S154F` at copy
number 2, with 16 buffered against 14 unbuffered — and the rest were not
fitted. There, losing the wild-type copy is associated with **+1.70** MIC
doublings (95% CI **+0.78** to **+2.67**; Freedman–Lane *P* = 0.0028, ΔAIC
−8.46), a value that persists as the copy-number cap widens (+1.42 at
CN ≤ 3, +1.19 at CN ≤ 4) and under leave-one-out (+1.50 to +1.92;
Supplementary Section S14), and a magnitude inside the 1 to 3 doublings
the allele-replacement
experiments give independently. Restoring the pooled frame removes it:
across all copy numbers the estimate falls to **+0.70** with an interval
spanning zero, and under the continuous-dosage model of the registered arm
it is −0.03. The last of those reproduces the registered fit to thirteen
significant figures, which establishes that this is a subgroup of the same
cohort analysed through the same pipeline rather than a separate dataset.
Decomposing dosage above copy number 2 attenuates it further still:
alt-copy dosage is +0.35 doublings per copy holding WT copies constant, WT
copies show no protective effect, and given total copy number allele
composition is null, so the pooled signal tracks locus copy number rather
than wild-type-copy protection (Supplementary Section S14).

We report this as exploration and it does not revise the registered null. It
rests on **30** isolates, one substitution pair and one cohort, and the
eligibility floor was chosen with the data already in hand — the
state-by-copy-number cross-tabulation was inspected before the protocol was
written, which the protocol records. What the stratum does suggest is why
the pooled frame was the wrong place to look: it spans copy numbers 2 to 16,
where zygosity and amplification are confounded and 47 of 104 carriers
have no well-defined buffered state at all. The registered bound of 1.125
doublings is a statement about that pooled frame and remains correct there.
Settling the question needs the prospective design these numbers now make
sizeable: carrier-only, mutation-stratified, balanced within stratum, Tobit
primary, which reaches 88% power at a 1-doubling effect on 160 carriers even
under pessimistic variance.

## 4 Discussion

The measurement works and the prediction is untested. Conflating the two would
misrepresent both.

One utility claim is established, and it is narrower than the one the
Introduction set out to test. Substituting the measured *trans*
asymptote for the assumed one reduces held-out prediction error by 56% against
read-resolved ground truth in every isolate tested. It is established **on read-resolved pairs**, and the parameter is applied to pairs the reads cannot resolve, where in all three genomes with haplotype assemblies the *trans* fraction exceeds that genome's own resolved fraction by about 0.08. The utility demonstrated and the use made of the parameter are therefore not on the same population, which is why the shipped default remains 0.5. That is a measured
improvement from computing a quantity properly, and it concerns phase rather
than phenotype.

What is established beyond that is that P(no wild-type copy) can be computed
from routine short-read data with calibrated uncertainty; that the
loss-of-heterozygosity model underlying it passes simulation-based
calibration, and recovers simulated tracts it was not given; that the quantity
is more stable across independent variant callers than the hard genotype calls
it replaces; and that the 0.5 the field assumes when phasing is contradicted in
both species measured, by a model free to return it and by an independent
phasing tool run on the same reads. **Two qualifications travel with that
last claim.** The asymptote is bounded rather than pinned — its profile
intervals are too wide to quote a value — and it is
implementation-dependent: WhatsHap and mycoamr differ by a factor of two on
identical BAMs, because they differ in which pairs they are willing to
classify. A user substituting a measured value should measure it with the tool
they will annotate with. None of this rescues 0.5, which lies outside every
interval either tool produces.

What is not established is that the quantity predicts resistance phenotype
better than presence does. Seven registered endpoints returned nulls. For six
the cause lies upstream of the model: cohorts combining retained
heterozygosity with phenotype variance are scarce — the large susceptibility
surveys that do exist report no genomes (McTaggart *et al.* 2020;
Alkhars *et al.* 2023) — because the sampling that generates public
fungal genomes selects against their co-occurrence, which we report as a
structural property of the archive, having tested it twice across four species
and 6,536 runs. Scarcity is not the whole account: on four arms the registered
decision rule turns out to have been close to unsatisfiable on the cohorts it
was registered against, because P(no wild-type copy) is collinear with the
predictor it was added to and the cohorts supply too few distinct covariate
patterns. A pre-registration can fail this way without any threshold being
moved, and the remedy is to register the detectable effect alongside the
threshold, which we did for v1.38 and not for the arms before it.

**The seventh is not explained that way, and we do not explain it that
way.** The Fan 2023 cohort carries the contrast — 41 isolates that have
lost the wild-type copy at *ERG11* and 29 deeply read heterozygotes
that retain it, across eight MIC doublings — and the arm was powered to
detect 1.125 doublings at 80%. No effect appeared. **Stated as a bound
rather than an absence: the effect lies below 1.125 MIC doublings.**
Enlarging the *C. albicans* frame from 50 to 80 isolates, the
direction most likely to reveal an effect, removed the trend rather than
sharpening it. The buffering mechanism itself is not in question — the
allele-replacement experiments stand — and nothing here contradicts them.
What this cohort settles is the magnitude, which those experiments were never
designed to give.

One qualification belongs with that bound, and we would rather state it than
have it found. The cohort spans copy numbers 2 to 16, so zygosity and
amplification are confounded across it, and 47 of its 104 carriers have no
well-defined buffered state at all. Restricted to the diploid stratum where
the two separate, and on the single substitution pair with enough carriers
either side of the contrast, the effect is +1.70 doublings rather than
nothing — close to what allele replacement gives, and above the bound. That
analysis is exploratory, rests on 30 isolates, and does not revise the
registered result; we report it because the alternative is to leave a reader
to discover that the frame the bound was measured in is one where the
mechanism cannot express itself cleanly. The bound holds for that frame. We
no longer think it is the frame the question should be settled in, and the
powered design that would settle it is specified above.

**Limitations.** Nothing here is validated experimentally. The premise has been tested directly by others, by exactly the allele-replacement experiment this work does not perform, and every cited experimental series used the binary het/hom contrast the method claims to improve on. The *phasing* instrument is no longer in that position: Section 3.2 scores it against haplotype assemblies built from long reads by a different assembler and finds 99.87% agreement, so where the method reports a phase an orthogonal determination confirms it. What remains unvalidated experimentally is the clinical premise — that the surviving copy governs the phenotype — and treating the method as a hypothesis generator still follows from that.

The *trans* prior's weakest point is a population, not a value. The asymptote is measured on pairs the reads resolve and applied to pairs they cannot, and those populations differ: in every genome with assembly truth the unresolved fraction exceeds that genome's own resolved fraction. Crucially, assembly truth exists only for divergent isolates whose resolved fractions are themselves high (0.295 and 0.308 over the same window the unresolved fraction is measured on; 0.239 and 0.248 by the library's own adjacent-pair measure), while the 0.097 measured across the six calibration isolates has **no orthogonal truth for its unresolved population at all**. The population gap is therefore established in direction and replicated, and unmeasured in magnitude for the isolates the headline value comes from. Cross-cohort comparisons of the two numbers conflate the population effect with strain divergence and we do not make them.

The priors
are fixed, not fitted. Denominators are small, and smaller than the row
count suggests: the truth set holds 63 rows, 60 of which are evaluated, but
these yield only **18 evaluable variant labels** (11/1/2/4 TP/FP/FN/TN),
giving precision 0.917 on n = 12 (Wilson 95% CI 0.65-0.99) and recall 0.846
on n = 13 (0.58-0.96). Those intervals are wide and we quote them rather than
the point estimates alone. The posterior is robust to caller choice; **the site set
is not** — 17,295 sites, 23.0% of one caller's biallelic SNV calls, are
absent from the other's output, and 4,995 (8.0%) the other way, so the
robustness shown in Section 3.4 is a property of the measurement, not of the
pipeline feeding it. Finally, nothing in this work has been reviewed by anyone
outside the author: internal consistency between the analysis code and the
records is not evidence of correctness, and an adversarial statistical review
has been prepared and not yet obtained.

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

**Figure 2.** The measured *trans* asymptote predicts held-out phase. Observed
*trans* fraction against separation in heterozygous-site steps, pooled over
12 890 743 read-resolved pairs from six *C. albicans* isolates. The
replications in Section 3.2 are not shown here. (a) The measured asymptote
(0.097), a constant fitted to the same data, and the conventional block-switch
model whose asymptote is fixed at 0.5. (b) Leave-one-isolate-out held-out
negative log-likelihood per pair for the three predictors, showing the gap to
the assumption (0.693 against 0.305) and the near-absence of a gap between the
fitted constant and the saturating form (0.3056 against 0.3046).

*Figures 4 and 5 moved to the Supplementary Material with the sections they support (S4, S6).*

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
- **S11** The trained network, and presence-based calling on synthetic truth
- **S12** The capability table, checked against the pipelines' own source and output
- **S13** Posterior calibration, simulation-based calibration of the LOH model, and recovery of injected tracts
- **S14** The isogenic hom-vs-het pool, read from source; and the phase asymptote at isolate-unit resolution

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
Archive. Where a source study's own data-availability statement directs readers to a corresponding author, we verified public read availability in the archive and used only runs that return public FASTQ (Supplementary Section S1); no analysis here depends on data obtained by request. No new sequence data were generated for this study.

## Supplementary Section S13 — Posterior calibration, simulation-based calibration of the LOH model, and recovery of injected tracts

*Moved from main-text Section 3.2. The LaTeX build carries this in `supplementary_original_paper.tex`; this file has no separate supplementary document, so it is retained here.*

On synthetic data at depths from 10 to 200 the zygosity posterior tracks the
calibration diagonal, with expected calibration error falling from 0.024 at
depth 10 to 0.001-0.003 above depth 60; scored against an independent caller's
genotypes on real data it is 0.003-0.011 (Supplementary Section S2).

The loss-of-heterozygosity model is checked more strictly, by
simulation-based calibration under its own generative model: 200 replicates,
36,000 windows, the randomised probability integral transform binned into
deciles. A correctly implemented sampler returns a uniform histogram, and
uniformity cannot be rejected (chi-squared 13.6, 9 d.f., *P* =
0.1361), with calibration error 0.0021.

**That limit has teeth:** simulation-based calibration draws its data
from the same geometric prior it checks, so it cannot detect a prior that
misses reality. We therefore fitted the mean tract length on held-out studies
rather than assuming it. Over 80 isolates and 113,680 covered windows,
leave-one-out fitting selected 100 kb in all six folds and never the 1 Mb
assumed, gaining 0.115 nats per window against a pre-registered margin of
0.002 — yet only 385 windows (0.34%) change call. The Poisson emission term
dominates at these heterozygous depths, so a transition prior wrong by an
order of magnitude leaves the output almost unaffected. This cuts against
Section 3.3, where measuring an assumed constant did change the answer, and
the contrast is the point: whether an unmeasured prior matters is empirical,
not presumed.

Calibration shows the posterior is well-behaved; it does not show the model
finds a tract it was not told about. We therefore simulated 200 genomes
carrying one injected tract each, 500 kb to 1.5 Mb at uniformly drawn
positions, and asked whether the scan recovered them (registered before the
harness existed). It recovered **200 of 200** at 50% reciprocal overlap,
placed their edges to a median of **2,720 bp** — below the 10 kb
window, the finest the scan resolves — and made no call that failed to
overlap the truth. **This tests the inference, not the biology.** The
tracts come from the generative process the model assumes; we have no cohort
with orthogonally determined LOH boundaries, so recovery of real loss of
heterozygosity remains unestablished, and we claim only that the machinery is
sound.

---

## Supplementary Section S14 — The isogenic hom-vs-het pool, read from source; and the phase asymptote at isolate-unit resolution

*Added in revision. Machine-readable extraction:
`data/validation/allele_replacement_synthesis.tsv`; per-isolate phase fits:
`data/validation/phase_law/per_isolate.md`.*

**The pool.** Every text- or table-stated heterozygous/homozygous MIC
contrast from the allele-replacement series was extracted from the source
(figure-only values were not estimated). Twelve comparisons carry both
arms: five from Sasse *et al.* (2012) and the studies it reports (MRR1
P683S twice, in two assay media; UPC2 G648D; ERG11 G464S forwards and
backwards), two TAC1 N977D reintroductions differing only in the wild-type
partner allele (Coste *et al.* 2006: heterozygotes at 16 and 32 µg/mL,
homozygote at 128), and five CRISPR-engineered *C. parapsilosis*
comparisons (Hartuis *et al.* 2024, EUCAST Table 2: ERG11 Y132F and K143R
in two backgrounds, MRR1 G583R). The homozygous-versus-heterozygous
increment is positive in 12 of 12, spanning 1 to 3 doublings (median 1.5,
mean 1.67); the heterozygous-versus-wild-type increment spans 1 to 5
(median 2). Two further series are qualitative in their texts and excluded
from the pool: the single-copy Darlington *ERG11* replacement (Kakeya
*et al.* 2000) and UPC2 A643T (Heilmann *et al.* 2010), in both of which
the second allele further raised resistance without a stated fold.
TAC1 G980E contributes its homozygous total (+4 doublings, Sasse *et
al.* 2012) with the heterozygote figure-only.

**Limits.** The pool is assay-conditional: the same MRR1 P683S contrast
is +2 doublings in SD medium and +3 in HR medium, and Coste's two partner
alleles give +3 and +2 for the same hyperactive allele. It sizes the
effect allele replacement can produce in a common background; it does not
predict clinical MICs, and the *C. parapsilosis* rows are a different
species from the cohorts assayed here. What it establishes is the target
the registered arms should have been built for: 1 to 3 doublings, against
the 4.5 to 25.5 they required (Section 3.5).

**The phase asymptote at isolate-unit resolution.** Section 3.2's interval
for the *trans* probability (0.090-0.104) treats pairs as independent. The
six per-isolate saturating-exponential fits (asymptotes 0.0842-0.1038)
give a t interval across isolates of 0.0898-0.1041 — essentially
identical, because between-isolate variance is small against the
within-isolate pair count. The pair-overlap concern therefore does not
widen the interval materially at this sample size; the interval's real
limit remains the one stated in Section 3.2, that it is measured on
read-resolved pairs and applied to pairs the reads cannot resolve.

**Robustness of the diploid-stratum estimate (Section 3.5).** Widening the
copy-number cap from 2 to 3 to 4 moves the Tobit estimate from +1.70 to
+1.42 to +1.19 doublings (intervals excluding zero at each cap; +1.05 at
CN ≤ 6, interval spanning zero) — attenuation as amplified, state-undefined
carriers enter, not a knife-edge at exactly 2. Leave-one-out over the 30
primary isolates spans +1.50 to +1.92, so no single isolate carries it.
Aneuploidy is constant (absent) in both arms of the stratum, so it cannot
confound there. A state-by-amplification interaction on all 57
state-defined carriers is negative by Tobit (−2.03, bootstrap interval
excluding zero) but not by Freedman–Lane permutation (p = 0.12); we report
both and read the interaction as suggestive only. Artifact:
`data/validation/v154_robustness.json`.

**Alt-copy dosage decomposition (exploratory).** Replacing P(no
wild-type copy) — which saturates at copy number > 2 — with alt-copy and
WT-copy dosages at *ERG11* Y132F (AF × CN and (1−AF) × CN; AF re-derived
from read depths, n = 110 carriers with Y132F depths) gives Tobit effects
of +0.35 doublings per alt copy (95% CI +0.20 to +0.52) holding WT copies
constant, and +0.57 per WT copy (−0.17 to +1.26) holding alt copies
constant. The WT-copy estimate is wrong-signed for protection and
includes zero; given total copy number, composition is null (−0.22 per
alt copy, −1.04 to +0.59) while total copy number itself carries the
association. The continuous-probability specification on the same rows is
likewise null for p_no_wt (+0.30, −0.32 to +0.98) with copy number (+0.35,
+0.24 to +0.47) and aneuploidy (+1.49, 0.00 to +2.13) carrying the signal.
Read together with the copy-number-cap attenuation above, the
diploid-stratum estimate should not be extrapolated across copy numbers:
above CN = 2 the MIC tracks locus dosage and lineage background, not
wild-type-copy protection. A pooled within-stratum fit across the
CN-known diploid cohorts (+1.74, +0.92 to +2.54) is dominated by the same
30-isolate stratum and is reported as a sensitivity, not as replication
(`data/validation/fan_erg11_alt_dosage.json`,
`carrier_stratified_tobit_pooled.json`).

**What the unresolved-phase prior does to candidate counts.** On the
73-isolate missed-calls manifest (8,918,330 measured sites, identical
inputs), the count of invisible unbuffered candidates — heterozygous
panel-gene variants whose same-gene partner is unresolved in phase — is
10,677 at the shipped prior of 0.5 and 88 at the measured resolved-pair
asymptote of 0.097; panel expected-unbuffered totals are 14,770 and 8,285
respectively (`missed_calls_benchmark_scaled{,_measured_prior}`).
Neither number is the right prior for its population: 0.097 is measured on
pairs the reads resolve, and on pairs they cannot the assembly genomes put
the *trans* fraction at 0.38, which lies 0.12 from the shipped 0.5 and
0.28 from 0.097. That asymmetry is the quantitative reason the shipped
default remains 0.5 for unresolved pairs despite Section 3.2: of the two
candidates, it is closer to the population it governs. Candidate counts
quoted anywhere under a single prior should be read with this range
attached.

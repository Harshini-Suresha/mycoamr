# Pre-registered analysis plan — does loss of heterozygosity predict azole MIC?

**Status:** pre-registration. This file is committed *before* the cohort
calling finishes. The analysis report records its SHA-256 so a reader can
verify the plan was not edited after results were seen. Any departure from
this plan is listed under "Deviations", with its reason and the date.

**Version:** 1.23, 2026-12-24. (v1.23 registers the discordance-selected call-level cohort, assembled on v1.19's own criterion after v1.18 and v1.19 both returned null for want of identifying variation; what was known at registration is disclosed in that section.)  (v1.21 registers, before the C. tropicalis atlas is merged, the telomere-proximal LOH prediction in that species, with the scaffold-end classification fixed before any LOH quantity is read; v1.20 registers, before the data, the design sensitivity for the architecture test; v1.19 registers the call-level extension of
Bridge B for the C. tropicalis primary frame, before any C. tropicalis VCF
existed; v1.18 registers the isolate-level head-to-head: does P(no
wild-type copy) predict MIC better than a binary genotype call.
v1.5 adds the matched-substitution zygosity
endpoint; v1.6 adds the two verified McTaggart series. Both were registered
before the isolates they apply to were called. v1.9 registers no test on
data in hand: it refuses two additions that would have failed the
registration checklist, records the public-data ceiling for serial series,
and fixes a primary endpoint for serial data obtained after 2026-12-18.)

## Question

In serial *Candida albicans* isolates from patients on fluconazole, does
loss of heterozygosity (LOH) at resistance loci, or the number of resistance
mutations no longer buffered by a wild-type allele, increase with the
fluconazole MIC?

This is a re-analysis of the Ford et al. 2015 cohort (38 isolates from 10
patients with serial isolates; 42 isolates including singletons). The
primary quantity is defined by `mycoamr.zygosity.transitions`:
`unbuffered_after`, the number of resistance-matching calls with no
remaining wild-type allele at that locus (homozygous alternate, or
heterozygous in trans by read-backed phasing). `buffer_losses` is the number
of calls that changed from buffered to unbuffered. Both are computed with
the package's default diploid thresholds.

## Data and inclusion

- Manifest: `data/ford2015_cohort.tsv` (run accession, isolate, patient,
  fluconazole MIC µg/mL, MIC source, mapping caution).
- Calls: one annotated VCF per run, produced by the pinned pipeline in
  `kaggle/ford_cohort_calling.ipynb` (bwa → bcftools mpileup/call →
  bcftools csq → `mycoamr annotate`), with per-isolate coverage BED and
  depth summary.
- A series is a patient with at least two isolates and numeric MICs at both
  ends. Baseline = lowest MIC (tie: lowest isolate number); endpoint =
  highest MIC (tie: highest isolate number). This tie rule is fixed here,
  before looking at the data.
- Missing VCF, missing BED, or a non-numeric baseline/endpoint MIC excludes
  the series from the primary analysis, with the reason reported. No
  imputation.

### Coverage rule (fixed in advance)

- Genome-wide LOH is computed only for isolates whose covered fraction of
  the 14,282,666 bp reference is **≥ 95%**. Below that, all LOH-derived
  quantities are **missing, not zero**, and the isolate is flagged.
- The primary `unbuffered` endpoint is locus-level and is *not* discarded
  for low genome-wide coverage; it is still reported. A pre-specified
  sensitivity analysis excludes such isolates entirely.
- The 95% rule applies per isolate. A series whose baseline or endpoint is
  LOH-unusable has no LOH delta; the primary unbuffered delta remains.
- Isolate SRR1544598 (3731) is known before analysis to be ~78% covered
  with high depth (a coverage artefact, not low input). It is retained for
  the locus-level primary endpoint and excluded from LOH endpoints.

## Primary endpoint (one test)

For each eligible series, Δunbuffered = endpoint unbuffered − baseline
unbuffered. Association with log2(endpoint MIC / baseline MIC) is measured
by **Spearman's rank correlation** (two-sided, α = 0.05), because the
series are few and MICs are on a doubling scale with ties.

- Effect size: ρ, with a 95% percentile bootstrap CI (10,000 resamples of
  series, seed 20261210).
- Significance: permutation test, 10,000 permutations of the MIC fold
  changes, two-sided; p = (1 + #{|ρ*| ≥ |ρ|}) / (1 + B).
- n, number of tied pairs, and every series' values are reported, whether
  or not significant.

## Secondary endpoints (reported, multiplicity-corrected)

1. Endpoint unbuffered count vs log2 endpoint MIC (across all eligible
   isolates with a numeric MIC).
2. Δbuffer_losses vs log2 MIC fold change.
3. ΔLOH bp vs log2 MIC fold change, using only isolates passing the
   coverage rule.
4. Heterozygous-call density (per covered Mb) change vs MIC fold change.

Benjamini–Hochberg is applied across the four secondary endpoints; the
primary is reported unadjusted. (A series contributes one pair, so there is
no within-series test to correct across; see Deviations.) A sensitivity
analysis repeats the primary after excluding any series whose baseline or
endpoint fails the coverage rule. All results, including nulls, are reported.

## Pre-registered extension, v1.1 (prediction 3)

Added 2026-12-11, while the fixed-pipeline cohort calling was still running
and before any fixed-pipeline cohort VCF was analysed. The superseded repair
VCFs were not used for this endpoint. This extension does not change the
primary endpoint, the four secondary endpoints, their BH family, the coverage
rule, or any threshold.

**Question.** Are resistance-matching loci inside LOH tracts more often than
matched loci elsewhere in the same genome? This is prediction 3's internal
control: total LOH can rise because a genome is unstable generally, whereas
preferential LOH at resistance loci would be a distinct observation.

**Locus.** A unique `(chromosome, position)` carrying at least one
resistance-direction match, as defined by
`mycoamr.cohort.metrics.resistance_calls`. Sensitivity records are excluded.
Multiple resistance records at one variant count once. Variant-level, not
gene-span.

**Assayable sample.** An isolate enters only if its LOH map is assessed under
the 95% coverage rule. A locus enters only if its chromosome has covered
bases and the position lies in a covered region; otherwise it is counted as
skipped.

**Null.** For each assayable locus, one matched position on the same
chromosome, uniform over that chromosome's covered bases. Equivalently, the
position is in LOH with probability `p = covered LOH bp / covered bp` on that
chromosome. The number of loci per isolate and their chromosome assignment
are preserved.

**Statistic and test.** `K` = total observed assayable loci in LOH. `K*` is
the same sum from B = 10,000 matched draws with seed 20261211. One-sided
p = `(1 + #{K* >= K}) / (1 + B)`. The enrichment ratio is `K / mean(K*)`.
Report `K`, the matched-null expectation, the ratio, the p-value, per-isolate
observed/expected/skipped counts, and the number of assayable isolates.

This is one pre-specified test and is **not** part of the BH family. No
series-level enrichment test is added: the MIC association remains the
primary and secondary analysis.

**Limitations, stated with the result.** The null does not match local gene
density, GC or heterozygosity, and the locus is variant-level rather than
gene-span. Power is low when few resistance loci are present. LOH is the
counting scan, not the coverage-aware HMM. A null result would not refute
buffering: LOH can remove a wild-type allele without covering the resistance
variant itself.

## Probabilistic buffering sensitivity, v1.2

Added 2026-12-14, before any probabilistic buffering value was computed
for this cohort. This extension does not change the primary endpoint,
the four secondary endpoints, their BH family, the coverage rule, or any
threshold. The pre-registered hard counts remain the primary analysis;
everything here is reported beside them, labelled not pre-registered.

**Quantity.** For each resistance call, `P(no wild-type copy)` from
`mycoamr.zygosity.buffering`: the genotype posterior re-weighted by the
LOH-mixture prior (the HMM window posterior at the locus; a duplicated
haplotype converts a heterozygous site to AA or aa with a stated residual
heterozygote rate of 0.02), plus a heterozygous-in-trans partner term
(resolved phase as observed; unresolved phase at a stated trans prior of
0.5). Per isolate, the expected unbuffered count is the sum over
resistance calls; it is reported only when every resistance call was
assessed, and missing otherwise. Where the HMM did not run or refused
(including isolates below the coverage rule), the estimate is
genotype-only and flagged as such per call.

**Statistic.** The Spearman correlation of Δexpected-unbuffered against
log2 MIC fold change across series, with the same bootstrap/permutation
machinery as the primary, reported in the sensitivity block. It is not
part of the BH family and cannot rescue or replace the primary result.
Prediction 2 (trans compound heterozygotes) enters this quantity
directly: a trans pair contributes near 1 per variant where the hard
count contributes 1 only when phase was supplied to `compare` and the
call read heterozygous.

**Limitations, stated with the result.** The HMM posterior at a locus
includes that variant's own heterozygous count (one of ~50 per window);
the residual-heterozygote rate and the unresolved-trans prior were stated
assumptions; they are now calibrated in
`data/validation/buffering_calibration.md` (batch4 density-ratio
residual-het estimate 0.074 pooled vs the 0.02 default, with negligible
sensitivity on real panel variants; resolved short-range trans fraction
0/53, Wilson [0, 0.068], while the 0.5 unresolved prior is load-bearing
for het-het pairs and flagged per estimate). Aneuploid loci have no state
in the model.

## Measured het-step trans prior, v1.3

Added 2026-12-15, **after the v1.2 flat-prior probabilistic values had
been computed for this cohort** — so, unlike v1.2, this change is not
claimed to predate seeing those values. It is a revision of one term
inside the v1.2 sensitivity quantity only: the primary endpoint, the
four secondary endpoints, their BH family, the coverage rule and every
threshold are unchanged, the pre-registered hard `unbuffered` count is
untouched, and the v1.3 expected-unbuffered statistic remains in the
sensitivity block, not pre-registered, unable to rescue or replace the
primary result. The measurement it rests on is outcome-blind: no MIC
data enter `examples/measure_trans_prior.py`, the fit, or
`q` below.

**Change.** Where v1.2 used a flat unresolved-trans prior of 0.5, v1.3
uses the reference-matching block-switch model in
`mycoamr.zygosity.buffering.p_trans_unresolved_at`: for an unresolved
same-gene partner `steps` heterozygous-site intervals away (1 =
adjacent het sites, counted from the isolate's own het-site positions
in its VCF),

    P(trans | both heterozygous, unresolved)
        = 0.5 * (1 - (1 - 2q)^steps),   q = 0.0271

(`DEFAULT_TRANS_SWITCH_Q`; asymptote 0.5, per-bp block off). Resolved
cis/trans phase is used exactly as observed in both versions. Adjacent
het sites therefore contribute ≈0.027 rather than 0.5, and the
probability rises toward the 0.5 independence asymptote as steps
accumulate. Callers that supply no het positions, and any caller
passing `trans_q=None`, recover the v1.2 flat 0.5 explicitly; estimates
carrying an unresolved partner keep their caveat.

**Measurement.** Genome-wide read-backed phasing in the four
BAM-retained isolates (`examples/measure_trans_prior.py`; counts in
`data/validation/trans_prior/*.json`), fitted in the regenerated
`data/validation/buffering_calibration.md`: the step-only fit on
same-coding-gene pairs — the population buffering applies it to —
gives q = 0.0271 over 46,641 resolved pairs (observed trans fraction
0.043 at steps = 1 rising to 0.141 at steps = 8); genome-wide the fit
is q = 0.0375 over 872,382 resolved pairs. Rationale, as stated in the
calibration report: against a haploid reference, short-range het pairs
are cis unless the reference-matching block switches between them, and
those switches accumulate with separation — which the flat prior
denied and the step model prices in.

**Statistic.** Unchanged from v1.2: Spearman correlation of
Δexpected-unbuffered (now the v1.3 expected count) against
log2 MIC fold change across series, with the same bootstrap/permutation
machinery, reported in the sensitivity block only.

**Limitations, stated with the result.** The fit is measured only
within the short-read reach (≤600 bp, ≤8 het steps). A joint per-bp
component fits weakly there (same-gene: q = 0.024, block ≈13.1 kb,
ΔAIC ≈ 6.5 over step-only) and extrapolates strongly beyond it, so it
is off in the shipped default; long reads are the measurement that
could turn it on (`docs/LONGREAD_VALIDATION_PLAN.md`, execution still
pending). The step count itself depends on called het sites. On real
panel-gene sites the measured-vs-flat change is load-bearing where it
applies (median |ΔP(no wild-type copy)| 0.217 over 590 partnered sites
in `buffering_calibration.md`), which is precisely why the v1.2 flat
values remain on record (in git history and in the calibration
sensitivity bounds) rather than being silently overwritten, and why
the hard primary count is untouched. Aneuploid loci remain
unmodelled.

## All-timepoints sensitivity (post hoc, 2026-12-15)

Added 2026-12-15, **after the primary result was known** and before any
consecutive-pair value was computed for this cohort. This is a post hoc
sensitivity, labelled as such everywhere it is reported. It does not change
the primary endpoint, the four secondary endpoints, their BH family, the
coverage rule, or any threshold, and it cannot rescue or replace the primary
result.

**Question.** The primary test uses one baseline→endpoint delta per series
and discards intermediate isolates. Does the same endpoint —
Δunbuffered against Δlog2 MIC — computed over every consecutive interval
show the same direction, using each interval in which an MIC rise and an
unbuffered change might coincide?

**Pairs.** Within each series, isolates with a numeric MIC are ordered as
everywhere else in this plan — by MIC, ties by isolate number (the manifest
has no collection dates, so this is not a verified chronology) — and
consecutive pairs are adjacent isolates in that order. A pair enters only
if both ends were analysed; a pair touching a missing VCF is excluded and
named, and the chain is never compacted across the gap. The hard-count
`unbuffered` quantity is used, exactly as in the primary; on a complete
chain the consecutive deltas telescope to the primary delta. The formal
all-isolate inference remains the mixed-effects model below, whose rows are
every isolate with a numeric MIC and a VCF (intermediates and singletons
included).

**Statistics.** Pooled Spearman ρ over all included pairs as the point
estimate. Pairs from one patient are not independent, so the primary's
iid resampling over observations is not reused: the 95% interval is a
patient-cluster bootstrap (patients resampled whole, 10,000 resamples,
seed 20261216) and the two-sided p-value permutes Δunbuffered only within
each patient across that patient's intervals (10,000 permutations, seed
20261217; `p = (1 + #{|ρ*| ≥ |ρ|}) / (1 + B)`). A patient with a single
pair contributes no timing information to the permutation, and the report
states how many patients have more than one pair. Counts of pairs,
excluded pairs, patients, and isolates that are neither baseline nor
endpoint are reported with every pair's values.

## Mixed-effects model (secondary)

Isolate-level model:
`unbuffered ~ log2(MIC) + timepoint + (1 | patient)`, Gaussian random
intercept, REML = false, fit with statsmodels if installed. Timepoint is
the isolate's rank within its patient by collection/MIC order (0 = first,
ties by isolate number). Report n isolates, n patients, coefficient
estimates with 95% CI, whether the fit converged, and the random-intercept
variance. If it does not converge, report the failure and the fixed-effect
OLS fit; no alternative model is selected based on p-values. The model is
secondary and cannot rescue a null primary result.

## Orthogonal validation (pre-specified subset)

For at least two isolates spanning the heterozygosity range, BAMs are kept
and variants are re-called with FreeBayes and GATK HaplotypeCaller.
Concordance is reported as: shared sites, caller-only sites, exact-genotype
agreement, allele-level agreement, and heterozygous-call counts per caller.
Read-backed phasing is run on the retained BAMs; calls that change buffering
status under phasing are reported separately, not folded into the primary.

## Synthetic calibration (pre-specified grid)

Reads are simulated over a reference window at allele fractions
0.05, 0.10, 0.20, 0.35, 0.50, 0.65, 0.80, 0.95 and depths 10, 30, 60, 100,
then called with the same bwa/bcftools pipeline. For each cell, report the
called allele fraction and the zygosity class; the calibration table is a
sensitivity analysis of the caller, not a result about the cohort. LOH
detection is calibrated separately on synthetic VCFs with a planted tract
(2 Mb, 5 Mb) at heterozygous densities 0.5, 1.0, 2.0 per kb; detection is
any called tract overlapping the planted one, and false-positive bp is
reported.

## Truth set and error rates

Truth labels come from the published cohort and the notes in
`notes/source-findings.md`; each row records its source. Labels are
variant-level where the publication names the variant, and isolate-level
otherwise. Evaluation reports:

- precision, recall and F1 for resistance calls, with Wilson 95% CIs;
- false positives on the susceptible reference SC5314 (bait);
- any call supported only by negative-confidence FungAMR records that is
  nevertheless reported as resistance (the "bait" failure mode);
- expected vs observed unbuffered counts per labelled isolate.

Evaluator code: `src/mycoamr/benchmark/truth.py`. Truth rows:
`data/truth_set.tsv`. Rows for isolates whose run is not in the delivered
cohort are skipped and counted, not silently dropped.

## Matched-substitution zygosity endpoint, v1.5

**Registered 2026-12-15, before any of the isolates it applies to have been
downloaded or called.**

### Honest provenance — read this first

This endpoint is **not blind**. It was motivated by an observed result: in
Coste et al. 2007 group C, three isolates carrying *ERG11* S405F at
NC_032093.1:148488 differed only in zygosity, and the heterozygote had a
fluconazole MIC of 0.25 against 16 and 32 for the two homozygotes. That
pattern was seen before this section was written.

What is pre-registered is therefore narrower than "a new hypothesis", and
the claim made of it must match:

- The **design, inclusion rule, statistic and decision threshold** below are
  fixed before the target isolates exist as called data. Nothing here can be
  tuned to their results.
- The **hypothesis** is not independent of Coste group C and must never be
  reported as though it were. Group C is excluded from the test set (below)
  precisely because it generated the hypothesis.

A reader should treat this as a pre-registered *confirmation* of a pattern
found in three isolates, not as a discovery.

### Question

Among isolates carrying the *same* resistance substitution at the *same
locus*, is the azole MIC higher when that substitution is homozygous than
when it is heterozygous?

This holds the substitution, the locus and the resistance mechanism constant
by construction. Variant burden, which the v1.4 post-hoc partial correlation
had to control for statistically, cannot explain a difference here: both
groups carry the same variant. That is the point of the design.

### Data and inclusion

Target set: isolates with a published azole MIC and an ENA WGS run, drawn
from `data/fungamr_ena_cohort.tsv` rows classified `candidate_new`, which at
registration are **PRJNA689765 (16 isolates, fluconazole 8-256 µg/mL),
PRJNA664290 (5, 0.5-256) and PRJNA613282 (5, 1-4, miconazole)** — 26
isolates, none yet called.

Eligibility, all fixed here:

1. The isolate passes the existing coverage rule (section "Coverage rule").
2. The substitution is a FungAMR record for the tested drug at confidence
   >= 6, in *C. albicans*.
3. The call is not flagged `zygosity_unknown`; allele depth >= 10 at the
   site.
4. A (gene, substitution, drug) stratum enters the test only if it is
   observed **both** heterozygous and homozygous in at least 2 isolates each,
   so every stratum carries a within-stratum contrast.
5. **Coste group C is excluded**, as the hypothesis-generating set.
   PRJNA892132 is excluded: its 5 isolates all report caspofungin 2.5 µg/mL,
   so it carries no MIC variation.

If no stratum meets rule 4, the endpoint is reported as **untestable** with
the stratum counts shown. That is a possible outcome and will be reported as
such, not replaced with a different test.

### Primary test (one test)

Stratified comparison of log2(MIC) between homozygous and heterozygous
carriers, with (gene, substitution, drug) as the stratum:

- Statistic: the **van Elteren** stratified Wilcoxon rank-sum statistic,
  which pools within-stratum rank comparisons and never compares isolates
  carrying different substitutions.
- Effect size: median within-stratum log2(MIC) difference, hom - het, with a
  95% percentile bootstrap CI (10,000 resamples **of isolates within
  stratum**, seed 20261215).
- Significance: permutation test, 10,000 permutations of the zygosity label
  **within stratum**, two-sided, p = (1 + #{|S*| >= |S|}) / (1 + B). The
  within-stratum restriction is what makes the null "zygosity is unrelated to
  MIC given the substitution" rather than "all isolates are exchangeable".
- Decision: two-sided alpha = 0.05.
- Reported regardless of outcome: every stratum, its n_het, n_hom, its
  per-isolate MICs, and the statistic.

**Direction is specified in advance:** the buffering thesis predicts
hom > het. A significant result in the *opposite* direction falsifies it and
will be reported as falsification, not as "an association".

### Secondary endpoints (BH-corrected across the three)

1. Same test restricted to *ERG11* strata only.
2. Same test with allele fraction, not genotype call, as the exposure:
   Spearman of allele fraction against log2(MIC) within stratum.
3. Dose-response across three zygosity levels where an LOH call is
   available: heterozygous, homozygous-by-LOH, homozygous-other.

Benjamini-Hochberg across these three; the primary is unadjusted.

### What would falsify the buffering thesis here

Any of: a null primary with adequate strata (>= 4 strata, >= 16 isolates); a
significant effect in the het > hom direction; or an effect that disappears
when allele fraction replaces the genotype call, which would indicate the
genotype caller rather than the biology is driving it.

### Stopping rule

The 26 isolates named above are the whole target set. No isolate will be
added after results are seen; if a later cohort is added it becomes a
separate, separately registered replication.

## McTaggart 2020 series, v1.6 (registered before calling)

**Registered 2026-12-15, before either McTaggart run has been downloaded or
called.** Unlike the v1.5 endpoint, this addition is fully blind: no genotype
from these isolates has been observed.

Two verified series join the serial cohort, taking it from 10 eligible series
to 12:

| patient | baseline | endpoint | fluconazole MIC |
|---|---|---|---|
| PA0188 | SP0206, day 0 | SP0369, day 83 | 0.5 -> >= 256 |
| PA2062 | SP2512, day 0 | SP2683 | 2 -> >= 256 |

The other 10 rows of `data/mctaggart2020_cohort.tsv` stay excluded: three are
echinocandin cases whose FLU and VORI cells are empty in Table 4, which an
earlier revision of this repository wrongly recorded as usable fluconazole
series.

**Censoring rule, fixed here before the data exist.** Both endpoint MICs are
reported as ">= 256", so the true value above that bound is unknown. They are
entered as **256**, which understates the fold change from baseline. The
hypothesis predicts a positive association between loss of buffering and MIC
rise, so understating the rise biases the test *toward the null*: this choice
cannot manufacture a positive result. The alternative, dropping censored
series, would discard both verified series and leave the cohort at 10.

**The combined manifest is a new file,** `data/combined_cohort.tsv`, not an
edit to `data/ford2015_cohort.tsv`. The Ford manifest is the input to the
pre-registered primary endpoint whose result has been reproduced
byte-identically, and appending to it in place would silently change that
result the moment these runs are called. Both remain runnable, so the
Ford-only result stays reproducible.

**Power, stated in advance.** 12 series does not fix the underpowering and is
not claimed to. At n=12 the permutation test requires |rho| >= 0.580 against
an observed Ford effect of 0.464, giving roughly 32% power — up from 26% at
n=10, and still far below the ~35 series needed for 80%. These two series are
added because they are verified and available, not because they rescue the
endpoint. The primary endpoint is expected to remain null and will be
reported as null.

## Fluconazole tolerance endpoint, v1.7 (registered before computing)

> ### CORRECTION, 2026-12-15, added after the result was computed
>
> **The claim immediately below is false, and it is left in place rather
> than edited so the error is visible.** Every isolate-level association
> registered here had already been computed and was sitting in
> `data/validation/scott_bulk_replication.md` before this entry was
> written. The Spearman values produced by the "pre-registered" run match
> that file to four decimal places: genome -0.077, Chr1 -0.247, Chr3
> -0.198, Chr4 +0.262. The registration was written without checking the
> repository for a prior analysis of the same variables.
>
> **This endpoint therefore has no pre-registration value for the
> isolate-level results and must not be presented as a pre-registered
> test.** The prior file also records the published values from Scott et
> al.: Chr1 r = -0.25 p = 0.033, Chr3 r = -0.28 p = 0.016, Chr4 r = +0.35
> p = 0.003. So the Chr1 signal is not a finding of this project at all --
> it is the cohort authors' own published result, already replicated here
> before today.
>
> What v1.7 does add, and what alone may be reported from it, is the
> **cluster-aware treatment**: case-level rho over 44 cases, a bootstrap
> resampling cases rather than isolates, a between-case permutation, and
> BH correction across the three chromosomes. Those numbers (-0.224,
> -0.402, -0.178, +0.075) are new. They are a methodological improvement
> on a known result, not a new result.

**Registered 2026-12-15. No association between the exposure and the outcome
below has been computed at the time of this commit.** What has been
inspected is each variable's own distribution and the clustering structure,
which fixes the design; nothing that relates one to the other.

### Why this endpoint exists

The serial MIC endpoint is structurally underpowered and cannot be rescued:
at 12 series it needs |rho| >= 0.732 and the sweep of all 646 ENA
*C. albicans* studies found essentially no further serial sets. Scott 2026
is useless for MIC -- 100 of 101 isolates sit at fluconazole MIC50 0.5 -- but
carries a *different* phenotype with real variation, and the buffering
thesis makes a prediction about it.

Tolerance, measured as supra-MIC growth (SMG), is growth that persists above
the MIC. If a heterozygous resistance or stress-response allele is buffered
by its wild-type homologue, then loss of heterozygosity should raise
tolerance just as it raises resistance. This has not, to our knowledge, been
tested against genome-wide zygosity.

### Data and inclusion

`data/scott2026_cohort.tsv`. **87 isolates across 44 cases**: 88 carry a
mean SMG, and **SRR33436583 is excluded** because its value of 556 is
impossible for a growth fraction bounded near 0-1. That exclusion is not a
judgement made here -- the row already carries `smg_caution =
scale_anomaly`, recorded when the cohort was built. All 87 carry a published
genome heterozygosity.

### Primary test (one test)

Spearman rank correlation between **published genome heterozygosity (%)**
and **mean fluconazole SMG**, two-sided, alpha = 0.05.

- Effect size: rho, with a 95% **cluster** bootstrap CI resampling *cases*,
  not isolates, 10,000 resamples, seed 20261215. 17 of the 44 cases
  contribute more than one isolate, so isolate-level resampling would
  understate the interval.
- Significance: permutation test, 10,000 permutations of the SMG values
  **between cases**, two-sided, p = (1 + #{|rho*| >= |rho|}) / (1 + B).
- Sensitivity, pre-specified: repeat on one isolate per case, the earliest
  `relative_day`, n=44.

**Direction is specified in advance: negative.** Lower heterozygosity means
less buffering, which the thesis predicts raises tolerance. A significant
*positive* correlation falsifies it and will be reported as falsification.
This expectation is not independent of the Ford cohort, where heterozygous
density against log2 MIC gave rho -0.748; that is a different cohort and a
different phenotype, but the direction was known before this was written and
saying otherwise would be false.

### Secondary endpoints (BH across the three)

Chromosome 1, 3 and 4 heterozygosity against mean SMG, same test. Chromosome
3 carries *ERG11* and *TAC1* and is the one the thesis most directly
implicates, but it is a secondary endpoint and is corrected with the others.

### Power, computed before any result

Minimum detectable |rho| at 80% power, two-sided alpha = 0.05: **0.297 at
n=87**, and **0.370** at the case level, n=44. Against 0.732 for the serial
endpoint at n=12. This endpoint is adequately powered for a moderate effect,
which is the point of adding it.

### What this does and does not test

The exposure is the **published** heterozygosity from Scott 2026, not a
`mycoamr` call. So this tests the *biology* of the buffering thesis and is
deliberately independent of our variant calling -- a reviewer cannot object
that the tool produced both sides of the correlation. It therefore does not
validate the software.

Once the Scott VCFs finish calling, the same test will be repeated with
`mycoamr` zygosity calls as the exposure, registered here as a **secondary
confirmatory analysis**: agreement between the two would show the library
recovers a biological signal that is independently measurable, and
disagreement would be evidence about the calling. Both outcomes are
reportable and the published-heterozygosity result stands as primary
whichever way the second goes.

## Coste matched-substitution replication, v1.8 — registered and declared NOT RUNNABLE

**Registered 2026-12-15, with its own conclusion: this replication cannot be
run validly on the Coste cohort, and no p-value from it should be reported.**
The entry exists so the attempt is on the record and so nobody, including a
later version of this project, runs it naively and reports the result.

### Why it was considered

Nine Coste isolates now have VCFs and fluconazole MICs, and several
substitutions appear at both zygosities across them. That is superficially
the v1.5 matched-substitution design with data already in hand.

### Disclosure, before anything else

The genotypes were **already inspected** before this was written -- which
variants are heterozygous in which isolate was printed and read while
examining group B -- and the MICs were already known (DSY731 0.125, DSY732
16, DSY735 32, DSY347 0.25, DSY348 16, DSY289 >128, DSY2321 0.25, DSY2322
16, DSY2323 32). Nothing here could be confirmatory even if the statistics
worked. It would be exploratory at best.

### Why it fails, and it is not the contamination

Counting strata with at least two isolates at each zygosity:

- genome-wide: **7,818 strata** from **9 isolates**
- restricted to the azole panel: **9 strata** from the same 9 isolates

The first number is the problem in plain sight. A stratified test such as
van Elteren treats strata as independent units; these are 9 isolates counted
7,818 times. The p-value would be arbitrarily small and would mean nothing.

Restricting to the panel does not rescue it, because the strata partition by
**group**, and group determines both mechanism and MIC:

| stratum | heterozygous | homozygous |
|---|---|---|
| MDR1 667129 | DSY289, DSY347, DSY348 (all group B) | DSY731, DSY732, DSY735 (all group A) |
| MDR1 667875 | DSY289, DSY347, DSY348 (all group B) | DSY731, DSY732, DSY735 (all group A) |
| CDR2 1051897 | DSY2321-2323 (all group C) | group A + group B |

Zygosity is a proxy for which clinical series an isolate came from. Any
association recovered would be the group effect -- different resistance
mechanisms, different patients -- and not a zygosity effect. With 9 isolates
in 4 groups there is no way to separate them.

### The rule this establishes

**The unit of independence is the isolate, not the stratum.** A
matched-substitution test needs enough isolates that strata are not
re-counts of the same few genomes, and it needs zygosity to vary *within* a
group rather than between groups. The 26 isolates registered under v1.5 were
chosen across three BioProjects for exactly that reason, and v1.5's
requirement of at least two isolates at each zygosity *within a stratum*
should be read alongside this: it is necessary, not sufficient.

If v1.5 returns strata that turn out to be similarly confounded with study
or patient, the same reasoning applies and the result is **untestable**, not
null -- as v1.5 already states.

### What the Coste data is still good for

Group C remains the clearest single-locus illustration of the thesis: the
same *ERG11* S405F at three zygosity states with MICs 0.25, 16 and 32. It is
an illustration of the mechanism, explicitly hypothesis-generating, and it
is already reported as such. It is not evidence that survives a statistical
test, and nothing above changes that.

## Before registering any further endpoint — checklist

Added 2026-12-15 after v1.7 was registered as pre-specified when its
isolate-level results already existed in `data/validation/`. The failure was
not dishonesty; it was not looking. These steps are cheap and would have
caught it.

1. `grep -rniI '<exposure>' data/validation notes manuscript` and the same
   for the outcome. A prior analysis of the same two variables makes a
   pre-registration claim false no matter when the plan was written.
2. Check whether the cohort's own authors already published the
   association. Replicating a published result is worth doing and worth
   reporting, but it is a replication, and calling it a registered finding
   of this project is a misrepresentation.
3. State in the entry what was already known about the association and
   from where, before stating the hypothesis.
4. Only then write the direction, the test and the power.

A registration that cannot survive step 1 should be written as a
replication, which is what it is.

## Serial-cohort data ceiling and a prospective primary, v1.9

**Registered 2026-12-18. This entry registers no test on any data now in
hand, and deliberately so.** It records (a) a systematic search establishing
that the serial cohort cannot be meaningfully grown from public data, and
(b) the endpoint that will be primary *if* new serial isolates with varying
fluconazole MICs are ever obtained. Two additions that were considered and
**refused** are recorded first, because refusing them is the substantive
decision here.

### Refused: adding the Coste 2007 groups to the serial primary

The Coste groups are progenitor-to-derivative sets with large documented MIC
rises (A: 0.125 -> 16 -> 32; B: 0.25 -> 16 -> >128; C: 0.25 -> 16 -> 32),
nine isolates already called in `data/coste2007/vcf`. Adding them as three
serial series would take the cohort from 12 to 15. It is refused, on the
checklist in "Before registering any further endpoint":

1. **Step 1 fails.** `grep -rniI coste data/validation notes manuscript`
   returns nine hits carrying zygosity language, across eight files
   including `truth_set_report.json` and the cohort reports. v1.8 already
   discloses, for all nine isolates, that "the genotypes were **already
   inspected**" and lists every MIC. Group C is fully observed at the
   variant level (DSY2321 0/1 AF 0.52 MIC 0.25; DSY2322 1/1 AF 0.98 MIC 16;
   DSY2323 1/1 AF 1.00 MIC 32, annotated `homozygous_by_loh`). No part of
   this cohort is blind. A pre-registration claim over it would be false.
2. **Step 2 fails.** The cohort's own authors published the association:
   Coste et al. 2006 report *TAC1* mutation coupled with chromosome 5 LOH
   mediating azole resistance (`notes/prior-art-search.md`). Adding these
   series and reporting the result as a registered finding of this project
   would misrepresent a replication of the source authors' own result.
3. **Double-dipping.** Group C is already the manuscript's headline
   single-locus illustration of the thesis. Data used to illustrate a
   hypothesis cannot then be counted as evidence confirming it.
4. **The v1.8 confound applies unchanged.** v1.8 established that for these
   isolates zygosity is a proxy for group, and group determines both
   mechanism and MIC. As serial series the groups are *still* one mechanism
   each (A: TAC1 dM677 with wild-type *ERG11*; B: A736V with S405F+Y132H;
   C: G980E with S405F), so a three-series association would again be a
   group effect.

Group C stays what v1.8 says it is: a mechanism illustration, explicitly
hypothesis-generating, already reported as such. **The serial cohort
therefore stays at 12 series and its primary endpoint stays null.**

### Refused: promoting the probabilistic endpoint on the existing cohort

The probabilistic sensitivity (v1.2/v1.3, Delta expected-unbuffered) is the
better-powered statistic — it is continuous where the hard count is a small
integer. Its values for this cohort are already computed and reported
(Ford-only rho = 0.596, p = 0.076; combined rho = 0.466, p = 0.129).
Promoting an already-computed sensitivity to primary after seeing that it
is the stronger of the two is the textbook form of the move this plan exists
to prevent. It is refused for the existing cohort, and v1.3's status as a
labelled sensitivity is unchanged.

### Recorded: the public-data ceiling for serial series

A systematic ENA sweep on **2026-12-18** (`result=read_run`, `tax_eq(5476)`,
`library_strategy="WGS"`, all fields including `collection_date`, `host`,
`isolate`) returned **4,516 runs across 192 studies**, of which 3,189 carry a
usable collection date and 58 studies hold more than one distinct date. This
searched on sample/host/date structure rather than strain names, which is
what the earlier FungAMR-to-ENA join (`data/fungamr_ena_cohort.tsv`, 1,265
rows, **zero** serial candidates, 1,202 of them SC5314) could not do.
Reproducer: `examples/serial_cohort_sweep.py`; the frozen query result is
`data/validation/serial_cohort_sweep/ena_calbicans_wgs_2026-12-18.tsv`,
SHA-256 `0b2263c8b621ed4ba64140949d4c0b79bcc84c72296e74637c4a1187bbd8c000`,
summarised in `serial_cohort_sweep.json`. (Read that TSV with
`newline=""`: `sample_title` contains embedded newlines, and without it a
naive reader silently undercounts the runs.)

Exactly one study yields subject-resolved series: **PRJNA926612**
(University of Rochester, oral yeast), whose aliases of the form
`<subject>c_v<visit>` resolve to **47 child subjects with at least two
visits, 146 paired runs**, spanning to three years and up to six visits. No
other study in the archive exposes its subject structure in a form that can
be resolved without guessing, which is itself a limit on this search: a
series written only in a paper's tables stays invisible here. PRJNA926612 is
unusable for this endpoint regardless. Its
companion susceptibility paper (Alkhars et al., *J Fungi* 2023,
doi:10.3390/jof9050580) reports, for 114 *C. albicans* isolates, a
fluconazole MIC range of **0.25-1 ug/mL and 100% susceptible in every age
group (0 SDD, 0 resistant)**, and publishes MICs only in aggregate, with no
isolate-to-accession mapping. A serial design whose outcome does not vary
tests nothing -- the same defect as the Scott tolerance endpoint, recorded
under v1.7.

**Conclusion, stated as a limitation rather than discovered later by a
reviewer:** across the public archive there is essentially no further
*C. albicans* serial material with varying fluconazole MICs. The realistic
ceiling is the 12 registered series plus the 3 non-blind Coste groups, i.e.
15, against the ~36 the hard-count primary needs at the observed effect.
**The serial-delta design cannot be rescued from public data.** Any future
attempt needs isolates with primary MIC measurement, which is a
data-collection problem and not an analysis one.

### Prospective primary, for data that does not yet exist

This applies only to serial series obtained *after* this date whose
genotypes have not been observed by this project. Nothing in hand qualifies.

- **Endpoint.** Spearman correlation of Delta expected-unbuffered count
  (the v1.3 probabilistic quantity, continuous) against log2 MIC fold change
  across series. One test. The hard count becomes the labelled sensitivity:
  the reverse of the present arrangement, justified by the design arithmetic
  below and fixed here before any such data exists.
- **Direction.** Positive. Loss of the last wild-type copy should accompany
  a rise in MIC. A negative or null result is reported as measured.
- **Smallest effect of interest and n.** Powering on this cohort's observed
  0.596 would be planning on a winner's-curse estimate from the same data,
  so it is not used. The design target is **rho_min = 0.5, requiring n = 31
  series for 80% power** (two-sided, alpha = 0.05; 40 for 90%). For
  reference: rho_min 0.6 needs 21, 0.45 needs 39, 0.4 needs 50.
- **Stopping rule.** The test is run once, when the registered series are
  all called, never at interim n.
- **Inclusion.** Unchanged: the >=0.95 genome-coverage rule, the same panel,
  thresholds and censoring convention as v1.6 (a censored ">= X" endpoint
  MIC enters as X, which understates the rise and so biases toward the
  null).
- **What would falsify it.** A confidence interval excluding the positive
  direction at n >= 31, with the exposure demonstrably varying across series
  (median |Delta expected-unbuffered| above 1e-3, the floor that made the
  v1.7 tolerance endpoint uninterpretable), would be evidence against the
  buffering thesis rather than an underpowered null. Both conditions are
  required: the v1.7 lesson is that a signed result over an exposure pinned
  at its numerical floor means nothing.

## Cross-sectional replication ceiling, v1.10 — registered as NOT AVAILABLE

The v1.9 ceiling applies to the *serial* primary, which needs paired
isolates from one patient. The secondary endpoint that survives its
interval — unbuffered count against log2 fluconazole MIC, rho = 0.587,
95% CI 0.295 to 0.806 — is cross-sectional and needs only isolates with
variable MICs. That is a weaker requirement by design, so before
accepting the v1.9 ceiling as the end of the matter this amendment asks
whether an independent cross-sectional replication cohort exists in
public data.

It does not. `examples/cross_sectional_mic_sweep.py` reproduces the
search and `data/validation/cross_sectional_mic_sweep/verdict.md` records
a verdict for every candidate. Three findings, in order of how much they
constrain any future attempt:

1. **ENA carries no susceptibility field.** Of 196 returnable fields for
   `read_run`, none is an MIC, antifungal or susceptibility column;
   `host_phenotype` describes the host, not the isolate. MICs exist only
   inside publications, so there is no query that returns them and every
   candidate must be mined paper by paper.
2. **All 28 studies with 40 or more isolates fail**, on grounds recorded
   per study: 8 laboratory-evolved adaptor panels, 6 engineered strain
   sets, 2 unselected clinical surveys with no MIC spread, 2 with no
   per-isolate MIC, 1 reference strain, 1 with no susceptibility testing
   at all, 1 serial rather than cross-sectional, 1 genotype-only, 1 of
   within-host sibling colonies, 1 wrong species, 1 unpublished, 1 with
   no sample metadata, and 2 that remain unresolved on uninformative
   titles.
3. **Studies that do have MIC spread sequence almost nothing.** The one
   panel with tabulated per-isolate fluconazole MICs spanning 16 to
   >256 mg/L phenotyped 27 isolates and sequenced 7, and is selected on
   the outcome: every isolate is azole-resistant, so the susceptible half
   of the axis is absent.

The cause is biological, not archival, and this is the part worth
carrying forward. Fluconazole resistance is rare in unselected
*C. albicans*. A survey large enough to sequence widely therefore reports
~100% susceptibility and has no spread to correlate against — two
independent cohorts here, totalling 158 isolates, are 100% susceptible —
while a study built around resistant isolates is both small and
conditioned on the outcome. The two requirements, many sequenced isolates
and variable MICs, are anti-correlated in the public record.

**Registered consequence.** No cross-sectional replication is attempted,
and the cross-sectional endpoint keeps its existing status: a secondary,
in the BH family, not promoted. The hypothesis that a weaker design
requirement would be easier to satisfy is recorded as **wrong**: it is
weaker in design and harder in practice. Any future attempt needs
susceptibility testing commissioned alongside sequencing, not mined from
the archive, which puts it in the same prospective category as the v1.9
primary.

**Two unresolved candidates.** `PRJNA210804` (44) and `PRJNA635460` (44)
carry uninformative titles and were not resolved. They are recorded as
unresolved rather than ruled out. Neither could change the conclusion at
44 isolates each, but the honest count is 26 of 28 ruled out, not 28.

## Promoting Control 1 to a reported finding, v1.11 — POST HOC

Control 1 of the atlas negative-control protocol was registered to ask
whether recurrently polymorphic LOH windows are *more numerous* than each
run's overall LOH burden predicts — an upper-tail question. The answer is
the opposite and much stronger: 814 observed against a null mean of
1366.9, in the lower tail. LOH is far more spatially concentrated than
random placement within runs.

This amendment promotes that from a methods check to a reported result,
because the evidence behind it is the strongest in the project and
reporting it only as a control understates what was measured. The
promotion is registered as **post hoc**, and three things are recorded
plainly so the promotion cannot be read as a pre-registered confirmation:

1. **The direction was not predicted.** The registered question was
   upper-tail. The observation is lower-tail. Had the result matched the
   registered direction it would have been a confirmation; it did not, so
   it is a discovery.
2. **The two-sided p was adopted after seeing the pilot.** The 2026-12-14
   amendment to the protocol switched Control 1 from a one-sided upper
   tail to two-sided after the pilot returned 814 against 1367, on the
   stated ground that an upper-tail p of 1.0 would hide a strongly
   rejected null. That was disclosed at the time and remains disclosed;
   it is still a decision made with the direction known.
3. **It is not in the BH family and does not touch the primary.** The
   serial primary stays null and the cross-sectional secondary keeps its
   status. Promoting this changes no endpoint.

**Why it is nonetheless worth reporting.** The count survives six
distinct null models, each with 10,000 permutations: plain label
permutation (null mean 1366.9), covariate-matched on GC, gene density and
a unique-20-mer mappability proxy (1254.6), spatial block permutation at
block sizes 3, 5 and 10 (1225.4, 1222.4, 1209.8) and a circular shift
(1226.2). Every one gives p = 0.0002, the floor at this permutation
count, and the reason it is the floor is that **the observed 814 lies
below the minimum of all 10,000 permutations under every one of the six
nulls** — the lowest null minimum is 1161, still 347 above the
observation. The effect size is stable at 0.60 to 0.67 of expected across
all six, so the most conservative null, block size 10, which preserves
the most spatial autocorrelation, still leaves the observation at 67% of
expectation.

**What it does not establish.** Windows remain non-independent beyond one
block; the mappability covariate is a sequence proxy rather than true
aligner mappability; local coverage correlation is uncontrolled; and the
claim is about the sampled public cohort of 42 partition-A runs, not
about the species. Resistance-panel enrichment stays unsupported in every
run, so this is about the LOH landscape generally and says nothing about
resistance loci specifically. It is a description of where LOH falls, not
a mechanism for why.

## Repeat-aware null for the LOH concentration result, v1.12

**Why this control, and why it was named before it was run.** The v1.11
section reported LOH concentration against six nulls and stated, in the
manuscript and in the deviations record, that the unique-20-mer
mappability covariate correlates with repeat content, so matching on it
may partially condition on the very feature that causes the
concentration — and that a repeat-aware null was the right next control
and had not been run. That sentence fixed the control and its purpose in
advance of any result, which is the only sense in which this is
pre-registered: the data were already in hand, so it is a specified
control on existing data, not a prospective test.

**The covariate.** Not the k-mer proxy but the reference GFF's curated
repeat annotation: `repeat_region`, `long_terminal_repeat`,
`mobile_genetic_element` and `centromere`, merged per contig because the
Major Repeat Sequence is annotated as nested overlapping parts (the MRS
span plus its HOK, RPS, RB2 and Ca3 components) that would otherwise be
counted several times in an overlap fraction. This is the annotation
carrying the MRS that Todd et al. 2019 report as a recombination hotspot,
and the GFF's own notes describe it as one. 141 merged intervals,
233,845 bp, with 151 of the 1,432 universe windows overlapping a repeat.

**How far it is from the proxy, stated before the result is read.** If
the annotation and the k-mer proxy were interchangeable this control
would restate the covariate-matched null rather than add to it. They are
not: Spearman rho between distance-to-nearest-repeat and unique-20-mer
fraction is +0.299, about 9% of shared rank variance. Windows overlapping
a repeat average 0.8955 unique-20-mer fraction against 0.9845 outside, so
the proxy does carry repeat signal — the caution was correct — but it is
far from a substitute for the annotation.

**Two nulls, both at 10,000 permutations on the 42 partition-A runs.**
Labels are permuted within each run and within strata of: (a) the repeat
covariates alone, `repeat_bp_fraction` split at zero and
`repeat_distance_bp` in terciles (edges 16,234 and 54,039 bp); and (b)
those two added to the three original covariates, a five-way match. Per
the pre-specified direction of the v1.11 amendment the p is two-sided.

**Registered interpretation, written before the numbers were read.** If
the concentration were an artefact of the repeat landscape, matching on
the annotation should pull the null mean down toward the observed 814 and
raise observed/expected toward 1. If observed/expected stays near the
0.60-0.67 of the existing nulls, the repeat landscape does not explain
the concentration. A material attenuation was to be reported as such and
the finding's strength reduced accordingly.

**Result.** The concentration survives both, with no attenuation:

| null model | null mean | obs/exp | null min | p |
|---|---:|---:|---:|---:|
| annotated repeat overlap and distance | 1365.4 | 0.596 | 1332 | 0.0002 |
| five-way, + GC, gene density, mappability | 1226.0 | 0.664 | 1196 | 0.0002 |

Observed 814 again falls below the minimum of all 10,000 permutations
under both, by 518 and 382 windows. The five-way obs/exp of 0.664 sits
inside the 0.60-0.67 band of the pre-existing nulls and is
indistinguishable from the block permutations' 0.664-0.673, so
conditioning on the annotated repeat landscape changes the effect size
not at all.

**The matching is not degenerate, which the numbers have to show.** A
five-way tercile match could fragment strata until nothing can move,
which would force the null toward the observation and make a surviving
effect meaningless. It does not: 81 strata per run, median stratum size
15, and 99.995% of LOH labels still movable within their stratum. The
repeat-only match is coarse by construction (3 strata per run, median
size 476) and sits near the unconstrained label permutation, as expected.

**That the run matches the frozen one is checkable.** The four models
that do not depend on the new covariates reproduce the committed values
to every recorded decimal place — label permutation 1366.9478,
covariate-matched 1254.6359, block permutation 1222.3625, circular shift
1226.2150 — with observed 814, universe 1,432 windows and 42 runs.
Artifacts: `atlas_negative_controls_A10k_stratified_gc_matched_v3_repeat.{md,json}`.

**What it still does not establish.** Conditioning on annotated repeats is
not the same as conditioning on the mechanism: the annotation is of known
repeat families, so unannotated repeats, segmental duplications and
fine-scale aligner mappability remain uncontrolled, and a window near an
MRS is not thereby shown to have recombined through it. The control
removes the repeat landscape as a sufficient explanation of the
concentration; it does not establish what the explanation is. The result
remains post hoc and outside the BH family, as registered in v1.11.

## Cross-sectional replication, v1.13 — a cohort exists, in another species

**This corrects v1.10, which was right as stated and wrong as scoped.** v1.10
registered the cross-sectional endpoint as having no public replication. The
sweep behind it searched *C. albicans* only, took studies with >=40 isolates
only, and adjudicated from archive metadata and full texts rather than from
supplementary tables, which is where per-isolate MICs usually live. The
registered conclusion should have read "none in *C. albicans* at this size,
by these means". Widening the species finds a candidate, so the ceiling
recorded in v1.10 is not a property of the public record; it was a property
of our search.

**The candidate.** Keighley et al., J Fungi 2022;8:896
(doi:10.3390/jof8090896), BioProject PRJNA865384, 83 *C. tropicalis*
bloodstream isolates. Seven of the nine design requirements are met, two are
not, and which is which is checked rather than asserted by
`examples/cross_sectional_candidate_ctropicalis.py --check`.

Met, and verified against the ENA portal because the paper's own Data
Availability statement says data are available "by contacting the
corresponding author": all 83 runs carry public FASTQ, and 77 sample aliases
carry the paper's own isolate identifiers (`19-008-…`, `20-008-…`), which is
what makes its per-isolate MIC table joinable to the reads without the
authors' involvement.

Met, from the paper: per-isolate numeric MICs in Table S1; genuine MIC spread
(66 susceptible, 6 dose-dependent, 11 resistant, not the all-resistant panel
that sank every enriched *C. albicans* candidate); and a cross-sectional
design — "all study isolates were the 'first' isolate recovered from the
patient", which is exactly what the Ford serial cohort cannot supply.

Met, on species biology: *C. tropicalis* carries 2 to 6 heterozygous variants
per kb, comparable to *C. albicans* at 3.2 to 9.9 and about ten-fold above
*C. parapsilosis* at 0.16 to 0.95. This is why the similarly sized
*C. parapsilosis* cohorts found in the same search (PRJNA997443, 51 isolates
with 18 resistant; and a 43-isolate Kuwait collection) are **not** pursued:
they are diploid but nearly homozygous, so there is little heterozygosity to
lose and the buffered fraction has little variance to correlate with MIC.
Rejecting them is a judgement about statistical power, not about data
availability, and it is recorded here so it can be disputed.

**Blocking, and registered as blocking before any analysis is attempted.**

1. *No panel.* mycoamr ships panels for *C. albicans*, *C. auris*,
   *N. glabratus* and *A. fumigatus*. A *C. tropicalis* panel (ERG11, MMR1,
   TAC1, UPC2, ERG3, SNQ2, TPO3) must be built and validated first.
   Cross-species gene naming is precisely the defect class that produced the
   phase-grouping bug landed in 15b0879, so the panel needs the same
   name-resolution test before it is trusted.
2. *Sampling frame partly enriched.* The paper adds azole-resistant
   Singaporean isolates "to enable a larger number of azole-resistant
   isolates for genetic analysis" and its limitations concede a "potential
   selection bias". 50 of the 83 come from two national Australian surveys.

**Pre-specified analysis, registered now so it cannot be chosen after
seeing the result.** The primary analysis restricts to the 50 national-survey
isolates, which is an unselected frame and still larger than the 42-isolate
Ford cohort; the full 83 is a secondary, labelled as enrichment-affected. The
endpoint is the v1.10 cross-sectional one unchanged: the unbuffered
resistance-variant count against log2 fluconazole MIC, Spearman, with the
isolate-cluster bootstrap. A failure to replicate is a reportable result and
will be reported; this registration exists so that it is.

**Amendment, 2026-12-19, before any read was downloaded.** The primary frame
of "the 50" is not recoverable: Table S1, now extracted and committed as
`data/keighley2022_ctropicalis_mic.tsv`, names no survey, only a jurisdiction
and a year. The primary frame is therefore the 52 Australian isolates
isolated in 2001-2004 or 2014-2015, labelled a reconstruction wherever it is
reported. Registered here and reasoned through in
`data/validation/ANALYSIS_DEVIATIONS.md` (2026-12-19), which also records the
more serious thing the extraction revealed: 45 of those 52 sit at an MIC of
0.5 to 2 mg/L and only three are resistant, because the spread this cohort
was chosen for lives in the enriched isolates the primary analysis excludes.
The registered frames are unchanged; the limitation is now on record rather
than discovered after a null.

**What has not been done.** No read has been downloaded, no variant called
and no endpoint computed. This section registers a cohort and a plan, not a
finding, and no claim about replication may be cited from it.

## Cross-sectional replication, v1.14 — two defects in v1.13, repaired before the data

**Recorded 2026-12-19T18:27Z, while all seven calling batches were still
running and no file matching `data/validation/ctropicalis*` existed in the
working tree.** That timing is the point of this section: both decisions
below are free to make now and impossible to make credibly afterwards.
v1.13 is amended, not reinterpreted.

**Defect 1: the pre-specified primary named a set that does not exist.**
v1.13 registered "the 50 national-survey isolates", taking 50 from the
paper's prose. Table S1 does not record which isolates belonged to a
survey; it records a collection year. `survey_frame` is therefore a
*reconstruction*: Australian jurisdiction, and a year falling in the
Australian Candidaemia Study (2001-2004) or the 2014-2015 survey
(Chapman et al. 2017). That rule yields **52**, as 30 isolates from
2001-2004 and 22 from 2014-2015. The two isolates of difference cannot be
identified from Table S1, so the discrepancy is not resolvable and must not
be papered over by trimming to the paper's number.

The frame is therefore defined by the rule rather than by the count. The
primary is the **52 isolates the rule selects**, and the registration
records that the paper reports 50, that we cannot say which two differ, and
that this is an over-capture of at most two. Choosing the rule over the
count is what keeps the frame reproducible from the tracked manifest
(`data/keighley2022_ctropicalis_mic.tsv`, column `survey_frame`) by anyone
who never reads this plan.

A pre-specified sensitivity splits the frame by survey -- 2001-2004 (n=30)
against 2014-2015 (n=22) -- because the two differ by a decade in both
sampling and azole exposure, and a result that exists in only one of them
is a different claim from one that exists in both. It is registered as a
sensitivity, not a subgroup hunt: both halves are reported whatever they
show.

**Defect 2: no rule for censored MICs.** Two of the 83 isolates carry
fluconazole MICs recorded as above the tested range (`mic_is_censored` =
`above_range`); the remaining 81 are exact. v1.13 said nothing about them,
which left the handling to be chosen once the correlation was visible.

Registered now: censored values **take the highest ranks, tied among
themselves, and are retained**. This is the natural handling for a
rank-based statistic -- Spearman needs only the order, and ">256" is known
to exceed every uncensored value in the table, so its rank is known even
though its value is not. No imputation is performed and no numeric
substitution (256, 512, twice the maximum) is used anywhere, since each
would invent a value the assay did not measure and would matter to any
later parametric re-analysis.

A pre-specified sensitivity drops the two censored isolates entirely. If
the primary and that sensitivity disagree, both are reported and the
disagreement is the result.

**Nothing else in v1.13 changes.** The endpoint, the statistic, the
isolate-cluster bootstrap, the secondary on all 83, and the registration
that a failure to replicate is reportable all stand as written.

## LOH concentration in partition B, v1.15 — a confirmatory test, registered before it is run

**Registered 2026-12-20T17:06:38Z. No negative-control artifact for partition B exists in
the working tree at registration time, and none has ever been produced.**
The direction of this result is already known from partition A, so without
a registration written first there would be no way for a reader to tell a
confirmatory test from a second look. This section is committed before the
run.

**The question.** The concentration result -- 814 recurrently polymorphic
windows against a null mean of 1366.9478, a fold of 0.5955 over that mean,
lower-tail p = 9.999e-05 -- was computed on partition A alone (42 usable
runs). Partition B is 39 usable runs from the frozen A/B split
(`data/validation/atlas_partition_manifest.tsv`, selection seed 20261212)
and has never been used for this statistic. The question is whether the
under-dispersion reproduces in a sample the result was not found in.

**This is partition B's second use, and that is a cost.** B has already
answered one question: whether A's 814 candidate windows reappear in it,
which 590 of them do (replication fraction 0.7248157248157249,
`data/validation/atlas_holdout_ab.json`). That asked *which windows*. This
asks whether the *count* is itself depressed. They are different questions
on the same validation sample, and each further use erodes what makes B a
holdout. We record the cost rather than claim there is none. After this,
B has answered two questions and should answer no more.

**What will be run,** identical to the partition-A primary except for the
two input files:

    examples/atlas_negative_controls.py \
      --atlas data/atlas_merged/atlas_B.windows.tsv.gz \
      --qc data/atlas_merged/run_qc_B.tsv \
      --permutations 10000 --seed 20261214 \
      --stratify-coverage-quartiles --gc-matched

with `min_recurrent_runs 5`, `min_assessed_runs 3`, `min_loh_runs 2`,
`min_het_runs 2`, `block_size 5`, `kmer_size 20`, and the same reference
GFF and FASTA. The primary null is the repeat-aware, coverage-stratified,
GC-matched one of plan v1.12. The remaining nulls are reported as
sensitivities.

**The decision rule, fixed now.**

- *Confirmed*: B's observed polymorphic-window count falls below B's own
  null mean with lower-tail p < 0.05 under the primary null.
- *Contradicted*: the observed count is at or above B's null mean, or the
  lower-tail p is >= 0.05. This outcome is reportable and will be reported
  in the manuscript's Results, not relegated to a supplement.
- *Inconclusive*: fewer than 20 usable runs survive QC in B, or the window
  universe is under 500 windows, in which case the test is underpowered and
  no verdict is drawn. Both thresholds are set now, before the counts are
  known.

**Counts are not compared across partitions.** B has 39 usable runs against
A's 42, so its assessed-run totals, and therefore its polymorphic-window
count, are not on A's scale. 814 is not a number B is expected to
reproduce. The comparison is B's observation against B's own null: the fold
over null mean and the tail probability. A's fold of 0.5955 is reported
beside B's for description, and no test is performed on their agreement.

**No stopping rule and no second attempt.** The run happens once, at the
stated seed. If it fails to execute, the failure is recorded and the
parameters are not adjusted to make it run.

## A C. tropicalis LOH atlas, v1.16 — registered before any run is called

**Registered 2026-12-20T18:08:40Z.** No C. tropicalis atlas exists in the working tree and
none has ever been built. The architecture-to-resistance hypothesis this
atlas is meant to make testable already has a direction on record, so the
design and the decision rule are fixed here, before the first FASTQ is
fetched. Without that order a reader cannot distinguish this from choosing
an atlas that gives the wanted answer.

**Why it is needed.** The frozen atlas is C. albicans on the NC_0320xx
contigs of ASM18296v3. The Keighley cohort is C. tropicalis on the
NW_0030200xx contigs of ASM633v3. Window coordinates do not correspond
across assemblies, so the existing atlas cannot supply a predictor for that
cohort at all, and the test is currently unrunnable for that reason as much
as for the single-window degeneracy recorded in the deviations file.

**Independence by construction.** ENA holds 1,060 paired Illumina WGS runs
for taxon 5482. Excluding the 83 cohort accessions and rows without FASTQ
leaves 977; requiring at least 20x nominal depth
(base_count / 14.6 Mb) leaves 957 across 40 studies. The cohort
occupies exactly one study, PRJNA865384, and no eligible study overlaps it.
That study is excluded in full, so no atlas run shares a study with any
cohort isolate, which is a stronger guarantee than the A/B split of the
C. albicans atlas gave.

**Selection, deterministic and seedless.** One run per eligible study --
the design the C. albicans atlas used, which avoids counting one study's
population structure many times. Within a study the run with the greatest
base_count is taken, ties broken by ascending accession. No random
seed is involved, so the manifest is a pure function of the ENA snapshot,
which is itself frozen as a tracked file alongside it. The expected size is
40 runs; a study whose chosen run fails to fetch or fails QC is not
replaced by a second run from that study, since that would reintroduce the
dependence the rule exists to avoid.

**Processing identical to the C. albicans atlas**, so that the two are
comparable: bwa-mem2 to ASM633v3 from the NCBI FTP path already used by
the cohort kernels, bcftools calling, 10 kb windows, and the same QC
thresholds -- run coverage fraction 0.9, assessable coverage fraction 0.8,
minimum assessed runs 3, minimum LOH observations 2, minimum heterozygous
observations 2.

**What this atlas is and is not for.** It exists to supply a per-window
cross-run LOH frequency for the architecture test. It is **not** registered
as a replication of the LOH concentration result: at roughly 40 runs
against 42 and 39 it would be a third sample of a statistic that has
already been confirmed once, and the concentration statistic is not
computed on it under this plan. If that is ever wanted it needs its own
registration.

**The architecture test on it, registered now.** Primary: every resistance
locus observation in the Keighley cohort whose position is covered
contributes the atlas LOH frequency of the window it falls in, and whether
that locus sits in an LOH tract in that isolate. The statistic is the
difference in mean atlas frequency between loci found in LOH and loci not,
with an isolate-cluster bootstrap interval.

- *Supported*: the difference is positive and its 95% interval excludes
  zero.
- *Not supported*: the interval includes zero. Reported either way, in
  Results.
- *Not evaluable*: the cohort's covered resistance loci fall in fewer than
  three distinct atlas windows, or fewer than 10 locus observations survive
  coverage filtering. Both thresholds are set now. This is the outcome the
  C. albicans attempt met, at one window, and it must be declared rather
  than reported as a null.

A secondary, pre-specified: one locus observation per patient over seeded
draws, as for Prediction 3. No stopping rule; the test is run once when the
atlas is complete.

**Result, 2026-12-23 — NOT EVALUABLE, declared.** Run once on the completed
atlas (34 runs across 34 distinct studies, cohort overlap empty). The
cohort's covered resistance loci fall in **1 distinct atlas window** against
the floor of 3, from 10 locus observations at 2 distinct positions across 10
of 83 isolates. The primary difference of 0.0, with identical means of 0.0294
in and out of LOH, is the degenerate value a comparison returns when both
arms are one window; it is not a null and is not quoted as one. This is the
same outcome the *C. albicans* attempt met, which is why v1.16 fixed the
declaration rule in advance. The cause is the cohort, not the atlas: 83
isolates carry resistance loci at two positions. The architecture question is
**undecided on two cohorts**, and no claim either way is made. Full
accounting: `data/validation/ctropicalis_architecture_v1_16_verdict.md`.

## C. tropicalis atlas eligibility, v1.17 — floor corrected before any fetch

**Recorded 2026-12-20T18:11:17Z. Still no FASTQ fetched and no atlas artifact in the
working tree.** v1.16 was written an hour earlier in this session and set
the depth floor at 20x without checking it against the subsampling the
pipeline performs. The two disagree.

Every atlas kernel subsamples to a uniform ceiling of 3,000,000 read pairs,
which exists so that heterozygous-site density -- the quantity a
polymorphic window is defined from -- does not track sequencing effort. At
about 150 bp paired that ceiling needs roughly 900 Mb of bases, or about
62x over 14.6 Mb. A run admitted at 20x cannot reach the ceiling, so it is
not subsampled, so it enters the atlas at whatever depth it has while every
other run enters at the same one. That is precisely the confound the
ceiling removes, reintroduced by the eligibility rule beneath it.

The floor is therefore raised to 900 Mb of bases, stated in bases rather
than fold-coverage because that is the quantity the ceiling is defined in
and converting through an assumed read length is what produced the mismatch.

Effect, computed before any fetch: one study, PRJNA1168696, has no run that
reaches the floor and drops out in full; its selected run was the only one
below it, at 21.3x against a median of 164x. The manifest becomes 39 runs
across 39 studies, against 40 and 40. Every remaining run subsamples to
exactly 3,000,000 pairs, so depth is uniform across the atlas by
construction rather than by later stratification.

This is a change of threshold, not a backfill: the one-run-per-study rule
is re-applied under the corrected floor, and no study contributes a second
run. PRJNA1168696 is dropped rather than admitted shallow, because an atlas
of 39 uniform runs is worth more than one of 40 where one run's window
polymorphism is partly a statement about its coverage.

Nothing else in v1.16 changes: the exclusions, the one-run-per-study rule,
the tie-break, the absence of a seed, the processing parameters, and the
registered three-way decision rule for the architecture test all stand.

## P(no wild-type copy) predicts MIC, v1.18 — registered before the head-to-head is run

**The question.** Does this library's distinctive output — the per-variant
joint probability `P(no wild-type copy)`, summed over matched resistance
calls (`expected_unbuffered`) — predict log2 MIC better than the genotype
representations other tools emit? Calibration of that quantity on synthetic
truth (ECE 0.0013 at depth 60; beta-binomial held-out log-loss 0.0156 against
0.0664 for the binomial) is a technical virtue; this test asks whether it is
also a clinical one. It is independent of the v1.16 architecture test, which
is registered and running and is not touched by anything here.

**What was already known when this was registered (stated, not hidden).**
This is not a blind registration. The cross-sectional endpoint on the Ford
cohort (unbuffered hard count against log2 endpoint MIC, rho = 0.418 in the
combined report's sensitivity block) and the calibration figures above were
known before this section was written, and they motivated it. What has *not*
been computed is the registered head-to-head below: no model in this section
has been fitted to any cohort's MICs, and no predictor defined here has been
compared against any other on held-out or in-sample fit. Freezing the
predictors, models and decision rule now is what separates the comparison
from a search over whichever representation happens to win.

**Cohorts (in order).**

1. *C. tropicalis* (Keighley et al. 2022, PRJNA865384): the 52-isolate
   national-survey frame primary of v1.14, with all 83 as the labelled
   enrichment-affected secondary (v1.14). Censored MICs (`above_range`, at
   the assay ceiling) enter the primary at their stated ceiling value — the
   highest tied rank on the log2 scale, per v1.14 — with a sensitivity that
   excludes them.
2. *C. albicans* matched-substitution cohort (`data/matched_substitution_cohort.tsv`,
   v1.5's cohort): secondary, run only if its per-isolate MIC is a single
   numeric fluconazole value; otherwise declared not evaluable for the
   drug in question rather than averaged over summaries.

**Predictors (per isolate, computed from matched calls without MIC).**

- (i) `p_no_wt`: sum of `P(no wild-type copy)` over matched resistance calls
  (`IsolateMetrics.expected_unbuffered`); isolates whose buffering was not
  assessed for every matched call are excluded, never imputed.
- (ii) `binary`: count of matched resistance variants present, zygosity-blind
  — the resistant/susceptible genotype call a presence-based tool emits.
- (iii) `af_sum`: sum of measured allele fractions over matched calls
  carrying a measured fraction; calls without one contribute nothing and are
  counted and reported.

The hard `unbuffered` count (hom-alt or LOH calls) is reported descriptively
beside all three; it is not a primary comparator, because it is a
thresholded version of (i) rather than an independent representation.

**Registered comparison.** For each cohort, nested OLS on log2 MIC:
reduced `~ binary`, full `~ binary + p_no_wt`. Primary evidence is the
increment: (a) Freedman-Lane permutation p for the `p_no_wt` coefficient
(10,000 permutations, seed 20261220), (b) isolate-bootstrap 95% CI for that
coefficient (10,000 resamples over isolates; one isolate per patient in the
Keighley frame, so isolate resampling is patient resampling), (c) delta-AIC
(full minus reduced), and (d) leave-one-isolate-out CV RMSE of both models.
The (iii) comparison (`~ af_sum` reduced, `~ af_sum + p_no_wt` full, same
inference) is secondary. Spearman rho of each predictor against log2 MIC is
reported for continuity with v1.13/v1.14 and decides nothing.

**Decision rule, fixed now.**

- *Positive:* Freedman-Lane p < 0.05, bootstrap CI for the `p_no_wt`
  coefficient excludes zero, and delta-AIC < -2, in the primary frame.
  Holm-adjusted across the two cohorts' primary comparisons.
- *Null branch, registered in advance:* if the increment is not positive by
  that rule, the manuscript reports that `P(no wild-type copy)` did not beat
  a binary genotype call on these cohorts — a publishable negative meaning
  ploidy-awareness at this depth and panel size is not worth its complexity
  for MIC prediction, whatever its calibration virtues.
- *Not evaluable:* fewer than 10 isolates with MIC and all three predictors,
  or a constant predictor, in which case no model is fitted and the reason
  is reported. The *C. tropicalis* VCFs are not yet integrated in this
  working tree (see `examples/atlas_provenance.py` gaps); if they have not
  landed, cohort 1 is not evaluable and this test waits rather than
  substituting another cohort after the fact.

**Freeze.** This section and `examples/p_no_wt_predicts_mic.py` are committed
before the script is run on real cohort tables; the script records this
plan's SHA-256 in its output, as the cohort report does. Synthetic-data
smoke tests of the script are not the analysis and may run at any time.
Nothing here changes any endpoint, threshold or family in v1.0-v1.17; this
is a new family of two primary comparisons (one per cohort), Holm-corrected
within it.

## Call-level Bridge B, v1.19 — registered for the unrun primary

**The question.** v1.18 tests P(no wild-type copy) as a per-isolate sum. On
the C. albicans matched-substitution cohort (v1.18's secondary) that sum was
nearly redundant with the binary count -- Spearman 0.83, 92% of isolates
within 0.05 -- because when every call is homozygous P(no WT) is the count.
The increment is identified at the level of individual calls, where a
heterozygous call's P(no WT) sits below 1. This section asks, per call,
whether P(no WT) explains MIC beyond the hard genotype call.

**What was known when this was registered (stated, not hidden).** The
C. albicans v1.18 secondary result above, and the structural reason for it.
**No C. tropicalis VCF exists** in the working tree at registration, so the
cohort this section applies to is unrun.

**Cohort.** C. tropicalis cohort 1 only, reconstructed national-survey frame
primary (v1.14), isolates carrying a fluconazole MIC and assessable
buffering, as in v1.18. Censored MICs at their ceiling value; the
`--exclude-censored` sensitivity applies. The C. albicans cohort is not
analysed here: its v1.18 result is known, and re-testing it under a new
design after seeing it would be post hoc.

**Unit and model.** One row per matched resistance call with an assessed
P(no WT); the isolate's log2 MIC is the outcome, repeated across its calls,
with inference clustered by isolate (one isolate per patient in this frame).

- reduced: `log2_mic ~ 1 + hard_het` (hard_het = the call's zygosity is
  heterozygous, i.e. the binary genotype call says a wild-type copy remains)
- full: `log2_mic ~ 1 + hard_het + p_no_wt_call`

**Inference.** CR1 cluster-robust standard errors by isolate; Freedman-Lane
permutation (10,000, seed 20261221) that sign-flips reduced-model residuals
at the isolate level; isolate bootstrap (10,000) for the increment
coefficient's 95% CI; delta-AIC from the unclustered fits, reported with the
caveat that AIC ignores clustering. The sign-flip, not within-isolate
residual permutation, because MIC is constant within an isolate: permuting
residuals inside one preserves every cluster's residual total, so the
between-isolate increment is invisible to it (synthetic tests caught this:
a real effect returned p = 0.79 under within-isolate permutation). Sign
flipping whole clusters is valid under symmetry and copes with unequal
cluster sizes.

**Secondary (descriptive, not in the decision rule).** AUC for fluconazole
resistance (log2 MIC >= 3, i.e. >= 8 mg/L) against three isolate-level
scores -- sum of P(no WT), matched count, sum of measured AF -- with a
paired isolate bootstrap for AUC(P-sum) - AUC(count).

**Decision rule, fixed now.**

- *Positive:* Freedman-Lane p < 0.05, bootstrap CI for the increment
  excludes zero, and delta-AIC < -2.
- *Null branch, registered in advance:* report that P(no WT) does not
  explain MIC beyond the hard genotype call at the call level either.
- *Not evaluable:* fewer than 10 isolates; fewer than 3 heterozygous calls
  with P(no WT) < 0.95 (without them the increment is not identified); or
  Spearman(hard_het, p) > 0.95 (predictors collinear). The collinearity
  figure is reported either way, because it is the quantity that made
  v1.18's secondary null uninformative rather than negative.

Nothing here changes v1.18: its isolate-level test, cohorts and Holm family
stand as registered. v1.19 is a single cohort, so no multiplicity
correction is applied to its primary; the secondary is descriptive.

## Design sensitivity for the architecture test, v1.20 — registered before its result exists

**Registered 2026-12-20T23:47:40Z, before the data.** The C. tropicalis atlas is still
calling (one of four kernels landed, one errored and is re-queued) and none
of the cohort's VCFs exist, so no architecture-test result is on disk and
none can be. This section is registered now for one reason: every power
analysis in this paper so far has been post hoc, written after a null and
carrying that caveat. This one is not, and will not be.

**Why it is registered rather than computed.** The numeric answer depends on
the realised design -- how many covered resistance loci the cohort yields,
how many distinct atlas windows they fall in, and the spread of window
frequencies across them. None of that is knowable before the calls. What is
fixable in advance, and is fixed here, is the method, the target, and the
obligation to report the number whichever way the test falls.

**The quantity.** The v1.16 primary is the difference in mean atlas LOH
frequency between resistance loci found in an LOH tract and those not, with
an isolate-cluster bootstrap 95% interval. Power is therefore the
probability that interval excludes zero.

**Method, identical in form to the three sensitivity analyses already in the
repository** (`cohort_power_sensitivity.py`,
`p_no_wt_power_sensitivity.py`, `prediction3_power_sensitivity.py`):
hold the realised design fixed -- the
same loci, the same window frequencies, the same isolate clustering -- and
simulate only the outcome, assigning each locus to LOH with a probability
that rises with its window frequency under a known true effect. Run the
registered bootstrap unchanged. Count the fraction of simulations whose
interval excludes zero. Sweep the true effect; report the value reaching 80%
power at the registered alpha.

Holding the real design is the point, exactly as it was for v1.18: there the
sensitivity showed the obstacle was collinearity between the predictors
rather than sample size, which no assumed design would have revealed.

**Pre-specified reporting, and this is the part that binds.**

- The sensitivity is computed and reported **in the same commit as the
  architecture-test result**, not afterwards, whether the result is
  supported, unsupported or not evaluable.
- If the primary is **unsupported**, the minimum detectable difference is
  reported beside it in the Results, and the interval is not described as
  evidence of no architectural effect unless the observed difference lies
  above that threshold.
- If the primary is **supported**, the power at the observed effect is
  reported too, so a reader can see whether it was an adequately powered
  detection -- as was done for Prediction 3's full cohort, which turned out
  to carry 89.5% power at its observed ratio.
- If the test is **not evaluable** under v1.16's three-way rule (fewer than
  three distinct windows, or fewer than ten covered locus observations), no
  sensitivity is computed, because there is no design to be sensitive about.
  The not-evaluable declaration stands alone and is not supplemented with a
  power number that would imply a test occurred.

**Calibration check, required before the number is quoted.** At a true effect
of zero the simulated interval must exclude zero no more than the nominal
rate, within simulation error. If it does not, the sensitivity is not
reported and the discrepancy is recorded here instead. The three existing
sensitivities each passed this check (0.045, 0.045, and 0.033--0.035 against
nominal 0.05) and it is cheap enough that there is no excuse for skipping it.

**No stopping rule.** The sensitivity is computed once, on the realised
design, when the architecture test is run.

## Telomere-proximal LOH in C. tropicalis, v1.21 — registered before its result exists

**Registered 2026-12-21T21:00:30Z, before the data.** The C. tropicalis atlas is still
calling and no subtelomere statistic has been computed on any of its windows.

**What motivated it, and what is post hoc about it.** The C. albicans feature analysis
(`data/validation/atlas_feature_coincidence.md`) found LOH depleted from every annotated
repeat class and from the MRS recombination hotspot, and elevated in the subtelomeric
50 kb (22.1% against 9.9%, positive in all 42 isolates). That observation is post hoc,
significant under two of three nulls, and has no independent replication: partition B
has answered its registered questions and is spent. This is a directional prediction in a
different species, registered in advance, so a positive result here is confirmation
rather than a second description.

**The reference problem, resolved before registration.** ASM633v3 (MYA-3404) has 24
supercontigs with no chromosome assignment (`chromosome=Unknown` in its GFF) and no
detectable terminal tandem repeat, so a scaffold end is not evidence of a telomere. Ends
are classified by exact-anchor mapping to the chromosome-level C. tropicalis assembly
GCA_049862575.1 (strain 37, seven chromosomes),
`examples/classify_ctropicalis_ends.py`, artifact
`data/validation/ctropicalis_scaffold_ends.{tsv,json}`. An end is *terminal* when its
mapped position is within 100 kb of a chromosome end, *interior* otherwise, and
*unmapped* when no unique anchor is found. The classification is fixed before any LOH
quantity is read: 8 terminal, 15 interior and 25 unmapped ends (the terminal
ends are NW_003020038.1:left, 055.1:left, 056.1:right, 057.1:left, 061.1:left,
039.1:left and both ends of 041.1).

**The prediction.** Over the merged 39-run C. tropicalis atlas, windows in the terminal
50 kb of *terminal* ends will carry a higher assessed-weighted LOH rate than windows
outside them (positive `loh_burden` in `examples/atlas_feature_coincidence.py`), and the
LOH rate will decline with distance from the mapped chromosome terminus. The first is the
primary; the second is descriptive.

**The test, and the decision rule.**

- The class is the terminal 50 kb of the 8 terminal ends only. Interior and unmapped ends
  are excluded, not merged, because their ends are assembly breaks.
- Primary statistic: `loh_burden` (rate inside minus rate outside). Primary null: the
  within-contig rotation. Holm correction across the classes in that run, as the script
  does.
- **Confirmed**: burden > 0 and primary Holm p < 0.05.
- **Consistent but not confirmed**: burden > 0 and both matched-null Holm p < 0.05 while
  the primary does not reach it --- the pattern the C. albicans observation itself shows.
  Reported with exactly that label.
- **Contradicted**: burden <= 0. Reported in Results, not relegated to a supplement.
- **Not evaluable**: fewer than 25 windows in the class with at least 10 assessed runs, or
  fewer than 20 usable runs after QC. No verdict is drawn, and the thresholds are set now.

**What it cannot establish.** It is a different species on a different assembly; a
positive result localises LOH to telomere-proximal regions in one more genome and does
not identify a mechanism. A negative result counts against a general telomere-proximal
mechanism rather than against the C. albicans observation, which stands on its own data.
The scaffold-end classification depends on strain 37 as a mapping reference and on the
100-kb flank; both are fixed here and are not tuned after the result.

**Result, 2026-12-23 — NOT CONFIRMED.** Single attempt on the frozen cohort
(39 runs with QC, 34 usable). LOH rate inside the terminal 50 kb 7.42%
against 2.98% outside, `loh_burden` +0.04443, 1.895x the rotation-null mean,
positive in 25 of 34 isolates. Primary rotation null p = 0.2908, Holm 1.0;
matched mappability/GC null p = 0.4462, Holm 1.0. The thresholds for *not
evaluable* were cleared (42 of 42 class windows at >= 10 assessed runs, 34
usable runs >= 20), so a verdict is owed.

**The rule as drafted does not cover this outcome, and that is a defect in
the registration, not in the data.** *Confirmed* needed the primary Holm
below 0.05; *consistent but not confirmed* needed both matched nulls below
0.05; *contradicted* needed a non-positive burden. A positive burden reaching
no threshold satisfies none of them. Recorded as **not confirmed** — the
direction replicated, the registered test did not — rather than resolved by
taking whichever neighbouring label reads more favourably. The cause is
power: 42 windows of 1,465, a null spanning -0.0124 to +0.0863 against an
observed +0.0444. **No cross-species confirmation may be claimed on this
evidence**, and the *C. albicans* subtelomeric result is untouched by it.
Full accounting: `data/validation/ctropicalis_telomere_v1_21_verdict.md`.

## Dominance class and zygosity, v1.22 — registered before any new isolate is fetched

### Why this is being registered now

An exploratory measurement over 81 *C. albicans* isolates
(`data/validation/zygosity_of_resistance_calls.md`) found that resistance-gene
calls are heterozygous 64.5% of the time (95% CI 60.3-68.6, the 55-isolate set
excluding the one constructed cohort), and that per-gene fractions span 22.5%
to 91.7%. A mechanistic reading was proposed: resistance that requires loss of
the wild-type copy should drive its locus toward homozygosity, while resistance
that one altered copy already confers should leave the locus at baseline.

**That reading is not supported by the exploratory data, and this section
records that before proposing to test it.** Grouping the 12 genes with at least
30 calls by published mechanism gives:

| class | genes | mean het | sd | range |
|---|---|---|---|---|
| loss-of-function / target | FCY1, ERG3, ERG11, ERG251 | 46.1% | 20.9% | 24.2-65.9% |
| gain-of-function regulator | TAC1, MRR1, UPC2, CAP1, MRR2 | 70.3% | 18.2% | 49.6-91.7% |
| efflux effector | CDR1, CDR2, MDR1, PDR16 | 73.3% | 9.7% | 63.0-85.5% |

One-way comparison across classes: **F(2,9) = 2.70, p = 0.1206**. The direction
is as predicted but the classes do not explain the variation: within-class
spread is comparable to between-class spread, and there are direct
counterexamples. MRR1 (49.6%) and TAC1 (59.9%) are gain-of-function regulators
sitting as low as ERG11 (48.1%). FUR1, a loss-of-function locus, sits at 83.3%
on 6 calls.

So the CDR1-versus-ERG11 contrast reported as exploratory in the manuscript is
**two genes at opposite ends of a continuum that does not sort by mechanism**,
not evidence of a general rule. It must not be written up as one.

### The registered hypothesis

**H1.** Mean heterozygosity of resistance-gene calls is lower for
loss-of-function and target-site loci than for gain-of-function regulator and
efflux-effector loci.

**Direction is pre-specified** (LOF/target lower). A difference in the opposite
direction is a failure of H1, not a finding to be re-described.

### Gene classification, fixed before any new data

Assigned from published mechanism only. **It is not permitted to move a gene
between classes after seeing new data.** Genes outside this list are not
tested.

- **loss-of-function / target-site** (a surviving wild-type copy remains
  drug-susceptible or continues to activate the prodrug): FCY1, FUR1, FCY2,
  ERG3, ERG11, ERG251
- **gain-of-function regulator** (one hyperactive allele upregulates efflux or
  ergosterol synthesis): TAC1, MRR1, MRR2, UPC2, CAP1
- **efflux effector** (resistance arises from overexpression driven by the
  regulators above, so coding variants here are largely passengers): CDR1,
  CDR2, MDR1, PDR16

### Test

Gene-level mean heterozygosity, one gene one observation, genes with at least
30 calls in the new isolates. Kruskal-Wallis across the three classes, followed
by a pre-specified one-sided Mann-Whitney of LOF/target against the other two
classes pooled. Alpha 0.05. No other contrast is registered.

Isolate-level clustering is handled by computing each gene's fraction within
each isolate and averaging across isolates before the gene enters the test.

### Confounder that must be reported either way

Heterozygosity at a locus under no selection reflects the genome's baseline,
and *C. albicans* carries 3.2-9.9 heterozygous SNVs per kilobase. A class
difference is therefore equally consistent with "LOF/target loci are under
selection for LOH" and with "efflux-effector variants are passengers". **This
design cannot separate those two explanations** and the write-up must say so.
Distinguishing them needs phenotype data the public record does not provide
(`notes/phenotyped-cohort-search.md`).

### Data

*C. albicans* isolates from ENA that are **not** among the 81 already
annotated. The existing 81 accessions are listed in
`data/validation/zygosity_of_resistance_calls.json` and are excluded by
accession. Target 150 isolates; the test is run once, when calling completes,
whatever the count reached, and the count reached is reported.

### What would falsify H1

- Kruskal-Wallis p >= 0.05, or
- the one-sided Mann-Whitney not significant at 0.05, or
- LOF/target mean heterozygosity at or above the pooled comparison classes.

Any of these is recorded as a null for v1.22 in the Deviations section and the
manuscript reports it as such. **The exploratory 81-isolate prevalence figure
does not depend on this test and stands either way.**

## Deviations

**2026-12-15, AFTER the atlas results existed — mappability withholding.**
The merged atlas counted a window as LOH in a run whenever that run carried
no heterozygous call there. In a repeat array reads are not uniquely
placeable, so no run carries a heterozygous call and the window scores a near
100% LOH rate while measuring nothing. All 11 recurrent windows at >= 70%
LOH, and both at >= 90%, sat on NC_032096.1 between 1.90 and 2.23 Mb, the
ChrR rDNA arm. The >= 90% genome-coverage rule cannot exclude them: reads
pile up in a repeat array, so depth is adequate while mappability is not.

The merge now withholds a window whose heterozygosity is depleted *even in
the runs that retained some*, at < 0.5 het/kb among those runs. The threshold
is empirical and was chosen after seeing which windows it excludes, so it is
a post-hoc QC cut, not pre-registered. Its basis: across the 1,432 recurrent
windows, all 11 at >= 70% LOH have at most 0.174 het/kb among het-retaining
runs while every other window has a median of 5.55 and a 5th percentile of
2.19 — a ~12x gap, with the cut ~3x above the artefacts and ~4x below that
percentile.

A first attempt required a floor on the *number* of heterozygous runs and
withheld nothing: these windows have 5 to 24 heterozygous runs each. Density,
not count, is the discriminator; the failed rule is recorded here because it
is the natural first guess.

Effect on the atlas: 27 of 1,432 windows withheld, every one on NC_032096.1.
Windows at >= 70% LOH go from 11 to 0 and the highest retained rate is 65%.
**All 21 panel-gene windows are retained**, so nothing bearing on the
resistance-locus prediction is lost. Withheld windows are written to
`atlas_mappability_suspect_windows.tsv` and listed in the summary rather than
dropped. Prediction 3, the resistance-locus enrichment, is unaffected: it
tests panel loci against the genome background, and no panel window moved.



- **2026-12-10, before results.** The first draft said BH would be applied
  across the 10 series. That is not computable: each series contributes one
  baseline-endpoint pair and has no within-series p-value. BH is applied
  across the four secondary endpoints instead; the primary is reported with
  its permutation p and bootstrap CI. This was corrected before any cohort
  VCF existed.

- **2026-12-10, before results.** The report also renders a coverage-aware
  HMM LOH sensitivity (`mycoamr.zygosity.hmm`) beside the primary counting
  scan, labelled not pre-registered. It is descriptive context only: no
  registered endpoint, exclusion, test or correction is changed, and no
  hypothesis test is run on the HMM values. Rationale: the counting scan
  cannot tell a sequenced zero-variant window from an unsequenced one, and
  reporting both makes that limitation visible instead of hidden.

- **2026-12-14, before probabilistic values were computed.** Added the
  v1.2 probabilistic-buffering sensitivity: per-variant P(no wild-type
  copy) summed per isolate, correlated with MIC fold change in the
  sensitivity block only. Primary endpoint, BH family and thresholds
  unchanged.

- **2026-12-11, before fixed-pipeline results.** Added the v1.1 prediction-3
  extension: a within-genome, chromosome-matched test of LOH enrichment at
  resistance loci, with its own one-sided permutation p and no change to the
  primary, secondary, BH family, coverage rule or thresholds. The four fixed
  batch kernels were still running; the superseded repair VCFs were not used
  for this endpoint.

- **2026-12-15, after the primary result was seen.** Added a post hoc
  supplementary directional summary of the primary endpoint: the
  bootstrap proportion `P*(rho* > 0)` over valid resamples (same seed
  and resample count as the primary 95% bootstrap CI), reported with
  its below/zero counts in `supplementary_directional` and, beside the
  existing 80%-power MDE framing (mean sample rho ≈ 0.75 at n = 10;
  `examples/cohort_directional_evidence.py`,
  `data/validation/cohort_directional_evidence.md`), in the validation
  outputs. It is descriptive only: it is not a posterior probability
  that rho is positive, `1 - P*(rho* > 0)` is not a one-sided p-value,
  and the pre-registered two-sided permutation test, endpoint, BH
  family and thresholds are unchanged. It exists so the direction of
  the estimate can be reported without re-signing the primary test
  after seeing its sign. Strengthened the same day, still descriptive
  only: a BCa 95% interval beside the primary percentile CI (same
  resamples), a refined 100,000-resample directional run beside the
  primary-aligned 10,000-resample one, and leave-one-series-out
  stability (rho and the bootstrap proportion with each series dropped
  in turn). These resummarise the same ten series — robustness to
  resampling or deletion, not independent replication, and still no
  one-sided test.

- **2026-12-15, after the primary result was known.** Added the post hoc
  all-timepoints sensitivity above: Δunbuffered vs Δlog2 MIC over every
  consecutive pair in MIC-rank order, with patient-cluster bootstrap and
  within-patient permutation inference, reported beside the primary and
  outside the BH family. Rationale: the baseline→endpoint primary discards
  intermediate isolates (17 of the 37 MIC isolates in Ford are neither
  baseline nor endpoint), and the interval-level coincidence is the
  quantity the buffering thesis actually predicts. No registered endpoint,
  exclusion or threshold changed. As part of the same addition, the
  mixed-model rows are now built from every isolate with a numeric MIC and
  a VCF rather than only series patients; in the Ford cohort this is the
  same 37 isolates in 10 patients (the one singleton isolate has no MIC).

- **2026-12-15, after the v1.2 values were known.** Added the v1.3
  measured het-step trans prior above: the flat 0.5 unresolved-trans
  term of the v1.2 sensitivity is replaced by the read-backed
  block-switch model (q = 0.0271 per het-site step, same-gene fit over
  46,641 resolved pairs), counted from each isolate's own het sites,
  with flat 0.5 recovered via `trans_q=None` or absent het positions.
  The measurement uses no MIC/outcome data. Primary endpoint, BH
  family, coverage rule and thresholds unchanged; the hard-count
  primary is untouched and v1.3 remains a labelled sensitivity (the
  v1.2 flat values remain on record in git history and in the
  calibration sensitivity bounds).

- **2026-12-15, AFTER the cohort results existed.** Added the
  variant-burden confounder sensitivity: the endpoint unbuffered count
  against log2 endpoint MIC, holding the matched resistance-variant count
  fixed (`mycoamr.cohort.stats.partial_spearman`, Freedman-Lane
  permutation). Unlike the deviations above, this one was **not** made
  before the results were known, and that is stated here rather than
  implied by the version number.

  Reason: the pre-registered secondary endpoint correlates the unbuffered
  count with the MIC, and unbuffered variants are a strict subset of
  matched ones. The reading that this merely detects isolates carrying
  more resistance variants, with zygosity contributing nothing, is not
  addressed anywhere in the pre-registered analysis, and it is the first
  objection the design invites. Leaving it untested would have left the
  package's central claim resting on an endpoint with an unexamined
  alternative explanation.

  It is a sensitivity only. It is not in the BH family, it does not change
  the primary endpoint, the four secondary endpoints, the coverage rule or
  any threshold, and it cannot rescue the null primary. Because it was
  added with the results in hand, it is evidence about an objection rather
  than a pre-registered test, and the manuscript must report it as such.

- **2026-12-20, after all results existed — Prediction 3 primary NOT
  re-designated.** Considered promoting the clustering-aware estimate
  (mixed model / one-per-patient reduction) to primary for Prediction 3.
  Declined: the pooled permutation test is the registered v1.1 primary,
  and re-designating after seeing both estimates would spend the
  protection pre-registration provides. The pooled result stands as
  primary with the one-per-patient fragility reported beside it. Same
  date, sensitivities added beside (not inside) registered tests:
  design-sensitivity MDEs for both longitudinal nulls (n = 10: critical
  |rho| 0.645, 80% power at mean rho ~0.75; n = 12 combined: critical
  0.585, 80% at ~0.70; `data/validation/cohort_power_sensitivity*.md`),
  and window-size sensitivity of the concentration statistic at 20/50 kb
  by exact re-binning of the committed 10 kb tables (folds 0.482/0.580
  against 0.595; 5 kb not evaluable from committed tables;
  `data/validation/window_sensitivity/`). Neither changes any primary,
  family or threshold above.

**2026-12-24, AFTER the architecture result existed — positional control on
the panel null.** The atlas reports no LOH enrichment at the curated panel
(rate 0.124 against 0.106; observed rate delta 0.018 against a null delta of
0.022) and, separately, that LOH burden is elevated in the terminal 50 kb and
depleted at centromeres. Together those invite the reading that the panel null
is positional — that the panel's genes sit in the LOH-cold interior and so
could not show enrichment wherever the biology stood. That reading was tested
and does not hold. Of the 12 panel genes carrying a usable `Name=`/`gene=`
attribute in `data/reference/calb.gff`, none lies within 100 kb of a telomere,
but the panel's median distance to the nearest telomere is 466 kb against a
genome-wide median of 446 kb across 6,245 genes on the eight assembled
chromosomes; in 20,000 draws of 12 genes a random panel is at least this
interior 45% of the time, and zero within the elevated band is itself
unremarkable (1.6 expected, p = 0.18). Artifact
`data/validation/panel_gene_position.json`, script
`examples/panel_gene_position.py`, seed 20261224.

This control was written after seeing the telomere gradient and is POST HOC.
It is a control on an exploratory finding — `atlas_feature_coincidence_pooled.json`
itself records `post_hoc: true` — and it adds no family to the multiplicity
table, because it tests no endpoint: it removes a candidate confound from a
null that was already reported. Only the eight chromosomes above 0.9 Mb are
used, since an unplaced scaffold's end is an assembly boundary and not a
telomere, and counting it as one would manufacture telomere-proximal genes.
Two of the fourteen panel genes are absent from the reference annotation under
a matched name and are excluded; the figure is reported as 12 of 14 rather
than 14.

**2026-12-24, AFTER the block-switch model was fitted — long-read test of its
extrapolation.** The trans prior was fitted from Illumina read-backed pairs,
which carry evidence only to a few intervening heterozygous sites, and the fit
was reported as over-predicting beyond roughly eight steps. To test that
extrapolation directly we measured phase with Oxford Nanopore alignments at
heterozygous sites defined by Illumina, out to 32 steps, on the reference
strain SC5314 (ONT SRR24449796) and then on one independent dual-platform
isolate, then a third and a fourth (SAMN53807988; Illumina SRR36382388, ONT
SRR36379603 / SAMN53807987; Illumina SRR36382389, ONT SRR36379475 /
SAMN53807991; Illumina SRR36382393, ONT SRR36379805), each subsampled to 35.4×
to match the first isolate's effective depth. Measurement parameters were fixed
before any replication isolate was chosen and are identical across all runs;
artifacts `data/validation/trans_prior/ont_phase_SRR24449796.summary.json`,
`ont_phase_replication_SRR36379603.summary.json` and
`ont_phase_replication_SRR36379475.summary.json`.

This is POST HOC and adds no family to the multiplicity table: it tests no
pre-registered endpoint, and reports a measurement against a model prediction
rather than a hypothesis against a null. `DEFAULT_TRANS_SWITCH_Q` was NOT
refitted to these data — four isolates are too few to re-parameterise a
shipped default, and the ONT design carries a different error profile from the Illumina
pairs the original fit used. The plateau is reported with both of its available
explanations (longer phase blocks, or a distance-independent unphaseable
fraction) left open, because this design cannot separate them.

Any further change to thresholds, exclusions or endpoints is recorded here
with its date and reason.

### 2026-12-24 — C. tropicalis architecture-to-resistance test: NOT EVALUABLE

The architecture-to-resistance test registered under plan v1.16 was run on the
completed C. tropicalis atlas (39 runs processed, 34 usable at >= 90% genome
coverage; the atlas and the Keighley 2022 cohort are disjoint by construction,
overlap = []). It returns **NOT EVALUABLE**, not a null.

The cohort contributes 10 covered resistance-locus observations across 10
patients, but those fall on only **2 distinct genomic positions, inside a
single 10 kb atlas window**. The predictor is the atlas LOH frequency of the
window a locus falls in; with one window it has no variance, so the reported
difference of 0.0 is an empty comparison rather than a failed prediction. The
registered guard examines the distinct-window count before the primary
statistic for exactly this reason, and refuses at fewer than three.

Recorded as not evaluable. The locus set, coverage filter and window size were
NOT adjusted to manufacture variance: widening any of them after seeing this
result would convert a structural shortage of data into an apparent finding.
Artifact `data/validation/loh_architecture/ctropicalis.json`.

### 2026-12-24 — ONT-only heterozygote calling clears its pre-committed bar

Clair3 on ONT reads for SAMN53807987 (ONT SRR36379475) against Illumina het
calls from SRR36382389: precision 0.9309, recall 0.9299, **F1 0.9304** over
75,896 Illumina and 75,814 ONT heterozygous SNVs. The unlock threshold of
F1 >= 0.90 was committed before the run (`pre_committed: true` in the
artifact). The bar is met, which permits extending the phase measurement to
ONT-only isolates at >= 30x. Caveat carried from the artifact: Clair3's models
are trained on human data and C. albicans heterozygosity density is far above
human, so the score bounds model-plus-data performance jointly rather than ONT
data quality alone. Artifact
`data/validation/ont_het/ont_het_benchmark_SAMN53807987.json`.

**The second isolate does not clear the same bar.** SAMN53807988 (ONT
SRR36379603 against Illumina SRR36382388) returns precision 0.9130, recall
0.8189, **F1 0.8634** over 63,499 Illumina and 56,957 ONT heterozygous SNVs --
PARTIAL under the same pre-committed thresholds, not UNLOCK. The gap is in
recall: ONT recovers 56,957 of 63,499 Illumina het sites, against 75,814 of
75,896 on the isolate that passed. Two isolates measured under identical
pre-committed criteria therefore straddle the threshold (0.9304 and 0.8634),
and the registered reading of the lower one is explicit: usable only with the
error rate carried into the phase estimate, not a drop-in substitute for
Illumina sites. The unlock is therefore NOT established on the evidence
available, and extending the phase measurement to ONT-only isolates as a
drop-in is not supported. Artifact
`data/validation/ont_het/ont_het_benchmark_SAMN53807988.json`.

### 2026-12-24 — snippy genotype benchmark: aggregation bug, verdict inverted

The snippy benchmark kernel globbed every VCF snippy writes and summed the
genotype counts across all of them. snippy emits `snps.raw.vcf` (unfiltered
freebayes), `snps.filt.vcf` and `snps.subs.vcf` (intermediate) and `snps.vcf`
(what it reports). The same homozygous calls appear in three of those files and
the heterozygous calls appear **only** in the raw file, so pooling both
double-counted homozygotes and imported pre-filter heterozygotes into a figure
that was supposed to describe reported output.

The effect was to invert the verdict. Pooled, the kernel reported 135,987 of
251,712 heterozygous and concluded the TheiaEuk row was REFUTED. Counting only
`snps.vcf`, snippy reports **0 heterozygous genotypes in 27,355 calls** and the
row is CONFIRMED; the raw stage holds 135,987 of 169,048 (80.4%).

The corrected reading is the stronger one and is what the manuscript now
states: heterozygosity is detected at the caller and removed by snippy's
filtering, not missed. The wrong figure never entered the manuscript, which
had the row marked PENDING.

Kernel fixed to count reported output only, with the raw stage retained and
reported separately. The original artifact is kept unedited as the record of
what the kernel produced; the re-aggregation is in
`snippy_genotype_measurement.corrected.json`, computed from that artifact's own
unchanged per-file counts.

**Audit of the sibling benchmarks for the same error.** Every `glob` in
`kaggle/*.py` was checked. The ONT het-calling kernel is sound: it names
Clair3's `merge_output.vcf.gz` explicitly and its glob fallback takes a single
file rather than a sum, and both completed runs logged
`Clair3 output: merge_output.vcf.gz`, so F1 0.9304 and 0.8634 are unaffected.
The MycoSNP-NF kernel had the identical pattern and has been fixed: because a
Nextflow pipeline's output layout is not known before the run, it now prints a
per-file heterozygous fraction for every VCF, flags files that look
intermediate, and marks any pooled figure provisional rather than presenting
one collapsed number. The fix was tested against snippy's real file layout and
returns 0 of 27,355 on it.


### 2026-12-24 — fourth plateau isolate, and the ENA lookup hardened

SAMN53807991 (Illumina SRR36382393, ONT SRR36379805) replicates the plateau:
0.105 trans fraction at 32 het-site steps against the model's 0.416, from
75,480 heterozygous sites with ONT coverage subsampled from 61.7× to 35.4×,
identical measurement parameters. Four isolates now span 0.089-0.110 at 32
steps, a spread of 0.021, while the distance from the highest of them to the
model is 0.306 -- roughly fifteen times the between-isolate spread.
`DEFAULT_TRANS_SWITCH_Q` is still NOT refitted.

Isolate F failed at `ENA filereport failed for SRR36382591 (rc=35)`, an SSL
handshake refused to EBI, after six retries with `--retry-all-errors`. The same
failure had hit the ONT het-calling kernel's isolate L minutes earlier. In both
kernels the download loop already falls back between ftp and https, but the
filereport lookup -- a call that only asks where the files are -- had no
fallback at all, so one refused handshake was fatal before a byte was fetched.
Both kernels now carry paths resolved on a local machine and verified to serve
bytes (HTTP 206), with filereport kept as the fallback for accessions without
an entry. This changes how reads are located, not which reads are used or how
they are measured.


### 2026-12-24 — third ONT het-calling isolate clears the bar; two of three now pass

SAMN53807991 (ONT SRR36379805 against Illumina SRR36382393) returns precision
0.9365, recall 0.9227, **F1 0.9296** over 75,480 Illumina and 74,365 ONT
heterozygous SNVs -- UNLOCK under the same pre-committed thresholds.

Three isolates measured on an unmoved bar:

| BioSample | precision | recall | F1 | verdict |
|---|---|---|---|---|
| SAMN53807987 | 0.9309 | 0.9299 | 0.9304 | UNLOCK |
| SAMN53807991 | 0.9365 | 0.9227 | 0.9296 | UNLOCK |
| SAMN53807988 | 0.9130 | 0.8189 | 0.8634 | PARTIAL |

Two of three clear 0.90. The two that pass agree closely (0.9304, 0.9296) while
SAMN53807988 sits 0.066 below them, and the gap is almost entirely recall
(0.8189 against 0.9299 and 0.9227) rather than precision, which is within 0.024
across all three. On this evidence SAMN53807988 reads as the outlier rather
than as the typical case, but that is an inference from three points and the
registered criterion was not phrased as a majority: a fourth isolate is in
flight and will be recorded whichever way it falls. The unlock is therefore
still NOT declared, and no phase measurement has been extended to ONT-only
isolates. Thresholds were not altered at any point; every artifact carries
`pre_committed: true`.

### 2026-12-24 — the ONT het-calling runs used a chemistry-mismatched model

Runs i, j and k selected Clair3's model with `sorted(ont_models)[0]`, the first
alphabetical match. Clair3 ships 21 models, including 13 for R10.4.1, but `ont`
-- the generic R9-era model -- sorts before `r1041_...`, so all three ran the
generic model. The ONT reads were measured directly from the FASTQ for this
check: median Q23.8, mean read length 15.5 kb, i.e. R10.4.1 sup-accuracy
basecalling, a regime the generic model was not trained for.

The error signature matches a model mismatch rather than poor data. Precision
held across all three isolates (0.9130, 0.9309, 0.9365) while recall varied and
fell sharply on one (0.8189 against 0.9299 and 0.9227). A model trained on a
noisier error profile misses real sites rather than inventing false ones, which
is exactly that pattern.

The selection now prefers the chemistry-matched model
(`r1041_e82_400bps_sup_v500`), with a fallback that prints a warning if no
matched model is present.
`r1041_e82_400bps_sup_v430_bacteria_finetuned` is deliberately excluded: it is
tuned on haploid bacterial genomes, and a model fine-tuned where heterozygosity
does not exist is the worst available choice for a benchmark about heterozygous
calls.

Isolate i (SAMN53807988), the one that returned F1 0.8634, is re-running with
the matched model as kernel `mycoamr-ont-het-calling-benchmark-i`. It is the
decisive isolate: the worst result is the one most likely to be explained by
the mismatch.

**This is a methodological correction, not a search for a better number.** The
thresholds are untouched (`UNLOCK_F1, PARTIAL_F1 = 0.9, 0.75`, `pre_committed:
true` in every artifact). Both measurements will be reported: the generic-model
figures stand as recorded, and the matched-model figures are reported beside
them as a separate measurement with the model named. If the matched model does
not improve the score, that is also reported, and it would mean the low recall
is a property of the data or the genome rather than the model.

### 2026-12-24 — the chemistry-matched Clair3 model made the score WORSE

The hypothesis recorded in the previous entry was wrong, and is retracted here.
Isolate i (SAMN53807988) re-ran with `r1041_e82_400bps_sup_v500`, the model
matching its R10.4.1 sup-accuracy chemistry. The score fell:

| metric    | generic `ont` | matched `sup_v500` |
|-----------|---------------|--------------------|
| precision | 0.9130        | 0.9165             |
| recall    | 0.8189        | 0.7837             |
| F1        | 0.8634        | **0.8449**         |

Recall fell by 0.035 and F1 by 0.019; ONT het calls dropped from 56,957 to
54,293 against 63,499 Illumina het sites. The generic model was therefore the
better of the two on this data, which is the opposite of what the mismatch
hypothesis predicted.

What this rules out is the more useful outcome. The low recall on this isolate
is NOT an artifact of running an R9-era model on R10.4.1 reads: correcting the
mismatch did not recover the missing sites. It is a property of this isolate's
data or genome. The model-selection fix is kept, because selecting a model by
alphabetical accident is wrong regardless of which way the score moves, but it
is no longer offered as an explanation of anything.

Both measurements stand in the record with the model named in each. The
0.8634 figure is not withdrawn and the thresholds were never touched.

### 2026-12-24 — phase replication: six isolates agree, the seventh does not

Isolates e (SAMN53807995, 61.5x) and f (SAMN53807993, 59.8x) both reproduce the
plateau. At 32 steps: e 0.105, f 0.100, against the model's 0.416. With SC5314
and the three earlier replicates that is **six isolates** at 0.089-0.110 where
the model predicts 0.416, an over-prediction of 3.8-4.7x. Predicted depths for
e and f were ~62x and ~61x against 61.5x and 59.8x measured, so the ~74x/GB
calibration holds to within 2%.

Isolate a (SAMN17317142) does not reproduce it, and is reported as measured:

| steps | a     | the other six | model |
|-------|-------|---------------|-------|
| 1     | 0.272 | ~0.042        | --    |
| 2     | 0.314 | 0.053-0.062   | 0.053 |
| 8     | 0.386 | 0.078-0.095   | 0.180 |
| 16    | 0.406 | 0.084-0.103   | 0.295 |
| 32    | 0.419 | 0.089-0.110   | 0.416 |

At 32 steps a sits at 0.419 against the model's 0.416, which would read as
agreement. It is not: a is nearly flat, rising only 0.147 across the whole
range from an already high 0.272 at step 1, while the model rises from 0.053.
The curves cross rather than coincide.

The step-1 value is the diagnostic. A pair of het sites one step apart is
adjacent in the genome and usually carried on a single ONT read, so the other
six resolve ~96% of such pairs. Isolate a leaves 27% unresolved. That is a
failure to phase sites that should be trivially phasable, which points at the
sites rather than the phasing: SAMN17317142 is the one isolate from a different
BioProject and the one clinical isolate, and if it is divergent from the SC5314
reference then a proportion of its Illumina "het" calls are mapping artifacts
in paralogous or repetitive regions -- positions that are not heterozygous
sites at all, and that no amount of ONT coverage can phase. Depth is not the
cause; its 310.1x was subsampled to the same 35.4x as every other isolate.

**This is a post-hoc observation, not a pre-registered exclusion.** No
exclusion criterion for replication isolates was registered before these data
existed, so isolate a is NOT excluded and is reported as a result. The honest
statement of the finding is therefore narrower than it looked yesterday: the
plateau replicates across six isolates **from a single BioProject**, and did
not replicate in the one isolate drawn from outside it. Whether that reflects
reference divergence or a real limit on the finding's generality cannot be
settled from one sample.

Registered now, for isolates not yet measured: an isolate whose unresolved
fraction at step 1 exceeds 0.10 will be reported as a phasing-input failure
rather than as a replication, because at that level the het sites entering the
measurement cannot be trusted to be het sites. This binds g and h, which are
not yet run, and is not applied retrospectively to a.

### 2026-12-24 (later) — isolate a is divergent architecture, not a mapping artifact

The explanation offered in the previous entry was wrong and is retracted. It
attributed SAMN17317142's step-1 unresolved fraction of 0.272 to mapping
artifacts in paralogous or repetitive regions arising from reference
divergence. The per-pair counts in the retained full artifact refute that
directly. Collapsed paralogues make reads disagree, which inflates the
`ambiguous` and `insufficient` categories; those barely move.

| isolate | cis | trans | ambiguous | insufficient |
|---------|---------|--------|-----------|--------------|
| the six | 58,211-69,857 | 2,678-3,075 | 3.1-3.4% | 0.1-0.3% |
| a       | 55,469  | **20,690** | 4.8% | 0.3% |

The excess is in confident trans verdicts, close to sevenfold, not in
ambiguity. Adjacent heterozygous sites called trans mean the variant alleles
sit on opposite homologues, so a quarter of adjacent pairs in that state is a
property of the genome, not of the measurement. It is what two substantially
divergent haplotypes look like, each carrying private variants, rather than one
haplotype carrying a block of them.

The metric definition was confirmed against the stored values while checking
this: the plateau figure is trans/(cis+trans), since 20690/(55469+20690) =
0.2717 and 3041/(69857+3041) = 0.0417 reproduce the recorded step-1 values for
isolate a and SAMN53807995 exactly.

**The step-1 > 0.10 exclusion criterion registered in the previous entry is
withdrawn, and was never applied.** It rested on the refuted mechanism: it
assumed a high step-1 value marks untrustworthy input. If such a value can
instead mark a genuinely divergent genome, then that criterion would have
discarded precisely the isolates that test whether the plateau generalises,
biasing every subsequent measurement toward confirming it. Registering it was a
mistake; it is removed rather than reworded, and g and h are not bound by it.
No exclusion criterion replaces it, and all isolates are reported as measured.

This makes the non-replication more substantive, not less. The plateau holds
across six isolates from one BioProject and does not hold in a divergent
clinical isolate, which raises the possibility that it is a property of related
laboratory-adjacent genomes rather than of C. albicans. That is now the main
stated limitation on the result.

### 2026-12-24 — MycoSNP-NF attempt 4: two dependency pins repaired

Attempt 3 proved the inputs were sound (every FASTQ passed md5, gzip and a
read-count parse) and located the failure in
`BWA_PREPROCESS:QC_REPORT`, which requests `bioconda::pandas=1.5.2`. pandas is
not a bioconda package, so the solve fails outright.

Auditing every conda directive in the pipeline before re-running found a second
pin with the same defect, and both were checked against a linux-64 solve
locally -- the Kaggle platform, not this machine's arm64 -- before anything was
pushed:

| spec | result |
|------|--------|
| `bioconda::pandas=1.5.2` | FAILS (reproduces the Kaggle error locally) |
| `conda-forge::pandas=1.5.2` | solves, version 1.5.2 |
| `bioconda::scipy=1.1.0` | FAILS |
| `conda-forge::scipy=1.1.0` | solves, version 1.1.0 with python 3.7.12 |
| `bioconda::gatk4=4.5.0.0` | solves |
| `bioconda::faqcs=2.10` | solves |

Both bad pins sit on the path to a VCF: pandas in QC_REPORT
(`bwa-pre-process`), scipy in FILTER_GATK_GENOTYPES and VCF_TO_FASTA
(`gatk-variants`). Patching only pandas would have reached variant calling and
failed at FILTER_GATK_GENOTYPES -- the very step whose genotype handling this
benchmark exists to measure. gatk4 solving is what makes calling reachable at
all.

The patch rewrites the CHANNEL only and never a version, so every package
resolved is the one the pipeline asked for; container directives are untouched.
Nothing affecting calling, filtering thresholds or output is modified, so a
measurement from this run still describes MycoSNP-NF's own behaviour. The
kernel now pulls the pipeline, patches the pinned assets, asserts that both
expected pins were found and that no `bioconda::pandas` or `bioconda::scipy`
remains, and runs from the patched asset directory so `nextflow run` cannot
re-pull over the patch. If the upstream source has changed such that the
expected pins are absent, the kernel exits immediately rather than spending
another two hours reaching a known-broken solve.

The patch logic itself was run against a real clone of the pipeline before
pushing: 3 modules rewritten, no leftovers, container lines intact.

### 2026-12-24 — ONT het calling: a fourth isolate, and the model question settled

SAMN53807993 (phase key f, one of the six that reproduces the plateau) scored
precision 0.9324, recall 0.9182, **F1 0.9253**, clearing the pre-committed 0.90
bar. Thresholds unchanged and `pre_committed: true` in the artifact.

This isolate ran the chemistry-matched `r1041_e82_400bps_sup_v500`, and that
settles a question left open earlier today. When the matched model lowered
SAMN53807988's score (0.8634 to 0.8449) it was not possible to tell whether the
matched model was simply worse on this data or whether that isolate is harder.
A matched-model run now clears 0.90 comfortably, so the model is not the
limitation and SAMN53807988 is genuinely the difficult isolate.

The scores to date, with the model named because they are not interchangeable:

| isolate | model | F1 | vs 0.90 |
|---------|-------|-----|---------|
| SAMN53807987 | generic `ont` | 0.9304 | clears |
| SAMN53807991 | generic `ont` | 0.9296 | clears |
| SAMN53807993 | matched `sup_v500` | 0.9253 | clears |
| SAMN53807988 | generic `ont` | 0.8634 | below |
| SAMN53807988 | matched `sup_v500` | 0.8449 | below |

**The unlock is still not declared, and the reason is methodological rather
than arithmetical.** Three of four isolates clear the bar, but they were not
all measured with the same model, so "three of four" is not a like-for-like
count. The registered criterion was never phrased as a majority, and declaring
an unlock from a mixed-model series would be choosing the framing after seeing
the numbers. What the series does support is narrower and still useful: ONT-only
het calling reaches F1 0.92-0.93 on three genomes and 0.84-0.86 on a fourth,
so it is good enough to extend the phase measurement on most isolates but not
uniformly, and any extension must carry the per-isolate error rate explicitly
rather than assume a single figure.

To declare it cleanly, SAMN53807987 and SAMN53807991 need re-running on
`sup_v500` so all four sit on one model. That is two GPU jobs, not new science.

### 2026-12-24 — the six span two BioProjects, not one; and there is no eighth

Two corrections and one dead end, all from checking provenance properly.

**The "single BioProject" statement was wrong.** The run accessions resolve to:
SC5314 (SAMN34718953) is PRJNA967712; the five replicates SAMN53807987/988/991/
993/995 are PRJNA1377917; the non-replicating isolate SAMN17317142 is
PRJNA692229, and ENA names it *Candida albicans* **CHN1**, a distinct clinical
strain designation consistent with the divergent-haplotype reading. So the
plateau holds across six isolates from **two** projects and failed in a third.
The manuscript said "a single BioProject" in two places and is corrected.

**Isolate g (SAMN53807994, PRJNA1377917, 62.6x) reproduces the plateau:**
0.0428 at step 1, 0.0609 at 2, 0.0921 at 8, 0.0986 at 16, 0.1057 at 32, against
the model's 0.416. Its step-1 value is in the normal 0.038-0.044 band, so it is
nothing like CHN1. That is seven isolates on the plateau.

**There is no dual-platform isolate outside these projects.** A full ENA sweep
returned 95 *C. albicans* ONT WGS runs and 3,529 Illumina WGS runs. Matching on
`sample_accession` gives **8** samples carrying both platforms, and all eight
fall inside the three projects already used. Relaxing to study level, only three
studies hold both platforms at all, and in the two outside our set the platforms
do not describe the same isolate:

| study | ONT | Illumina | verdict |
|-------|-----|----------|---------|
| PRJNA962819 | CC16, CC10 | MAY1244 | different strains |
| PRJNA613282 | AMS3051 | nine strains, AMS3051 absent | ONT strain has no Illumina |

So the generality question **cannot be answered under the current design**,
which requires Illumina to define the heterozygous sites that ONT then phases.
The public data to extend it does not exist.

It becomes answerable if ONT-only het calling is established, because that
removes the Illumina requirement: PRJNA854064 alone holds 36 *C. albicans* ONT
runs and PRJNA1260133 a further 12, none of which can be used today. This is
what the het-calling unlock was for, and it makes settling that question the
prerequisite for testing generality rather than a side quest. The matched-model
re-runs of SAMN53807987 and SAMN53807991 now in flight are the remaining step.

### 2026-12-24 — the trans prior is strain-dependent, and that is the finding

The non-replicating isolate is not a blemish on the plateau result. It is a
more consequential result than the plateau, and it was sitting inside what
looked like a failure.

Among adjacent heterozygous pairs that ONT reads resolve confidently, the
trans fraction is 0.038-0.044 across seven isolates and **0.272** in CHN1.
Feeding each as `p_trans_given_het` to `p_no_wild_type_copy`, with the same
focal call (30 ref / 30 alt), the same P(LOH) = 0.05, and a heterozygous
partner in both cases:

| strain context | p_trans | P(no wild-type copy) |
|----------------|---------|----------------------|
| seven lab-adjacent isolates | 0.042 | 0.0420 |
| CHN1 | 0.2717 | **0.2717** |

**6.47x** apart, for two identical variant records. Nothing about the VCF, the
depths or the LOH prior changed; only the strain the variants came from.

This bears directly on the manuscript's clinical statement. Section 3.2
concludes that two heterozygous resistance mutations close together in the same
gene "almost never remove both wild-type copies", quoting 0.027 at 100-300 bp.
That is true for lab-adjacent strains and may be substantially wrong for a
divergent clinical one -- which is the population that matters clinically.

The methodological consequence is sharper than the biological one: **a single
species-level trans prior is not safe.** It has to be measured per isolate, or
carried as an explicit uncertainty. The library already supports this, since
`p_trans_given_het` is a per-partner input rather than a package constant, so
the interface anticipated a parameter the field has been treating as fixed.

What this does NOT yet have is replication. It rests on one divergent isolate.
Aneuploidy is an unexcluded alternative explanation: a third chromosome copy
could inflate apparent trans calls without any haplotype divergence, and
nothing measured here rules that out. Testing it needs the per-site allele
balance, not the per-pair phase counts used above.

So the standing of this claim is: one striking measurement, mechanism narrowed
but not settled, and no replication. It is a hypothesis with teeth, not an
established result, and it should be written as such. Establishing it requires
measuring the trans fraction across many isolates, which is the same
requirement the generality question has -- and since no further dual-platform
isolates exist, it runs through ONT-only het calling and the ~48 ONT-only
isolates that unlocks.

### 2026-12-24 — pre-registered test: is CHN1's trans excess aneuploidy?

The strain-dependence finding rests on reading CHN1's trans excess as divergent
haplotypes. Aneuploidy is the unexcluded alternative: a third chromosome copy
creates sites where two copies carry one allele and one the other, which a
diploid caller reports as heterozygous and a phaser can place in apparently
opposite configurations with no haplotype divergence at all.

The two explanations make non-overlapping predictions, which is what makes this
decidable:

| explanation | allele balance | depth on affected chromosome |
|-------------|----------------|------------------------------|
| trisomy | near 0.33 / 0.67 | about 1.5x genome median |
| haplotype divergence | near 0.50 | flat |

Kernels `mycoamr-ploidy-check-chn1` and `-control` measure both per chromosome
from the FORMAT/AD field the phase pipeline already emits, on the identical
Illumina alignment and calling path so the numbers are comparable. SAMN53807991
is the control, chosen because its ONT depth (61.7x) and step-1 fraction
(0.0422) both sit mid-range among the seven plateau isolates, so it is an
ordinary member of that group rather than its best or worst case. An
allele-balance spread means nothing without knowing what this pipeline produces
on a genome known to behave.

**Thresholds fixed before the data exist.** A chromosome is called aneuploid
only if its median allele balance falls in [0.28, 0.40] (or its mirror) AND its
mean depth is at least 1.30x the genome median. Either alone is insufficient:
allele balance moves under allelic dropout, and depth moves under subchromosomal
copy-number variation. Depth is taken over all positions, not only het sites, so
the ratio is not itself a function of where het sites fall.

The classifier was tested locally against six synthetic cases before the push,
including three deliberate confounders, and classified all six correctly: true
diploid, trisomy in both orientations, allelic dropout without copy-number
change, segmental CNV at balanced allele ratio, and tetrasomy.

**Stated blind spot:** tetrasomy at a balanced 2:2 allele ratio presents as
allele balance 0.50 with doubled depth and will read as no aneuploidy. It is not
a competing explanation for the trans excess, since a balanced 2:2 ratio does
not generate the apparent trans configurations at issue, but the test does not
see it and the limitation belongs in the write-up.

ONT is not downloaded by these kernels: the test needs only Illumina, and CHN1's
ONT run is the 5 GB transfer that has already failed once.

### 2026-12-24 — the "no isolate exists" conclusion was wrong, twice over

The entry recording that no dual-platform isolate exists outside the three
projects used is retracted. The sweep behind it had two defects, and the second
one was biased against exactly what the search was for.

**It used `tax_eq(5476)`, which excludes strain-level taxids.** CHN1 carries
taxid 1182532, so the search that was meant to find isolates like CHN1 did not
contain CHN1. Re-run as `tax_tree(5476)`, the ONT set grows from 95 to 96 runs
and the Illumina set from 3,529 to 3,741. Divergent clinical strains are the
isolates most likely to hold their own taxid, so this was not a neutral error.

**It searched Oxford Nanopore only.** PacBio reads phase just as well, and the
question is read length over heterozygous-site steps, not the vendor.

Corrected sweep, over the full subtree and both long-read platforms:

| pairing | dual-platform samples | outside the three projects |
|---------|----------------------|----------------------------|
| ONT + Illumina | 9 | 0 |
| PacBio + Illumina | 1 | **1** |

The ONT answer is unchanged in substance, and one unused ONT isolate turned up
inside PRJNA1377917 (SAMN53807989, ONT 117x, Illumina 256x) which would add n
without touching generality. The PacBio pairing is what unblocks the question:

**FDAARGOS_656 / SAMN11056371, PRJNA231221** (the FDA-ARGOS reference
collection), a clinical C. albicans isolate from Washington DC, with Illumina
HiSeq SRR9073716 at 343x and PacBio Sequel SRR9073720 at 379x. A fourth
BioProject, and a clinical isolate rather than a laboratory-adjacent one. Both
baked paths were confirmed to serve bytes before the push.

**Platform confound, stated before the result.** Every prior isolate used ONT
and the parameters are pinned to the SC5314 ONT run; PacBio Sequel is CLR
chemistry with a different error profile, so a difference here could be the
platform and not the genome. The design carries its own control: the step-1
unresolved fraction. Adjacent heterozygous sites sit on a single long read on
either platform, and the seven plateau isolates resolve about 96% of such pairs.
If this isolate's step-1 value lands in their 0.038-0.044 band the platform is
behaving comparably and the remainder of its curve can be read; if it lands
high, platform and genome cannot be separated and the run says nothing about
generality. That is a real possible outcome and will be reported as one.

Alignment uses `minimap2 -ax map-pb`; every measurement parameter is otherwise
identical and was verified against the published runs before pushing.

### 2026-12-24 — ANEUPLOIDY EXCLUDED: the strain-dependence finding survives

The pre-registered test returns a clean result for CHN1 on both conditions, and
the control makes it interpretable.

| | CHN1 (SAMN17317142) | control (SAMN53807991) |
|---|---|---|
| allele balance, 8 chromosomes | 0.4725 - 0.4925 | 0.4762 - 0.4977 |
| depth ratio to genome median | 0.985 - 1.227 | 0.945 - 1.170 |
| chromosomes called trisomic | **none** | none |
| chromosomes off the diploid band | **none** | none |
| genome median depth | 171.8x | 215.9x |

Every CHN1 chromosome sits inside the pre-committed diploid band [0.45, 0.55]
and every depth ratio is below the 1.30 threshold, so neither condition for
aneuploidy is met, let alone both. Its allele-balance range overlaps the
control's almost exactly. CHN1 is a balanced diploid, and its trans excess is
not a third chromosome copy.

**The control earned its place.** NC_032096.1 reads an elevated depth ratio in
BOTH isolates (1.227 in CHN1, 1.170 in the control). Read without a baseline
that would have looked like a CHN1-specific signal worth chasing; read with one
it is plainly a property of that chromosome, presumably repeat content, in this
pipeline. The test would have produced a false lead without it.

Supporting, though not part of the registered criterion: CHN1 carries about a
third more heterozygous sites than the control across the same chromosomes
(100,745 against 75,480), which is what two divergent haplotypes carrying
private variants would produce.

So the divergent-haplotype reading has survived its sharpest available
challenge. What this does NOT establish: tetrasomy at a balanced 2:2 ratio
remains the stated blind spot of the test, and the finding still rests on one
isolate. It is now a hypothesis that has survived a falsification attempt
rather than one that has merely not been tested.

### 2026-12-24 — isolate h, matched-model k, and two self-inflicted failures

SAMN53807997 (48.2x) reproduces the plateau: step-1 0.0421 in the normal band,
0.1031 at 32 steps against the model's 0.416. **Eight isolates on the plateau.**

SAMN53807991 re-measured on the chemistry-matched model gives F1 0.9243
(precision 0.9291, recall 0.9195), against 0.9296 on the generic model. Two of
three matched-model isolates now clear the bar: 0.9253 and 0.9243, with
SAMN53807988 at 0.8449. SAMN53807987 is still missing and the unlock stays
undeclared until it lands.

The PacBio generality run and the SAMN53807987 re-run both died identically on
`ftp=rc18; https=rc7` -- a partial transfer followed by a refused connection.
Both paths had been confirmed to serve bytes from a local machine beforehand, so
the data is fine. The cause is almost certainly mine: seven jobs were running at
once, several fetching from ENA simultaneously, which is the burst condition
already recorded in this plan as triggering EBI refusal. Re-pushed staggered
rather than simultaneously.

### 2026-12-24 — het-l reinstated: the reason for dropping it was refuted

The CHN1 het-calling benchmark was dropped earlier on the reasoning that if
reference divergence were corrupting its heterozygous sites, its score would be
uninterpretable. The ploidy result refutes that. CHN1 is a balanced diploid on
every chromosome and carries about a third MORE heterozygous sites than the
control (100,745 against 75,480), so its het sites are real calls rather than
artifacts and the benchmark is sound.

It is also now the most informative isolate in the het series rather than the
least. The purpose of the unlock is to extend the phase measurement to ONT-only
isolates, and the population worth extending to is divergent clinical genomes
like CHN1 -- the generality question is precisely about them. If ONT-only het
calling works on laboratory-adjacent genomes but degrades on divergent ones,
the unlock buys far less than its headline figure suggests, and the three
isolates measured so far cannot detect that because all three are
laboratory-adjacent.

Re-pushed on the chemistry-matched model, so it is comparable to the
matched-model series (0.9253, 0.9243, 0.8449) rather than the generic-model
runs. Thresholds unchanged.

### 2026-12-24 — the calibration ships: finding becomes capability

The strain-dependence result implies that users should calibrate the trans
prior for their own isolate. Until now the software did not let them. An audit
of the API against the paper found:

| | before |
|---|---|
| `fit_trans_switch_models` exported from `mycoamr` | no |
| ... from `mycoamr.zygosity` | no |
| ... from `mycoamr.benchmark` | no |
| CLI subcommand | none |
| only working path | 1,313 lines in `examples/` |

So the paper's central recommendation was the least reachable part of the
library. The measurement has been promoted into the package as
`mycoamr.zygosity.calibrate`, with `calibrate_trans_prior` and
`TransPriorCalibration` exported from the top level and a `mycoamr calibrate`
subcommand. `examples/measure_trans_prior.py` drops from 407 lines to 110 and
now imports the package rather than carrying a second copy, so the commands
recorded in the validation plan and the Kaggle kernels keep working.

**Verified against the published numbers rather than asserted.** Feeding the
archived measurements back through the new path reproduces them exactly:
CHN1 at 0.2717 against a recorded plateau of 0.2717, SRR36379805 at 0.0422
against 0.0422, with resolved fractions of 0.9499 and 0.968 matching the
documented ~96%. The full round trip the CLI prints — calibrate, build a
`BufferingPartner`, call `p_no_wild_type_copy` — gives 0.041 and 0.266, a
6.4-fold difference, against the 6.47 recorded for inputs rounded to 0.042.

**Design decisions worth recording.** `genomewide` is the default subset
because it is the one the published values were computed on, confirmed by
reproducing 55,469/20,690 → 0.2717; `same_gene_coding` held no pairs at all
in the validated ONT runs, so defaulting to it would have returned nothing.
`p_trans_adjacent` is the observed ratio rather than a model prediction, so it
stays comparable across isolates and against the published table. The summary
and fit are split from the measurement as `calibration_from_measurement`, so
the whole path after the reads is testable without samtools and any archived
measurement can be re-derived.

**Refusals over reassuring defaults.** An all-ambiguous measurement raises
rather than returning a prior of 0.0, which would read as "the wild-type copy
is never in trans" — the most reassuring answer available — from data saying
nothing. A resolved fraction below 0.5 is reported as a warning and exits 1,
because a BAM that cannot phase its own heterozygous sites yields a
confident-looking ratio over a minority of pairs.

**A test caught a real ordering bug.** The adjacent-pair guard originally ran
after the fit. For input resolving only at two or more steps the fit succeeds
while the adjacent ratio has no denominator, so that ordering reached a
division by zero on input the fit called fine. The guard now runs first and a
regression test covers it.

15 new tests; 1,242 pass with the parallel session's untracked vendor test
held aside. That test and `test_python_floor_is_honoured` both fail on their
file, not on this change: the vendored copy under `r/` is now stale and needs
`tools/vendor_python_for_r.py`, which belongs to that session.

### 2026-12-24 — MycoSNP attempt 4: the kernel confirmed a claim from nothing

Attempt 4 ran 4h 16m, cleared every dependency problem, genotyped both
samples, and then reported `heterozygous_calls: 0, total_calls: 0` with the
verdict "no heterozygous genotypes emitted -- Table 1 row confirmed".

**That verdict is withdrawn; it was not a measurement.** `total_calls: 0`
means no genotypes were read at all, which is what an empty path looks like,
not a pipeline that calls only homozygous sites. The log shows the pipeline
produced `combined.combined.g.vcf.gz`, `combined_genotype.vcf.gz`,
`combined_genotype_filtered.vcf.gz` and
`combined_genotype_filtered_snps.selectvariants.vcf.gz` -- so GATK
GenotypeGVCFs ran, and FILTER_GATK_GENOTYPES, the step the scipy pin had been
blocking, ran too. The run then died in `CREATE_PHYLOGENY:QUICKSNP`, the last
stage, which builds a tree from the SNP alignment and has no bearing on
genotypes. Nextflow had not published that stage's directory, so section 6
queried an empty `out/` path, counted nothing, and the test read zero as
support for the claim it existed to test.

Had this been banked, the paper would have carried a Table 1 row sourced from
an unpublished file path. Three fixes, all in the kernel rather than the
interpretation:

- the verdict now refuses to conclude when `total == 0`, reporting
  INCONCLUSIVE and naming the empty path as the thing to check
- the measurement falls back to the `work/` tree when `out/` is empty: a VCF
  the pipeline wrote answers what the pipeline calls just as well as a
  published one
- `--skip_phylogeny true` is passed, a parameter the pipeline declares in
  `nextflow.config` and gates at `workflows/mycosnp.nf:346`, verified in both
  places rather than assumed. The stage that failed cannot fail if it does
  not run, and nothing the measurement reads comes from it.

Attempt 5 pushed. Attempt 4's artifacts are kept as
`mycosnp_attempt4_inconclusive.json`, named so the verdict inside cannot be
mistaken for a result.

### 2026-12-24 — coverage gate caught the move; ONT unlock settles at 3 of 4

**CI failed on the calibration commit and the gate was right.** All 1,225 tests
passed; coverage fell to 88.48% against `fail_under = 90`. Promoting the
measurement out of `examples/` moved 200 statements into the coverage
denominator -- the code was no better or worse tested than before, but
`[tool.coverage.run]` counts `src/mycoamr` only, so the move itself caused the
drop.

The repository carries **zero** `# pragma: no cover` directives and the config
comment says the gate is raised "toward 95 as the gaps close" and that "a
healthy average cannot hide a hollow statistical core". Adding the first
exclusion to clear a gate I had just tripped would have inverted that policy,
so the gap was closed with tests instead: 76% → 94% on the module, 88.48% →
**90.55%** overall.

Three groups, chosen for what a silent failure would cost:

- `_parse_bases`, the pileup reader. Its markup is positional -- an indel
  declares its own length, a read start carries a mapping-quality byte -- so an
  off-by-one does not raise, it shifts every later base onto the wrong read and
  quietly corrupts every measurement in the validation set. Ten cases pin the
  arithmetic, including multi-digit indel lengths.
- `_pairs_for_chrom`, where reads become votes, with `subprocess.Popen` mocked.
  Covers the cis/trans rule itself, the mate-conflict drop, spanning deletions,
  the distance and step windows, the same-gene subset, malformed pileup lines,
  and that a failing samtools raises rather than returning an empty table that
  would read as "no pairs phased".
- `measure_trans_pairs`, with `_pairs_for_chrom` mocked: that homozygous calls
  never enter the measurement, that two chromosomes' counts add rather than
  overwrite, and that the thresholds travel with the counts.

46 tests in the file. Two unrelated failures remain, both on the parallel
session's untracked files, not on this change.

**The ONT het-calling unlock is now like-for-like.** SAMN53807987 returned
F1 0.9196 on the matched model, completing the series:

| isolate | F1 | precision | recall |
|---|---|---|---|
| SAMN53807993 | 0.9253 | 0.9324 | 0.9182 |
| SAMN53807991 | 0.9243 | 0.9291 | 0.9195 |
| SAMN53807987 | 0.9196 | 0.9288 | 0.9107 |
| SAMN53807988 | 0.8449 | 0.9165 | 0.7837 |

**3 of 4 clear 0.90, all four on `r1041_e82_400bps_sup_v500`**, so the earlier
"3 of 4 on two different models" objection is resolved. SAMN53807988 remains
the outlier at 0.8449, and its shortfall is recall (0.7837) against a precision
of 0.9165 -- it misses heterozygous sites rather than inventing them, which is
the less damaging direction for a buffering claim but still a real limit. The
unlock holds for three of four isolates and not universally; that is what the
measurement supports and what the manuscript should say.

### 2026-12-24 — mypy strict: the move pulled untyped code under a typed roof

The coverage fix passed CI's test job and failed its type job. 23 errors in
`calibrate.py`, in two groups, both mine.

**The moved code had never been type-checked.** It was written as an example
script, and `mypy src` does not reach `examples/`, so promoting it into the
package subjected roughly 200 lines to `strict = true` for the first time.
Bare `Counter`, `dict` and `list` annotations, three untyped nested functions
and an untyped `_pairs_for_chrom` signature. Fixed with real annotations and
two named aliases, `ChromPayload` and `PairTable`, so the twelve-element
worker tuple is documented where it is passed rather than guessed at the call
site.

**My own code mishandled the fit's return type.** `fit_trans_switch_models`
is annotated `dict[str, object]`, so every value read from it arrives as
`object`; I had papered over that with `type: ignore` comments carrying the
wrong error codes, which mypy then flagged as unused on top of the real
errors. Replaced with a `_count` helper that checks rather than casts, so a
change to that return shape surfaces as a clear error here instead of a
`TypeError` several frames away, and the AIC model selection now narrows the
models mapping explicitly rather than indexing through `object`.

**The process failure is the point.** I ran ruff and pytest before pushing and
not `mypy src`, which this repository enforces in CI, so the same commit
failed twice for two different reasons. The gate is: `pytest -q --cov`,
`mypy src`, `ruff check .`, `python -m build`, `twine check`, and
`examples/atlas_provenance.py --check`. All now run locally before the push:
ruff clean, mypy clean across 42 files, coverage 90.52%, 1,275 tests passing
with only the parallel session's two failures, wheel and sdist build with
`mycoamr/zygosity/calibrate.py` present, provenance reporting 18 claims and
43 artifacts with no gaps. `twine check` cannot run here -- the local
`packaging` install is broken, unrelated to the package -- and CI installs
fresh.

Both published values still reproduce exactly through the retyped path:
0.2717 and 0.0422.

### 2026-12-24 — researched what a breakthrough would actually require

Searched the literature and the archives for the one thing this work lacks: a
demonstrated clinical consequence. Findings, recorded before any decision.

**The buffering biology is already established, and not by us.** Homozygous
ERG11 mutations carry higher fluconazole MICs than heterozygous ones;
replacing one mutant allele halves the MIC and replacing the second drops it
roughly eightfold further. One survey reports that every Erg11p substitution
found in isolates with reduced azole susceptibility was homozygous, while
those in susceptible isolates were heterozygous, with a single exception. The
premise this library rests on is therefore sound and independently supported
-- but it is not the novel part, and the manuscript must not imply it is.

**Ford et al. 2015 (eLife 4:e00662) reached two of our conclusions first.**
Forty-three isolates from eleven oral candidiasis patients: "LOH events were
commonly associated with acquired resistance" and "most aneuploidies were
transient and did not correlate with drug resistance". The second is an
independent corroboration of today's CHN1 ploidy result, from a different
cohort and a different question. Worth citing in exactly that role.

**What has NOT been done: the prediction benchmark.** No study was found that
quantifies the false-positive rate of presence/absence resistance calling on
isolates whose resistance mutations are heterozygous. The nearest comparator
is machine learning over Erg11 sequence features, reported at roughly 74-75%
accuracy for fluconazole resistance, with Erg11 ranking 129th in feature
importance. That is a concrete published number to measure against.

**Feasibility of the benchmark.**

| requirement | status |
|---|---|
| isolate-level reads | **PRJNA257929: 42 Illumina WGS runs, median 129x, range 70-373x** |
| per-isolate MIC | in Ford et al.'s tables; PMC and eLife both block automated fetch, Europe PMC serves the abstract only -- **not yet confirmed as per-isolate** |
| zygosity | computable from the reads by this library, which is the point |
| phenotype in archive metadata | **none**: ENA returns zero C. albicans samples carrying any phenotype field |
| overlap with our cohorts | none; this would be a new cohort, not a re-use |

FungAMR was checked first since the library already integrates it: 35,791
records, 23,601 for C. albicans Erg11, but only **621 carry a numeric MIC**,
most entries being selection coefficients from a mutational-scanning study,
and every record is mutation-level rather than isolate-level, so zygosity is
lost. It cannot support this benchmark.

**Assessment.** The path is real and narrow: the contribution would be the
quantified prediction benchmark, not the biology. It requires 42 isolates
processed, per-isolate MICs extracted from a paper whose hosts block
automated access, and a pre-registered comparison against presence/absence
and against the 74-75% sequence-ML baseline. Vande Zande et al. 2024 (PLoS
Pathog) is working adjacent ground, so the area is active.

Nothing started. Kaggle holds three running jobs and the generality test is
still out; committing 42 more before PacBio returns would be premature.

### 2026-12-24 — retracted a duplicate registration of an already-answered test

Acting on a request to start the MIC prediction benchmark, I assembled Ford et
al.'s cohort (37 isolates with published E-test fluconazole MICs joined to
PRJNA257929 runs), wrote a fresh pre-registration, and built four genotyping
kernels. Before pushing any of it I found
`data/validation/p_no_wt_predicts_mic.json`.

**The test was already registered, already run, and already null.** v1.18
froze this exact hypothesis -- nested OLS on log2 MIC, reduced `~ binary`
against full `~ binary + p_no_wt`, Freedman-Lane increment -- with the plan's
SHA-256 recorded in the output. On the albicans matched-substitution cohort,
n = 25:

| criterion | rule | observed |
|---|---|---|
| Freedman-Lane p | < 0.05 | **0.419** |
| delta-AIC (full - reduced) | < -2 | **+1.24** |
| bootstrap CI for the coefficient | excludes 0 | [0.116, 2.2e6] |
| leave-one-isolate-out RMSE | -- | 2.1430 -> **2.1447 (worse)** |

The secondary comparison against summed allele fraction was weaker still,
p = 0.976, RMSE 2.1115 -> 2.1272. v1.18 registered the null branch in advance
and called it publishable: ploidy-awareness at this depth and panel size is
not worth its complexity for MIC prediction, whatever its calibration virtues.

The Ford cohort was not new either: line 1341 already records rho = 0.418 for
the hard unbuffered count against log2 endpoint MIC on it.

**The duplicate registration is retracted unrun.** Two live registrations of
one hypothesis would let whichever performed better be reported as the test,
which is precisely the failure this plan's freeze discipline exists to
prevent. Re-running it on 37 isolates after seeing a null on 25 would be a
search for a better answer, not a replication, unless declared as a
replication with the null as its prior -- and nothing about the earlier result
suggests the effect is there to find: it is not merely non-significant, it
costs out-of-sample accuracy.

Kept: `data/validation/mic_benchmark/ford2015_isolates.json`, the strain-to-run
table, which is reusable and was verified by a detail that cannot be
coincidence (patient 1 is deposited as TWTC1-TWTC17 and TWTC10 is absent
exactly as the paper's table skips strain 10). The four kernels are kept
unpushed; two bugs my own structural checks caught before any push are
recorded against them in the builder.

**What is actually still open.** v1.18 registered TWO cohorts and only one ran.
Cohort 1 -- the *C. tropicalis* 52-isolate national-survey frame from Keighley
et al. 2022 (PRJNA865384), which v1.18 names as the PRIMARY frame -- is absent
from the results file, having been "not evaluable" while its VCFs were
unintegrated. v1.18 states it "waits rather than substituting another cohort
after the fact". That is where this question continues: a registered primary
that has never been evaluated, at twice the n of the arm that returned the
null, not a new benchmark on a cohort already used.

### 2026-12-24 — the PacBio run died on a regression I introduced this morning

`mycoamr-pacbio-phase-fdaargos656` ran 103 minutes, aligned 319.8x of PacBio
Sequel reads against 73,436 Illumina-defined heterozygous sites, and then
produced nothing:

    ModuleNotFoundError: No module named 'mycoamr.zygosity.calibrate'

**Cause, and it is mine.** This morning's refactor reduced
`examples/measure_trans_prior.py` from 407 lines to a thin wrapper that
imports `mycoamr.zygosity.calibrate`. That module exists in `src/`, and every
local check passed against `src/`. The kernels, however, ran
`pip install mycoamr`, which fetches the 1.0.0 release -- published before the
module existed. So the refactor silently broke every kernel that runs that
example, and the break was invisible to `pytest`, `mypy`, `ruff`, the build
and the whole CI gate, because none of them installs the release and runs the
examples against it.

**Fix.** The kernel now installs the commit under test,
`mycoamr @ git+...@<sha>`, and asserts the module imports before measuring. A
kernel whose purpose is to measure this repository's behaviour must install
this repository, not whatever was last released. Verified before re-pushing:
the pinned commit is on `origin/main`, GitHub serves it, and
`pip wheel --no-deps` against that URL builds a wheel that contains
`zygosity/calibrate.py`.

**A second, pre-existing problem found while verifying that.**
`pip download --no-binary :all:` against the same URL fails:

    FileNotFoundError: data/scott2026/calling/ref/calb.fa.bwt

`data/scott2026/calling/ref/` holds tracked symlinks to `data/reference/`, but
`calb.fa.bwt` and `calb.fa.fai` are gitignored (`.gitignore:54`) while the
symlinks pointing at them are tracked. Locally the links resolve, so nothing
shows; in any fresh clone they dangle, and an sdist build stats them and dies.
Wheel builds are unaffected, which is why the release and the CI
clean-clone job never caught it. Recorded, not yet fixed -- it is a packaging
bug independent of today's work, and the fix (track the indexes, or drop the
symlinks) wants its own change rather than riding along with a kernel repush.

### 2026-12-24 — the registered C. tropicalis primary arm ran, and is also null

v1.18 registered two cohorts and only the albicans one had ever been
evaluated. The *C. tropicalis* national-survey frame -- v1.18's **primary** --
was never run, having been "not evaluable" while its VCFs were unintegrated.
Those preconditions are now met: 80 cohort VCFs are on disk,
`examples/atlas_provenance.py --check` reports 18 claims and 43 artifacts with
no gaps, and the Keighley 2022 MIC table carries 83 isolates with censoring
flags and survey frames.

`examples/build_p_no_wt_input.py --frame national_survey` built 50 isolates and
18 call rows. The frozen script was then run unmodified, and it records this
plan's SHA-256 in its output.

**Result (n = 50), against the decision rule fixed in v1.18:**

| criterion | rule | observed | met |
|---|---|---|---|
| Freedman-Lane p | < 0.05 | **0.102** | no |
| bootstrap CI for the coefficient | excludes 0 | **[0.000, 2.857]** | no |
| delta-AIC (full - reduced) | < -2 | **-0.26** | no |
| LOIO CV RMSE | -- | 1.199 -> **1.088** | n/a |

`primary_positive_rule: False`. The secondary comparison against summed allele
fraction was null as well: p = 0.471, delta-AIC +1.58, RMSE 1.082 -> 1.108.

**So both registered arms are now null, and v1.18's registered null branch is
what the manuscript reports.** No threshold was moved and no predictor was
redefined after seeing this; the rule above is the one frozen in v1.18.

**But the two arms fail differently, and that distinction is the finding.** On
albicans the increment was wrong-signed by AIC (+1.24) and *cost* out-of-sample
accuracy (RMSE 2.1430 -> 2.1447). Here the point estimate is positive, AIC
moves the right way, and leave-one-isolate-out RMSE **improves by 9.3%**
(1.199 -> 1.088). The result still misses every pre-committed bar, and it must
be reported as a null -- but it is a null that points the same way the model
does, rather than against it.

**The honest reason it misses is power, and it was already quantified.**
`data/validation/p_no_wt_power_sensitivity.json` records, for the albicans arm,
`r2_of_p_no_wt_on_binary = 0.886`, Pearson 0.941 and a variance inflation
factor of 8.76: `p_no_wt` is very nearly a rescaling of the zygosity-blind
count, because the mean absolute difference in copies is 0.080. The minimum
detectable effect at 80% power was 4.42 against an observed 1.26 -- the
3.5-fold underpowering already recorded in the paper. The tropicalis frame has
the same problem from the other direction: **only 2 of its 50 isolates carry a
matched resistance call at all**, so 48 rows sit at zero on both predictors and
two isolates carry the entire increment.

That is a cohort limitation, not a model result. Testing whether zygosity
improves MIC prediction needs isolates that actually differ in zygosity at
resistance sites, and neither available cohort supplies them in quantity. That
is the thing to say in the paper, and the thing a future cohort would have to
fix. Nothing here licenses re-running either arm on a different frame.

**Kernel syntax error, mine.** The PacBio repush died in 8 minutes on
`SyntaxError`. My own patch had written
`sh(f"{CR} python -c "import ... print('...', c.__name__)"")` -- nested
unescaped double quotes, because the `\"` in the patching heredoc collapsed to
a bare quote. I had "verified" the rebuilt kernel by checking that expected
substrings were present, which they were. Substring presence is not syntax:
the MIC kernels earlier the same day were checked with `ast.parse` and that
check would have caught this in a second. The kernel now parses under
`ast.parse` before any push, and that is the check that belongs in every
kernel build.

### 2026-12-24 — the tropicalis null is written into both manuscripts

`manuscript/bioinformatics_draft.md` claimed the *C. tropicalis* survey cohort
"was still being called and remains unanalysed" and that the endpoint failed
"in the one cohort that could be tested". Both statements are now false, and
the passage understated the registration: v1.18 named the tropicalis frame as
the **primary** and the matched-substitution set as the secondary, so the arm
that had been reported was the secondary one.

The section now reports both arms, with every figure checked against
`data/validation/p_no_wt_predicts_mic_ctropicalis.json` before being written:
p = 0.102, bootstrap CI 0.000-2.857, delta-AIC -0.26, LOIO RMSE 1.199 -> 1.088,
secondary p = 0.471 and delta-AIC +1.58.

Three things the new text is careful about.

**The 9.3% improvement in cross-validated error is reported and explicitly
not claimed.** It would have been easy to leave it out, since it is the one
number in either arm that favours the endpoint and the registered rule refused
the result anyway. Omitting it would have meant reporting only the arms that
failed in the expected direction. The text states it and then says in the same
paragraph that a nominal p of 0.102 and an interval touching zero are what they
are.

**The unfavourable isolate is named.** Of the two isolates in the frame that
carry any matched resistance call, SRR20760377 holds the highest MIC in the
cohort (log2 = 8) while being the more buffered of the pair
(P(no wild-type copy) = 0.316 against a binary count of 2), so the endpoint
would have ranked the frame's most resistant isolate below a presence-based
call. With two informative points no mechanism is read into that -- and the
text declines to read one into the favourable isolate either, which is the
same restraint applied in both directions.

**The two frames are shown to fail for opposite reasons.** A cohort assembled
around resistant isolates saturates with homozygous calls where the posterior
is 1 and the method reduces to counting; a national-survey frame is dominated
by isolates carrying no resistance call at all, where both predictors are
zero. The mean absolute difference between the predictors is 0.080 copies in
the first and 0.034 in the second. Neither supplies isolates that *differ* in
zygosity at resistance sites. That is a selection criterion, and enlarging
either frame does not meet it. The endpoint is reported as unidentified in
these cohorts rather than refuted.

`ploscompbiol_software_draft.md` §4.1 summarised the null as a single n = 25
test; it now names both arms and their opposite directions of failure.

**Housekeeping.** The four generated `kaggle/mic_benchmark_*` notebooks were
removed. They implement the registration retracted earlier today, they are
regenerable from `kaggle/make_mic_benchmark_kernels.py`, which is kept, and
they carried four lint findings that would have turned the `ruff check .` gate
red. Generated kernels for a withdrawn registration should not sit in the tree.

**Not mine, still red.** `tests/test_vendored_python_matches.py` fails twice
over: its own parity assertion (the vendored copy under `r/` is stale against
today's `src/` changes and wants a `tools/vendor_python_for_r.py` run) and
`test_python_floor_is_honoured.py`, because that file imports `tomllib`, which
needs 3.11 against this package's 3.10 floor. Both belong to the parallel
session that owns the R surface. Everything else passes: 1,275 tests, `mypy
src` clean over 42 files, `ruff check .` clean, provenance with no gaps.

## Discordance-selected call-level cohort, v1.23 — registered before the fit

**Why this section exists.** v1.18 and v1.19 both failed for the same
structural reason, from opposite directions: a cohort assembled around
resistant isolates saturates with homozygous calls, where P(no wild-type copy)
equals the count and the increment is unidentified; a national-survey frame is
dominated by isolates with no resistance call at all, where both predictors
are zero. v1.19 already names the remedy -- the increment "is identified at the
level of individual calls, where a heterozygous call's P(no WT) sits below 1"
-- and already fixes the threshold: it declares itself not evaluable with
"fewer than 3 heterozygous calls with P(no WT) < 0.95". This section assembles
a cohort on exactly that pre-existing criterion instead of on provenance.

**What was known when this was registered. Stated, not hidden, and it makes
this registration weaker than v1.18's or v1.19's.** Before writing this
section I scanned every VCF in the working tree and counted the calls meeting
v1.19's criterion. I therefore knew, at registration:

- 162 distinct isolates carry 157 matched resistance calls with an assessed
  P(no wild-type copy); 55 of those calls are heterozygous, and **all 55 are
  discordant** (P < 0.95). They sit in 33 isolates and every one is in ERG11.
- Of those 33, thirteen also carry a Ford et al. 2015 E-test fluconazole MIC:
  17 discordant calls across 8 patients, 1 to 3 calls per isolate, MICs from
  0.125 to 256 ug/mL (11 log2 units), 8 resistant and 5 susceptible by the
  CLSI breakpoint.
- On those 17 calls P(no wild-type copy) runs from 0.0000 to 0.2618 with a mean
  of 0.0544.

**I have not fitted any model, computed any correlation between P(no wild-type
copy) and MIC on this cohort, or inspected any association.** What I have seen
is the marginal distribution of each variable and the cohort's size. That is
enough to know the design is evaluable and not enough to know its answer, but
it is more than v1.18 knew about its cohorts, and a reader should discount this
section accordingly. The selection criterion itself is not new or tuned: it is
v1.19's, fixed on 2026-12-20, and this cohort is its mechanical consequence.

**The strongest version of this test is not this one.** A cohort selected on
discordance and registered by someone who has already seen its MICs is weaker
evidence than the same design run blind on an independent cohort. This section
is registered as the available test, not the ideal one, and if it comes out
positive that distinction must be carried into the manuscript rather than
dropped.

**Cohort.** The 13 isolates above: a matched resistance call meeting v1.19's
discordance criterion, and a Ford et al. 2015 E-test fluconazole MIC. VCFs are
those already called in `data/validation/kaggle_batch2`, `kaggle_batch3` and
`data/batch4`. Serial isolates within a patient are not independent; inference
is clustered by patient, not by isolate, which is stricter than v1.19's
isolate clustering and is the correct unit here because Ford's series are
within-host.

**Unit and model.** v1.19's, unchanged -- one row per matched resistance call
with an assessed P(no WT), the isolate's log2 MIC repeated across its calls:

- reduced: `log2_mic ~ 1 + hard_het`
- full: `log2_mic ~ 1 + hard_het + p_no_wt_call`

Because every call in this cohort is heterozygous by construction, `hard_het`
is constant and the reduced model collapses to an intercept. **That is stated
now, before the fit, because it changes what the test means**: it is no longer
"does P(no WT) add to a hard genotype call" but "does P(no WT) explain MIC
among calls a hard genotype call cannot distinguish at all". That is the
question the selection was designed to ask, and the reduced model is the
intercept-only fit rather than a zygosity-blind comparator.

**Inference.** Freedman-Lane permutation (10,000, seed 20261224) sign-flipping
reduced-model residuals at the **patient** level; patient bootstrap (10,000)
for the increment coefficient's 95% CI; delta-AIC from the unclustered fits,
reported with the caveat that AIC ignores clustering.

**Decision rule, fixed now.**

- *Positive:* Freedman-Lane p < 0.05, bootstrap CI for the increment excludes
  zero, and delta-AIC < -2. All three, as in v1.18 and v1.19.
- *Null branch, registered in advance:* report that P(no wild-type copy) does
  not explain MIC among discordant calls either -- which, given that this
  cohort was selected to maximise the identifying variation, would be the
  strongest negative available and would close the prediction question for
  this instrument on public data.
- *Not evaluable:* fewer than 10 isolates, fewer than 3 discordant calls, or
  fewer than 3 patients.

**Pre-committed reporting.** The per-call table is published whatever the
result. Eight of these thirteen isolates measured resistant while carrying a
strongly buffered ERG11 call (mean P(no WT) = 0.054), so a null here is
informative about mechanism: it would indicate resistance arriving by routes
this panel does not capture, which is a statement about the panel and not only
about zygosity. That reading is registered now so it cannot be assembled after
the fact.

### 2026-12-24 — v1.23 ran and is null, and the reason is the panel, not the model

The discordance-selected cohort was assembled on v1.19's criterion, registered
before the fit in the section above, and run with machinery smoke-tested first:
on synthetic data with a true increment of 12 the test returns p = 0.0060,
delta-AIC = -5.51 and a CI of [7.12, 24.81]; under a true null over 30 runs it
gives mean p = 0.481 with no rejections, and it refuses an undersized cohort.
So the test can find an effect and does not manufacture one.

**Result (17 calls, 13 isolates, 8 patients), against the rule fixed before
the fit:**

| criterion | rule | observed | met |
|---|---|---|---|
| Freedman-Lane p (patient sign-flip) | < 0.05 | **0.236** | no |
| bootstrap CI lower bound | > 0 | **-149046.8** | no |
| delta-AIC | < -2 | **+1.13** | no |

`positive_by_rule: False`, and the increment coefficient is **-9.07** with a
cluster-robust SE of 7.36 -- negative, which is the opposite of what buffering
predicts, and under one and a half standard errors from zero. This is the
registered null branch and it is reported as such, point estimate included.

**Why even this cohort could not identify the increment.** Selecting on
"heterozygous with P(no WT) < 0.95" was supposed to supply spread in the
predictor. It did not. The 17 calls sit at:

    0.000 x9, 0.001, 0.053 x4, 0.190, 0.262 x2

Ten of seventeen are essentially zero, three exceed 0.10 and **none exceeds
0.30** (sd = 0.0887). Meanwhile the outcome swings 11 log2 units. At the single
value P = 0.000 the MICs are 0.125, 1.5, 2, 4, 96, 96, 128, 256 and 256. A
predictor that is nearly constant cannot explain an outcome that varies that
much, which is what the bootstrap interval of roughly -149,000 to +95,000 is
saying: the increment is not weakly estimated, it is barely estimated at all.
The criterion that v1.19 fixed to guarantee identification turns out to select
calls clustered near zero rather than spread across the unit interval.

**The mechanistic reading, and it is about curation.** The cohort's calls are
dominated by ERG11 substitutions that the manuscript already identifies as
common polymorphisms rather than resistance mutations. K128T and D116E
(P = 0.053, patient 7) carry MICs of 0.25 and 0.75 -- susceptible. V437I
appears at 0.125, 1.5, 4, 96 and 96, which is no gradient at all. F126L
accounts for the three highest MICs, 256, 256 and 128. So the selection
assembled a set in which the heterozygous calls are largely benign
polymorphisms and the resistance signal sits elsewhere, and the negative point
estimate is driven by susceptible polymorphism carriers holding the higher
P(no WT) values while the high-MIC F126L calls sit at zero.

v1.23 registered in advance that a null here would indicate resistance
arriving by routes this panel does not capture. That reading survives, with
one correction the data forces: the problem is not only routes the panel
misses but entries the panel includes. A panel that matches K128T and D116E
alongside F126L cannot separate buffering from benignity, because the
heterozygous calls it finds are mostly the benign ones. **Three registered
tests of the prediction endpoint have now returned null, and all three failed
for a reason upstream of the model: v1.18's cohorts had no identifying
variation, and v1.23's identifying variation is concentrated in polymorphisms.**

What this does not say: it does not refute buffering, which the annotation
result supports with an evidence-strength gradient (rho = 0.301, permutation
p = 0.0002, isolate-clustered). It says that fluconazole MIC prediction from a
curated-panel genotype is not where this instrument earns its keep, on any
public cohort reachable from here. The registered conclusion stands: this is an
annotation-correctness instrument.

**Pre-committed publication honoured:** the per-call table is committed as
`data/validation/discordance_cohort_calls.tsv` whatever the result, and the
result as `data/validation/discordance_cohort.json`.

### 2026-12-24 — three guards caught three real mistakes in the v1.23 change

The CI gate refused the registration commit, and each refusal was correct.

**The version number collided.** The new section was written as v1.22, which
already exists: "Dominance class and zygosity, v1.22", registered 2026-12-23.
`tests/test_multiplicity_table.py` caught it indirectly by counting
test-bearing sections (29 against a pinned 28). Renumbered to v1.23 throughout
the section, its log entries and `examples/p_no_wt_discordance_cohort.py`; the
existing v1.22 was not touched. The plan header, which still read 1.21 while
v1.22 existed, now reads 1.23.

**The multiplicity table silently misfiled the new section, and the reason is
a latent bug.** `examples/multiplicity_table.py` assigns families by substring
match, first match wins. `"v1.2"` is a substring of `"v1.23"`, so the new
section was filed under the v1.2 "Probabilistic buffering sensitivity" family
with correction "outside BH (sensitivity)" -- wrong on both counts, since
v1.23 is a standalone registered primary in the same lineage as v1.18 and
v1.19. It now carries an explicit entry, "Bridge B (P(no WT) vs binary/AF)",
"single cohort primary; no correction", placed ahead of the single-digit keys,
with a comment recording why the ordering matters. Regenerating the table
changed exactly one row, which was checked by diff. **The bug remains live for
any future v1.3x or v1.4x**, and the comment says so; the ordering fix is a
patch, not a cure.

**The per-call table was never actually committed.** `.gitignore:15` ignores
`*.tsv`, so the earlier `git add -A` skipped
`data/validation/discordance_cohort_calls.tsv` without complaint, and
`tests/test_report_manifests_are_tracked.py` caught that the plan names a
table that is not tracked. v1.23 pre-committed to publishing that table
whatever the result, so it is now tracked with `git add -f`. Had the guard not
existed, the registration would have promised an artifact the repository
silently withheld.

Re-running the analysis against the amended plan reproduces it exactly --
p = 0.2364, delta-AIC = +1.13, coefficient -9.0687, `positive_by_rule` false --
which is what a fixed seed should do and is worth stating, since the plan SHA
recorded in the output changed when the header did.

### 2026-12-24 — het-l landed: the divergent isolate is the one ONT calls worst

`mycoamr-ont-het-calling-benchmark-l` finished on CHN1 (SAMN17317142), the
reinstated isolate, on the matched `r1041_e82_400bps_sup_v500` model:
precision 0.953, recall 0.8355, **F1 0.8904** against 100,758 Illumina het
SNVs, with 84,180 true positives, 4,155 false positives and 16,578 false
negatives. The pre-committed unlock threshold is 0.9 and the partial band is
[0.75, 0.9), so the recorded verdict is **PARTIAL, not unlocked** -- and the
threshold was not moved to accommodate it.

| isolate | F1 | precision | recall |
|---|---|---|---|
| SAMN53807993 | 0.9253 | 0.9324 | 0.9182 |
| SAMN53807991 | 0.9243 | 0.9291 | 0.9195 |
| SAMN53807987 | 0.9196 | 0.9288 | 0.9107 |
| **SAMN17317142 (CHN1)** | **0.8904** | 0.9530 | 0.8355 |
| SAMN53807988 | 0.8449 | 0.9165 | 0.7837 |

Three of five clear the bar; CHN1 sits fourth. The shortfall is **recall**
again, as it was for SAMN53807988 -- precision is the highest in the series at
0.953, so ONT is not inventing heterozygous sites, it is missing them. CHN1
carries the most het sites of any isolate measured here, so missing 16,578 of
them is a larger absolute loss than any other isolate's.

**This matters for where CHN1's trans prior came from, and the honest reading
is narrower than it first looks.** CHN1 is the isolate whose adjacent trans
prior is 0.272 rather than 0.042, so a weakness in calling its heterozygous
sites is worth taking seriously. But the phase measurement does not depend on
ONT het calling: the design has **Illumina define the het sites** and ONT
resolve phase at them, and the 0.272 figure was reproduced from archive at
0.2717 against a recorded 0.2717 with a resolved fraction of 0.9499. The het
F1 reported here is a property of calling het sites *from ONT alone*, which
the plateau measurement never does. The result therefore constrains what ONT
can be used for on a divergent background -- not a drop-in substitute for
Illumina site definition -- without undermining the plateau.

The standing caveat is unchanged and is recorded in the artifact: Clair3's
models are trained on human data, and *C. albicans* heterozygous density is
far above human, so a low score may reflect model domain rather than data
quality. That applies most strongly to the most divergent isolate, which is
this one, and it is a reason not to read 0.8904 as a statement about ONT
chemistry.

### 2026-12-24 — the v1.23 null is written into both manuscripts

The MIC section of `bioinformatics_draft.md` now carries all three registered
tests. Placement matters: the paragraph that specifies what a cohort would need
is immediately followed by the attempt to build it, so a reader sees the
specification and its test together rather than finding the third null
appended as an afterthought.

Every figure was checked against `discordance_cohort.json` and
`discordance_cohort_calls.tsv` before being written: p = 0.236, delta-AIC
+1.13, coefficient -9.07, cluster-robust SE 7.36, 17 calls over 13 isolates and
8 patients, 10,000 bootstrap resamples, posterior sd 0.0887 with a maximum of
0.262 and none above 0.30, and the mutation tally V437I x5, D116E x3, F126L x3,
K128T x2.

Two things the new text does deliberately.

**It states the negative coefficient rather than only the p-value.** The
increment came out at -9.07, the opposite of the direction buffering predicts.
Reporting p = 0.236 alone would have been true and would have hidden that, so
the sign is in the text with its standard error beside it, and the bootstrap
interval of roughly -149,000 to +95,000 is given as the actual result -- the
increment is barely estimated, not weakly estimated.

**It carries the registration's own weakness into the paper.** v1.23 was
specified by someone who had already seen the cohort's marginal MICs, and the
manuscript says so in the same breath as the result rather than leaving the
disclosure in the plan where a reader would not find it. The consequence of
selection -- every call heterozygous, so `hard_het` is constant and the reduced
model is an intercept -- is stated there too.

**The earlier framing was corrected rather than left to drift.** The section
opened "It does not, in either cohort registered for the test", which was true
when two tests existed and understates three; it now reads "in three registered
tests across two registrations". The v1.18-specific sentences were left alone,
because "both registered arms" is still correct about v1.18.

The conclusion is rewritten as a finding instead of a concession: on public
data this is an annotation-correctness instrument, not a phenotype-prediction
one. That is what the evidence supports -- the annotation claim has an
evidence-strength gradient at rho = 0.301 and permutation p = 0.0002, and the
prediction claim has three nulls -- and it is a stronger paper than one that
keeps presenting prediction as an open question it has now tested three times.
The sentence "a question still open, not one answered in the negative" was
dropped, because after three tests it is neither: the question is answered for
public cohorts and unanswerable for the cohort that would settle it.

`ploscompbiol_software_draft.md` §4.1 gained the third arm with the same
framing.

### 2026-12-24 — the Original Paper's abstract now leads with findings

The paper is an Original Paper, not a software paper, and the abstract did not
read like one. It opened "mycoamr is an importable Python/R library that
annotates called variants...", with Summary / Motivation / Results headings and
the library as the grammatical subject throughout. That is an application-note
shape: the tool is the subject and the science is its validation.

Restructured so the findings are the subject and the library is the method that
produced them. Four findings lead, in this order: the prevalence of a surviving
wild-type copy where presence-based annotation reports none, with its
evidence-strength gradient; the spatial concentration of LOH with its
*C. tropicalis* non-replication; the 6.4-fold strain dependence of the trans
prior; and the three pre-registered prediction nulls. The method and its
synthetic validation follow as a section rather than opening the piece.

**A figure was clarified rather than copied.** The old abstract read "787
concentrated windows against null means of 1160-1309 with them excluded",
which states a number *lower* than its null while claiming more concentration
than chance -- correct, but it reads as a contradiction. Checking the artifacts
resolved it: `atlas_negative_controls_A10k_net_of_mappability_suspects.json`
records `recurrence_permutation.observed = 787` against `null_median = 1309.0`
at p = 0.0002, and the pre-exclusion run
(`atlas_negative_controls_A10k.json`) records 814 against 1367. Fewer distinct
windows than chance *is* the signature of concentration, because the same
observations are packed into less of the genome. The abstract now says so in
those words and cites the post-exclusion figures, which are the ones that
support the "survives removal of the rDNA arm" claim.

**What was added.** Today's three prediction nulls and the strain-dependence
result were absent from the abstract entirely. Both are now stated, the nulls
with all three p-values (0.419, 0.102, 0.236) and the explicit note that they
fail upstream of the model and are therefore nulls about available cohorts
rather than evidence that a surviving wild-type copy is inert.

**What was kept.** Every caveat the old abstract carried: the discovery-bias
confound in the evidence gradient, the rDNA arm quantified by us rather than
left for a reader, the *C. tropicalis* non-replication at Holm p = 1.0 with no
cross-species claim, and the serial-cohort null. The conclusion states the
annotation-correctness framing as the finding.

Every figure was re-checked against its artifact before being written, and the
three prediction p-values against their three JSON files.

**On venue, since it informed this.** PLOS Computational Biology's Software
section asks for "the potential to be widely adopted", not demonstrated
adoption, and it does publish first-release tools -- htrSPRanalysis (2026)
states that its first version implements only the Langmuir 1:1 binding model,
and AgentBasedModeling.jl, CoDaLoMic, agentBayes and ClusterApp are all 2026
package announcements. So the premise that a new tool cannot be published there
is not correct. The research-paper decision still stands, for the better
reason: the findings do not depend on adoption, and a research paper is what
creates the adoption a software paper would later need. All PLOS articles
require a presubmission inquiry in any case, which is the cheap way to settle
it. `ploscompbiol_software_draft.md` is kept but no longer synced.

### 2026-12-24 — FDAARGOS_656: the platform control fired, and the arm closes

`make_pacbio_phase_kernel.py` stated before the run that PacBio Sequel is CLR
chemistry with a different error profile, that the step-1 unresolved fraction
is the control for that confound, that the seven plateau isolates sit at
0.038-0.044, and that a high value means "platform and genome cannot be
separated and the run says nothing about generality ... reported as such rather
than worked around".

**The observed step-1 unresolved fraction is 1.000.** The control fired. By the
rule set before the run, FDAARGOS_656 says nothing about whether the 0.272
trans prior generalises, and this is recorded as that outcome rather than
reinterpreted.

Attempt 5 ran correctly end to end -- rc=0 throughout, mycoamr 1.0.0, pysam
0.24.1, `mycoamr.zygosity.calibrate` imported, 319.8x depth subsampled to
35.4x, 73,272 het sites from the matched Illumina run. The two faults that
killed attempts 3 and 4 (the calibrate regression, then my own quote-nesting
bug in the patch for it) did not recur.

The result: 0 resolved of 2,321,798 pair observations, flat at 100%
insufficient across every distance band from 1 bp to 20 kb, with **zero
ambiguous anywhere**. `_classify()` returns "insufficient" when
cis+trans < min_reads and "ambiguous" only when enough reads were counted but
disagreed, so zero ambiguous means no pair ever had five reads reach the
tally -- not that reads were counted and conflicted. Read length is excluded:
insufficiency does not rise with distance, and 12,176 pairs <=5 bp apart, which
a single 6.7 kb read spans trivially, are insufficient at the same 100%.

**What the output file cannot settle.** Two causes give an identical signature:
every base filtered by `--min-base-qual 10` so nothing entered the tally, or
the pileup reading nothing from that BAM structurally. The JSON holds only four
outcome counts per (distance, steps) bin -- no per-read or per-site detail --
and the BAM lived in Kaggle's ephemeral /tmp. An earlier note in this session
claimed CLR "cannot clear the quality gate" as established; it was not, and
that claim is withdrawn here.

**A separate diagnostic kernel, not a measurement.**
`kaggle/make_pacbio_basequal_diagnostic.py` builds
`mycoamr-pacbio-basequal-diagnostic` with `min_base_qual=0`, flagstat, a
non-placeholder base-quality fraction, and the same het sites piled up at
`-Q 10` and `-Q 0` one parameter apart. Its outputs are renamed
(`basequal_diagnostic_*`) and its banner states that it cannot feed the
trans-prior endpoint. It is for the library: if the gate is the cause, then
`measure_trans_prior` silently converts wholly-rejected input into millions of
"insufficient" rows instead of reporting that it rejected everything, and that
wants a diagnostic of its own. If read counts stay zero with the gate off, the
fault is upstream of quality filtering. Neither answer revives the isolate.

**Data availability, stated correctly.** Across ENA's *C. albicans* PacBio
holdings the two requirements are mutually exclusive: the runs with a matched
Illumina partner (Sequel/RS, CLR) are the ones whose chemistry the pipeline
cannot read at registered thresholds, and the HiFi-capable runs
(Revio SRR32357977/SRR32357978, Sequel II SRR30225897/SRR23724250) have no
Illumina run on the same sample. The 6.4-fold strain dependence therefore
stands as a two-isolate measurement with its generality explicitly
unestablished, not pending.

**MycoSNP attempt 5** returned `INCONCLUSIVE: no genotypes were read at all`,
nine VCF paths all reporting `total_calls: 0`, with no abort in the log. The
VCFs lived under Kaggle's /tmp and did not come back in the kernel output, so
nothing is salvageable from it.

### 2026-12-24 — the search for a fourth MIC cohort, and why it ends here

Asked whether a prediction cohort could still be assembled, three routes were
checked and all three close.

**1. Structured susceptibility metadata: closed in both archives.** ENA was
already known to carry none. NCBI BioSample is a separate store and had not
been checked. It returns 431 *C. albicans* samples matching fluconazole, which
looks promising until the attributes are read: across 300 fetched samples the
only drug-related fields are `drug_concentrations` (6 samples, every one
reading `FLC 2 ug/mL` -- the experimental exposure concentration, not a
measured MIC) and `phenotype` (4 samples, reading `small colony` or `large
colony`). Two mentions of "MIC" as an attribute value in 300 samples; the 431
hits are 53 titles and abstracts that say "fluconazole". No structured
susceptibility data exists in either archive.

**2. The AAC 2017 SENTRY surveillance collection: no deposited reads.**
Castanheira *et al.*, AAC 61(10):e00906-17, sequenced five
fluconazole-nonsusceptible *C. albicans* isolates out of 1,310 tested. The
full text contains no accession of any kind -- no SRR, PRJNA, PRJEB, SAMN,
BioProject, BioSample or GenBank identifier, and no data-availability or
deposition statement. From the other direction, none of ENA's 646
*C. albicans* studies mentions SENTRY, JMI Laboratories or Castanheira. The
reads were never deposited. Even had they been, the set is five isolates all
drawn from the nonsusceptible tail, so the outcome has no variance and no
model can be fitted to it.

**What the paper does give, and it is worth citing.** Its abstract reports
zygosity directly: "Gain-of-function, Erg11 heterozygous, and Erg3 homozygous
mutations were observed in 1 isolate each." An independent surveillance
program, with no interest in this question, recorded zygosity at resistance
loci and found both states among five resistant isolates. That is supporting
context for why the quantity is worth annotating, not a benchmark.

**3. The catheter-biofilm cohort (mBio 2026) is unsuitable by design.** Its
isolates test fluconazole-susceptible by standard methods and resistant when
grown in urine, so MIC is not a stable property of the genotype in that
collection and cannot serve as the outcome.

**Conclusion.** The only route that has ever produced a cohort is mining a
paper's own MIC table and joining it to deposited reads by strain name, which
is how the Ford 2015 set exists. Three registered tests have now been run on
the cohorts reachable that way, and all three returned null. The prediction
endpoint stands closed on public data, and the manuscript states it as such.

**On the submission.** The draft already carries four benchmarks: against
presence-only representations (chance ~0.50 against 0.98-1.00), against hard
thresholds (9-17% of hom-alt sites missed at depth >=30), against orthogonal
callers (ECE 0.006), and against Illumina truth for heterozygous calling
(F1 0.89-0.93 across five isolates). What is absent is a *phenotype*
prediction benchmark that succeeds, which is a different thing and is not
required of an original research paper. Claiming a prediction result the data
cannot support, or omitting the three nulls, is the failure mode that would
actually cost the submission.

### 2026-12-24 — equivalence bounds for the three MIC nulls (post hoc)

PLOS Computational Biology's own "Ten simple rules for good research
practice" says never to report "no association" merely because a p-value
exceeds 0.05, and names equivalence testing or a Bayesian analysis as the
way to support a claim of invariance. The draft's MIC section opened with
a flat "It does not", 28 lines before its own nuance arrived, and the
abstract's finding (iv) read "does not improve ... prediction". Both were
assertions of absence resting on p = 0.419, 0.102 and 0.236.

**What was already there, and is better than TOST for the purpose.**
`examples/p_no_wt_power_sensitivity.py` simulates under the registered
alternative while holding the real design matrix, and reports 80% power
only at b2 = 4.4 against an observed 1.26, calibrated at 4.5% against a
nominal 5%. That answers the design-side question: what the cohort could
have detected. It was already labelled post hoc and already said the result
"does not establish that P(no wild-type copy) is uninformative".

**What was missing.** The data-side question: what the estimates exclude.
`examples/p_no_wt_equivalence.py` now answers it, with the bound fixed as
one two-fold dilution step (|b2| = 1.0 on log2(MIC)) on the argument that
broth microdilution reports in two-fold steps, so an increment below one
step is beneath the granularity of the measurement it would improve. That
argument does not depend on the observed values, but the bound was set
knowing them, so the analysis is post hoc and is labelled as such in the
artifact, the script's docstring and the manuscript.

**Result: 0 of 5 arms support equivalence.** The *C. albicans* primary's
interval runs [0.116, 2.2e6], its secondary [-53.2, 19.0], the
*C. tropicalis* primary [0.000, 2.857], its secondary [0.000, 2.867], and
the pooled discordance cohort [-1.49e5, 9.5e4]. Every one reaches past the
bound, most by orders of magnitude. The first and last are so wide that
they say the parameter is barely identified at all, which the draft had
already observed in prose for the discordance cohort ("not weakly
estimated, it is barely estimated at all") and which the *C. albicans*
collinearity analysis predicts (R^2 0.886 on the binary count, VIF 8.8).

This is the unfavourable one of the two possible outcomes. Had the
intervals come back tight, the paper could have claimed absence within a
stated margin, which would have been stronger than a null. They did not,
so the claim is the weaker and correct one: no improvement was detected,
and these cohorts could not have detected one of reportable size. The
abstract and the section opening now say that instead of asserting
absence. Nothing else was changed, and no threshold was moved.

### 2026-12-24 — how other groups built MIC cohorts, and a candidate that exists

Asked how published work assembled MIC-plus-sequence cohorts when the
archives carry no structured susceptibility metadata. The answer is that
they publish the MIC table in the paper and deposit the reads separately,
so the join is by strain name -- the Ford 2015 route. One such cohort was
found, and it is the first viable candidate this project has located.

**Zhai / Butler lab, *C. parapsilosis*, AAC 2024;68(6):e01619-23.**
42 isolates, 35 fluconazole-resistant (MIC >= 8 µg/mL) and 7 susceptible
(MIC <= 2). Per-isolate fluconazole MICs are in main Table 1, not a
supplement, with named values (Cp37 = 256, CDC317 = 64). Reads verified
present in ENA: PRJNA1053316 holds 39 paired Illumina WGS runs with
aliases CP1-CP40, alongside 120 RNA-seq runs; PRJNA1031570 holds 2 ONT
runs (CDC317, CP14). 47 distinct Cp-series strains across six studies.
Verified 2026-12-24 by ENA filereport, not inferred from the paper.

**Why it is interesting beyond being available.** Their GWAS Methods state
verbatim that "both heterozygous and homozygous variants treated as
present" -- zygosity collapsed, which is the practice this library exists
to question. Table 1 nonetheless records zygosity ("Homozygous variants
are shown in bold"), and the text says "The Y132F substitution is
heterozygous in CDC317 and in Cp4, and homozygous in the other 12." So the
information was in hand and discarded at the association step. LOH is not
discussed in either version of the paper.

**And their GWAS returned null.** Verbatim from the preprint: "The GWAS
analysis did not identify any significant associations below the
Bonferroni-corrected p-value threshold of 6.7 x 10-6", over 7,462
variants; the AAC version reports "a potential, though not statistically
significant, association between fluconazole resistance and CDR1B". The
authors attribute it to sample size and to "groups of highly related
strains from persistent clinical lineages, which reduces the effective
sample size" -- the same structural cause this project's own nulls have.

**That is also the answer to the venue question.** A respected journal
published a phenotype-association null on 42 isolates with that
explanation. Publishing a registered null is not disqualifying.

**What this is not.** It is not a fourth registered endpoint and must not
be reported as one. Any analysis here would be new work, prospectively
registered before the reads are touched, in a third species, on a cohort
whose own authors found nothing and explained why. The 35:7 imbalance and
the clonality both cut against it, and a zygosity-aware reanalysis can
return null for exactly the reasons theirs did. The hypothesis is clean
and falsifiable -- does zygosity-aware annotation recover association
where presence-collapsed annotation found none -- and the null branch has
to be written before anything is downloaded.

**Caveats on the source.** The MIC values and Methods quotes come from a
subagent's fetch of both the preprint and the AAC version, which disagree
in places; the Discussion, Methods and Data Availability text was
summarised rather than read verbatim. Table 1 must be read directly before
any value is used, and the AAC version cited in preference to the
preprint.

### 2026-12-24 — Table 1 read directly: the parapsilosis cohort closes too

Read before downloading anything, on the user's instruction, and it was
the right order: the cohort fails on the same structural ground as the
registered ones, and reading the table first cost one browser session
instead of a registration and a fourth null.

Table 1 of the AAC version (PMC11620501) holds 42 isolates. Footnote a
reads, verbatim: "Fluconazole MIC values (µg/mL, 24 h) and variants in
ERG11, MMR1, and TAC1 were described previously (18, 41). Underlined
mutations have been experimentally determined to increase fluconazole
resistance. **Homozygous variants are shown in bold.**" So zygosity is
recoverable from the table's own markup, and the MICs are inherited from
two earlier papers rather than measured here.

**Fourteen isolates carry ERG11 Y132F. Twelve are homozygous. Two are
heterozygous.** That is the whole of the zygosity variation at the one
locus that drives resistance in this collection, and it is n = 2 -- the
same failure the registered *C. albicans* and *C. tropicalis* cohorts
showed, and which the manuscript already describes as the nulls failing
upstream of the model.

**The direction is also wrong, for whatever n = 2 is worth.** Homozygous
Y132F carriers run 8, 16, 16, 16, 32, 32, 32, 32, 32, 32, 32 and 256
(median 32). The two heterozygotes are Cp4 at 16 and CDC317 at 64. They
bracket the homozygous distribution rather than sitting below it, and
CDC317 exceeds eleven of the twelve homozygotes. Buffering predicts the
opposite. Two isolates establish nothing either way, but this is recorded
because it does not favour the hypothesis and suppressing it would be the
precise failure this project has been guarding against all along.

**Conclusion.** No registration will be written against this cohort. The
read-first order is kept as the rule for any future candidate: locate the
zygosity variation at the driving locus in the paper's own table before
any accession is touched, because every cohort found so far has failed
at that step and none of them failed for want of reads.

**What it is still good for.** It remains the precedent recorded above --
a respected journal publishing a GWAS null on 42 isolates, attributed to
sample size and clonal lineages -- and it remains a clean example of
zygosity being recorded in a table and then discarded at the association
step ("both heterozygous and homozygous variants treated as present").
Both belong in the introduction as motivation. Neither is a benchmark.

### 2026-12-24 — a parallel search, and a second observation pointing the wrong way

Four searches were run in parallel over distinct slices of the literature:
serial within-patient series, non-*albicans* diploids, an inverted hunt for
published heterozygous resistance calls, and surveys/databases. Recorded
together because the useful result is not a cohort.

**The finding that matters most cuts against the hypothesis.**
García-Hernández *et al.*, *Mycoses* 2026 (doi 10.1111/myc.70161), sequenced
10 *C. parapsilosis* isolates from burn patients in Mexico. Eight are
heterozygous *ERG11* WT/Y132F with per-isolate fluconazole MICs of 16-64;
one, C1810, is homozygous Y132F/Y132F at **MIC 16** -- the lowest of the
set. Reads verified in ENA today: PRJNA1287628, runs SRR34405849-58, C1810
being SRR34405849. The authors state it plainly: "No clear correlation was
observed between ERG11 Y132F zygosity and azole resistance phenotypes".

That is the **second** independent observation in this direction. The first
was CDC317 in Bergin *et al.* (2024), heterozygous Y132F at MIC 64, above
eleven of the twelve homozygotes in that collection. Neither is strong: the
Mexican set has one homozygous comparator, nine of its ten isolates sit
within 200 SNPs of each other, *CDR1* I1287V and *UPC2* N455D co-vary
across all eight heterozygotes, and there are no susceptible controls.
Taken together they are weak evidence, but they are weak evidence pointing
one way, and it is not the way the buffering account predicts.

**This is consistent with the three registered nulls rather than at odds
with them.** The annotation finding -- that 14.6% of canonical resistance
calls retain a wild-type copy -- stands on its own and is unaffected. What
is accumulating is evidence that the MIC consequence of that retained copy,
in clinical isolates at the loci examined, is absent or small. The paper
should say so, and currently does not: its Discussion treats the nulls as
cohort limitations without noting that two independent collections show
heterozygous carriers at or above homozygous MICs.

**The genuinely useful find: the mechanism has experimental support this
manuscript does not cite.** Zero of the following appear in the draft:

| paper | what it reports |
|---|---|
| Coste *et al.* 2006, *Genetics* | hyperactive *TAC1* alleles "codominant with wild-type alleles", hyperactive "only when homozygous" |
| Heilmann *et al.* 2010, *AAC* | *UPC2* A643T raises MIC from one allele, "further elevated" from two |
| Hartuis *et al.* 2024, *AAC* | CRISPR het/hom series in *C. parapsilosis*, explicitly assessing "the influence of allelic dosage" |
| Kim TY *et al.* 2022, *AAC* | clinical *MRR1* S614P: heterozygous (n=2) MIC 16, homozygous (n=10) MIC 64 to >256 |
| Dunkel *et al.* 2008, *Mol Microbiol* | *MRR1* homozygosity selected under drug pressure |

This bears directly on the reviewer objection that the paper offers no
experimental validation. It does not need to: the allele swaps exist and
were done by others. **Every number above is an unverified search snippet
and none may enter the manuscript before being read from the source** --
when the Bergin quotes were checked earlier today, three of four proved
absent from the published version. Hartuis 2024 is the one to read first,
being CRISPR het/hom dosage in a diploid *Candida*.

**Cohorts found and their verdicts.** None is powered. Mexican burns set:
(a),(b),(c) all hold but n=1 homozygous comparator and near-clonal.
*C. tropicalis* J Fungi 2022 (PRJNA865384): reads, MICs and zygosity, about
one heterozygous carrier per mutation. Portuguese *C. parapsilosis*
(PRJEB64175, 18 runs): no heterozygous *ERG11* call, and the phylogeny
step "removed positions with heterozygous variants" -- another instance of
the practice the introduction now documents. Indian *C. tropicalis* mBio
2026 (PRJNA1334599, ~133 runs): ERG11 reported as "A395T/W", the IUPAC code
implying heterozygous calls that the paper never counts; zygosity there
could be re-called from reads, but per-isolate MICs sit in an unopened
supplement.

**Unsearched, for the record:** *C. dubliniensis* (one bioRxiv lead,
unopened), hemizygous *ERG11* (no hits by title or abstract), *ERG3*
heterozygous, allele-specific expression. Two agents reported their web
searches refused on content filters, so none of this is an exhaustive
negative.

### 2026-12-24 — the CHIF-NET cohort, and a gap in this project's own join

The fourth parallel search returned the strongest candidate yet, and the
useful part is that this project already found the paper and stopped one
step short of its data.

**Gong et al. 2023, *Microbiology Spectrum* 11(1):e0380722**
(doi 10.1128/spectrum.03807-22). 370 *C. albicans* isolates collected by
the CHIF-NET surveillance network across 33 Chinese cities, 2010-2016,
with CLSI broth-microdilution MICs for nine agents, reported in the
paper's Tables S1 and S2.

**Verified directly today, not quoted from the paper.** PRJNA689765
returns exactly **370 read runs**, every one *Candida albicans*, WGS,
Illumina, PAIRED, with F-prefixed sample aliases (F0182, F3320, F0426).
Median base count 2.25 Gb against a 14.3 Mb genome, so **median coverage
about 157x** -- the deepest cohort this project has looked at, and far
above what confident allele-fraction work needs.

**The gap.** All 370 runs are already referenced in this repository, and
SRR13587521 is already processed in `data/atlas_d3` with windows computed,
so the pipeline demonstrably runs on them. But the route taken on
15 December was the FungAMR-to-ENA join, which matched **16** of Gong's
F-codes (`STRATEGY.md`: "Gong 2023's 16 F-codes in PRJNA689765 — same
paper as the FungAMR rows, invisible to strain-field-only joining"). The
join reached FungAMR's curated subset of the paper. It never reached the
paper's own supplementary tables, which carry the other 354.

That is the Ford 2015 route -- mine the paper's table, join to reads by
strain label -- applied successfully before and not applied here.

**Status of the tables: not yet read.** ASM returns 403 to direct
requests. Europe PMC's supplementaryFiles endpoint for PMC9927326 serves a
zip that truncates; three retries produced 61 KB and 2 MB fragments,
neither a valid archive. Until those tables are read, it is unknown
whether they hold numeric per-isolate MICs and whether their identifiers
join to the F-coded sample aliases. **No claim about this cohort should be
made until they are**, by the rule adopted earlier today: read the table
before touching an accession.

**What would still have to be true, and may not be.** Gong reports no
zygosity at resistance loci -- their LOH analysis is genome-wide -- so
zygosity would have to be called from the reads for all 370, which is a
substantial compute job and the largest this project would have attempted.
More importantly, a surveillance collection assembled from invasive
isolates is enriched for exactly the saturated homozygous calls that made
the earlier cohorts unusable, and nothing yet shows this one differs. The
honest expectation is that it fails on the same step, at a larger n.

**Also from that search, lower priority.** Fan et al. 2023 *Nat Commun*
(doi 10.1038/s41467-023-43380-2), 448 new *C. tropicalis* genomes,
PRJNA946688, 459 ENA runs, fluconazole MICs discussed and isolate lists in
Supplementary Data 1-2, unopened. A follow-up CHIF-NET *C. tropicalis*
paper states 104/104 heterozygous isolates lacked LOH against 6/7
homozygous isolates showing it, which is a zygosity observation worth
reading, but its new reads (PRJNA1452242) return zero runs in ENA.

**Databases: nothing usable.** MARDy 2.0 is described as under
development, FunResDB is single-gene *A. fumigatus* with categorical
phenotypes, Omni-ARMD and CABBAGE are bacterial, and no "1000 genomes"
resource exists for pathogenic fungi. One review reports MIC data present
in only about 141 of 306 human fungal-AMR mutational records. No UK HSA or
ECDC surveillance was found releasing per-isolate MICs beside reads.

### 2026-12-24 — Table S1 read: the CHIF-NET cohort clears every gate so far

Supplementary Table S1 was obtained (PMC's download gate needs a browser to
issue its proof-of-work cookie; `curl` gets a stub either way) and parsed:
`data/gong2023/`, with the full record in that directory's README.

**It clears every gate that closed the earlier cohorts.**

| gate | result |
|---|---|
| per-isolate numeric MIC | **370/370** fluconazole, plus eight more agents |
| MIC spread | **0.12–256 µg/mL**, eleven two-fold dilutions, 50 non-susceptible |
| deposited reads | `PRJNA689765`, **370 runs** |
| MIC table joins to reads | **370/370 exact**, one run per strain, no gaps, no duplicates |
| depth | median 2.25 Gb ≈ **157×** |
| diploid species | *C. albicans* |
| zygosity reported | **no** — the variable is unmeasured |

**The structural observation.** Grouped on the complete reported azole
genotype (identical at *ERG11*, *ERG3*, *ERG2*, *TAC1*), 20 classes have
n ≥ 4. Twelve span ≥ 3 two-fold dilutions of fluconazole MIC, nine span
≥ 5, and the largest spans 10 (0.25 → 256). **155 isolates** sit in classes
where the published mutation table cannot tell them apart but the MICs
differ by at least three dilutions. The cleanest is 16 isolates sharing
*ERG11* Y132H + T123I with wild-type *ERG3*/*ERG2*/*TAC1*: thirteen at
2–4 µg/mL, F0374 at 256 and F0376 at 64.

**This is a test setting, not a result, and the distinction is the whole
point.** Four things could explain that residual and only one is this
project's hypothesis:

1. **Gong genotyped no efflux regulator.** *MRR1*, *UPC2*, *CDR1*, *CDR2*,
   *MDR1* are absent from Table S1 entirely. Efflux overexpression is the
   most-cited azole-resistance driver in this species. This is the leading
   competing explanation and it is unmeasured.
2. **Aneuploidy** (Chr5 trisomy, i(5L)) — also absent, also established.
3. **Clonality** — F0374 and F0376 are both from Wuhan.
4. **Zygosity may simply be homozygous throughout**, which is exactly what
   closed Bergin, García-Hernández and the parapsilosis set.

Explanations 1 and 2 are callable from the same reads, so they can be
fitted rather than waved at — that is what makes this worth running where
the others were not. But the prediction can fail, and under this project's
standing rule nothing is run until the endpoint, the covariate set and the
failure criterion are registered in advance. **No analysis has been run.
No prediction has been tested. Nothing here is a finding yet.**

Immediate consequence for the manuscript: none. Nothing from this cohort
enters the draft before registration and execution.

### 2026-12-24 — the confound check, run before registering anything

Checked the four objections against Gong's remaining ten supplementary
sheets rather than registering on the strength of the MIC spread alone.
Full record in `data/gong2023/README.md`. The result makes the case stronger,
which is not what was expected, so the limits are written down beside it.

**Efflux was measured by the original authors, and it is absent in the
isolates that create the puzzle.** Table S7 gives ΔΔCT fold-changes for
*ERG11*, *CDR1*, *CDR2*, *MDR1*, *FLU1*, *CYTb* across 33 strains
(`data/gong2023/gong2023_expression.tsv`). log2(MIC) correlates with *CDR1*
at r = +0.50 and *CDR2* at r = +0.48, and with ***ERG11* expression at
r = +0.013** — target overexpression is excluded outright. Of 10 strains at
MIC ≥ 32, seven show *CDR2* up 10- to 412-fold. **Three do not: F0374
(MIC 256, *CDR2* 2.82), F0376 (64, 2.16), F0129 (32, 2.04)**, against a
susceptible median of 2.13 (range 0.99–4.98). All three carry *ERG11*
Y132H + T123I with wild-type *TAC1* and sit inside the susceptible range on
every pump assayed.

**The limit, stated plainly.** Only 2 of the 16 Y132H + T123I isolates were
assayed and both are the high-MIC ones. The 14 at 2–4 µg/mL were not, so
efflux is excluded as *their* mechanism but no genotype-matched differential
exists in Gong's data. F0129 carries an extra K143R and sits in a
neighbouring class.

**LOH does not reach the locus.** Table S4's clade-unique LOH covers
chromosomes 2 and 3 (Clade 1-R) and R (Clade 1-R-α), 548 genes; *ERG11* is on
chromosome 5 and is absent, and the only *ERG* genes listed are *ERG25*,
*ERG27*, *ERG4*. Zygosity at *ERG11* is unexamined in this cohort.

**Clonality weakened.** F0374 and F0376 are both Wuhan; **F0129 is Nanjing**,
so the pattern occurs at two independent origins. SNP distances are not in
the supplement.

**Aneuploidy still unmeasured** and now the strongest live alternative —
chromosome 5 trisomy and i(5L) appear nowhere in the supplement, but both are
callable from the same reads by coverage.

**The prediction, with its failure modes, written before any calling.**
If allele dosage drives the residual, F0374, F0376 and F0129 carry Y132H
homozygously (or on an amplified chromosome 5) while the 14 isolates at
2–4 µg/mL carry it heterozygously. Reads: `SRR13587617`, `SRR13587615`,
`SRR13587756`, and the other 13, all at 135–148×. **It fails if** the
high-MIC isolates are heterozygous, **or** the low-MIC isolates are
homozygous, **or** all 16 share one zygosity state and the residual tracks
chromosome-5 copy number instead. Any of the three closes the line of
inquiry, and each is to be declared as a failure criterion in the
registration rather than explained away afterwards.

**Still nothing run and nothing tested.** n = 16 in the test class and n = 3
unexplained isolates; the expression evidence covers a subset Gong chose for
reasons of their own, which is itself a selection this project did not
control.

### 2026-12-24 — aneuploidy: addressed by assertion, and a second discarded-zygosity case

Checked the last live confound. Record in `data/gong2023/README.md`; all
quoted strings verified verbatim against the PMC text before committing.

**Gong do claim it**, in one Results sentence: *"A read depth analysis did not
identify any significant aneuploidy phenomena as contributing to
azole-resistance."* It does not close the confound, for three reasons. No
table, figure or per-isolate value accompanies it, so F0374, F0376 and F0129
cannot be checked individually. The only depth computation described in
Methods is a single genome-wide mean per sample — *"the average of all of the
site depths in each sample was calculated"* — which cannot reveal a
chromosome-level gain by construction, and no per-chromosome or windowed
analysis appears anywhere. And it is a claim about *association with
resistance*, not about whether aneuploidy is present, so it constrains nothing
about three specific isolates.

**Consequence for the registration: chromosome 5 copy number is a covariate to
be measured from the reads, not a confound to dismiss on the authors'
sentence.** It is now the only remaining alternative that has not been checked
independently, and it must be fitted beside allele dosage rather than assumed
away. The registration must say so before any calling.

**The larger find, which came out of looking for that depth method.** Gong's
LOH methods state that the filtered matrix *"included 741,793 sites across 551
isolates"*, that each locus was coded as homozygous-reference, *"heterozygous
SNPs (0)"*, or homozygous-nonreference, and that windows were counted *"with
allele frequencies between 0.15 and 0.85"*. **Zygosity was computed for every
site in every isolate**, aggregated into 10 kb windows for a genome-wide LOH
picture, and then dropped — Table S1 carries only the amino acid substitution,
and whether Y132H sits on one chromosome or both appears nowhere in the paper
or supplement for any isolate.

That is the second documented case of this project's central pattern after
Bergin et al. 2024 (Introduction), and much the larger: 551 isolates and
741,793 sites, with zygosity discarded at exactly the loci where it carries
clinical meaning. Their heterozygous call is also a **fixed 0.15–0.85
allele-frequency window** applied uniformly, with no depth weighting and no
uncertainty — the same cutoff at 20× as at 300×, against this cohort's median
157×.

**This belongs in the Introduction beside Bergin regardless of how the Y132H
test turns out**, and it is the one thing from today that does not depend on
an unrun analysis. It is a documented property of a published paper, quoted
and verified, not a prediction.

## Allele dosage in the CHIF-NET cohort, v1.24 — registered before any read is fetched

**Why this section exists.** v1.18, v1.19 and v1.23 all failed for one
structural reason approached from three directions: every cohort reachable
until now either saturated with homozygous calls, so that P(no wild-type copy)
equals the count and the increment is unidentified, or was dominated by
isolates with no resistance call at all, so that both predictors are zero.
`data/gong2023/` is the first cohort found that is neither. It holds 48
isolates carrying an *ERG11* substitution with published functional support,
spanning ten two-fold dilutions of fluconazole MIC, split 20 resistant / 17
SDD / **11 susceptible** — and eleven susceptible isolates that nonetheless
carry a functional resistance substitution is precisely the configuration the
buffering hypothesis exists to explain.

### What was known when this was registered. Stated, not hidden.

**I have seen every fluconazole MIC in this cohort, and I came to it because
of them.** The sequence was: the within-genotype MIC spread was computed first,
it was large, and that is why this cohort is being registered at all. A reader
must discount the section accordingly. Specifically, at registration I knew:

- All 370 MICs and all four azole genotypes, from Table S1.
- That grouping on the complete reported genotype gives 20 classes with n ≥ 4,
  twelve spanning ≥ 3 dilutions, the largest 10.
- That F0374 (256 µg/mL), F0376 (64) and F0129 (32) carry *ERG11* Y132H+T123I
  with wild-type *TAC1* and efflux expression inside the susceptible range,
  while fourteen isolates of the same reported genotype sit at 2–4 µg/mL.
- Gong's Table S7 expression values for 33 strains, and that *ERG11*
  expression correlates with log2(MIC) at r = +0.013 across them.

**What I have not seen, and what makes this registrable: no zygosity call for
any isolate in this cohort exists yet.** No read has been downloaded, no BAM
built, no variant called, no allele depth inspected, no copy number computed.
The predictor is entirely unobserved. That asymmetry — outcome fully seen,
predictor wholly unseen — is the honest position of this section, and it is
weaker than a blind design and stronger than v1.23, where the marginal
distribution of the predictor was already known.

**The cohort definition is not selection on the outcome.** Membership is
"carries ≥ 1 *ERG11* substitution with published functional support for azole
resistance", fixed from Gong's own Table S5 functional verification plus the
prior literature, and applied without reference to MIC. The twelve
substitutions are Y132H, T123I, K143R, K143E, F145L, A114V, A114S, Y257H,
G448E, G465S, S405F, L301S. That criterion yields 48 isolates and is recorded
in `data/gong2023/gong2023_erg11_cohort.tsv`, written before this section.
**The motivation for looking was outcome-driven; the cohort is not.** Both
halves of that sentence belong in the manuscript if this runs positive.

### The registered hypothesis

Among isolates carrying a functionally-supported *ERG11* substitution,
P(no wild-type copy) at that call explains fluconazole MIC beyond what the
presence and number of such substitutions explains — that is, allele dosage
carries information a hard genotype call discards.

**Cohort.** The 48 isolates of `gong2023_erg11_cohort.tsv`; reads from
`PRJNA689765`, one run per isolate, nominal coverage over the 14.3 Mb
genome ranging **100× to 413×**, mean 163×. Isolates are
epidemiologically independent (one isolate per patient, 33 cities), so
inference is clustered by isolate and no patient-level nesting applies. This
is a cleaner independence structure than Ford or Coste.

**Unit and model.** One row per isolate; `log2_mic` is the CLSI
broth-microdilution fluconazole MIC from Table S1.

- reduced: `log2_mic ~ 1 + n_functional_subs + tac1_gof + chr5_cn`
- full:    `log2_mic ~ 1 + n_functional_subs + tac1_gof + chr5_cn + p_no_wt`

`n_functional_subs` is the count of functionally-supported *ERG11*
substitutions (1–3 here). `tac1_gof` is 1 when Gong report any non-synonymous
*TAC1* substitution, 0 otherwise — 21 and 27 isolates respectively. `chr5_cn`
is normalised chromosome 5 read depth computed from the same BAMs, included as
a **covariate, not a filter**, because Gong's one-sentence aneuploidy negative
rests on a per-sample mean depth that cannot detect chromosome-level gains
(see `data/gong2023/README.md`). `p_no_wt` is this package's
`BufferingEstimate.probability` at the *ERG11* call, taking the maximum across
substitutions where an isolate carries more than one.

**Inference.** Freedman–Lane permutation (10,000, seed 20261224) sign-flipping
reduced-model residuals at the isolate level; isolate bootstrap (10,000) for
the increment coefficient's 95% CI; delta-AIC from the same fits.

**Decision rule, fixed now.**

- *Positive:* Freedman–Lane p < 0.05, bootstrap CI for the `p_no_wt`
  coefficient excludes zero, **and** delta-AIC < −2. All three, as in v1.18,
  v1.19 and v1.23.
- *Equivalence:* evaluated against the SESOI of |β| = 1.0 log2(MIC) fixed in
  `examples/p_no_wt_equivalence.py` on 2026-12-24 and not revisited here.
- *Not evaluable:* fewer than 30 isolates successfully called, fewer than 5
  heterozygous *ERG11* calls with P(no WT) < 0.95, or fewer than 3 isolates in
  each of the resistant and susceptible strata.

**Pre-specified secondary, one only.** The 16 isolates carrying exactly
Y132H + T123I with wild-type *TAC1*: the same two-model comparison without
`tac1_gof`, which is constant there. This is the class whose spread prompted
the search, so it is registered as secondary and will be reported as
exploratory-adjacent whatever it shows, never as the headline.

### The three ways this fails, written before the data exist

1. **The high-MIC isolates are heterozygous.** If F0374, F0376 and F0129 carry
   Y132H on one chromosome while the 2–4 µg/mL group carries it on both, the
   effect runs backwards and the hypothesis is contradicted in the cohort that
   motivated it. This would be the **third** wrong-direction observation after
   CDC317 and C1810, and three is no longer a pattern of exceptions.
2. **Everything is homozygous.** If the functional calls are homozygous across
   all 48, P(no wild-type copy) is constant, the increment is unidentified, and
   this cohort joins Bergin, García-Hernández and the parapsilosis set. The
   `not evaluable` branch fires and the result is reported as a fourth failure
   of the same kind, which would itself be worth stating plainly: four
   independent public cohorts in which the buffering distinction cannot be
   measured is a finding about the available data, not a null about biology.
3. **Chromosome 5 copy number absorbs it.** If `chr5_cn` explains the residual
   and `p_no_wt` adds nothing once it is in the model, the answer is aneuploidy
   and the honest report is that Gong's undescribed read-depth analysis reached
   the right conclusion by a method that could not support it.

**Each of these is a result to report, not a reason to re-cut the cohort.** The
cohort definition, the model, the covariate set, the decision rule and the
SESOI are fixed as of this section. If the analysis runs and returns any of
the three, the response is to write it up, not to drop a covariate, widen the
substitution list, or move to a different subset and call that the primary.

**Compute, declared.** 48 runs, ~0.11 Tb of bases, roughly 39 GB compressed.
The full 370 would be ~302 GB and is explicitly **not** being attempted; this
registration covers the 48 only, and extending to all 370 would require its
own section rather than being folded in afterwards as though planned.

**Status: registered, unrun.** No read fetched, no BAM built, no call made.

**Verification of this section, run against the data before anything else.**
Every figure quoted above was checked programmatically against
`gong2023_erg11_cohort.tsv` and `gong2023_manifest.tsv`: cohort size 48, MIC
0.25–256 spanning ten dilutions, 20 R / 17 SDD / 11 S, *TAC1* 21 GOF / 27 WT,
12 functional classes, `n_functional_subs` 1–3, the Y132H+T123I class 18 with
16 *TAC1*-wild-type, 48 distinct run accessions with no isolate missing one,
0.11 Tb of bases. All pass. One figure was **wrong in the first draft of this
section and has been corrected**: coverage was written as "135–160× nominal"
and is in fact 100× to 413×, mean 163×. The correction is recorded here rather
than silently applied, because a registration edited without a note is not a
registration.

The eleven susceptible isolates carrying a functional substitution, named now
so the set cannot be adjusted later: F0226 (A114V), F0245, F3128, F0358,
F3126, F3132, F3142 (G465S+Y132H), F0236 (K143E), F3192 (K143R), F0283 and
F0263 (T123I+Y132H). Seven of the eleven carry G465S+Y132H at 0.5–2 µg/mL,
which is the single most informative group in the cohort: a canonical Y132H
carried by isolates that are fully susceptible.

### 2026-12-24 — the Gong zygosity-discard case is in the Introduction

Two paragraphs added after the Bergin et al. (2024) passage, which they
parallel at larger scale: 551 isolates and 741,793 sites, zygosity computed
for every one, aggregated into 10 kb windows for a clade-level LOH picture,
and then absent from Supplementary Table S1 where the resistance alleles are
listed. Four quoted strings, all verified verbatim against the PMC text
before committing: *"included 741,793 sites across 551 isolates"*,
*"homozygous for the haploid reference (−1), heterozygous SNPs (0), and
homozygous SNPs for the nonreference state (1)"*, *"consecutive 10 kb
windows"*, *"between 0.15 and 0.85"*. The four paraphrased claims were each
checked for a supporting phrase in the source.

**A fabrication was caught in the reference entry before it landed.** The
author list was written out from memory past the eighth name and the invented
tail — "Zhang G, Zhang J-J, Zhu Y, Hou X, Sun T-S, Shi H" — bears no relation
to the real one. The entry now carries the 29 authors read from the article,
and the count was checked against the page. Nothing of the sort should be
written from memory again; the list came from the source on the second
attempt only because it was checked.

Three figures in the new text were verified against this project's own
extracted tables rather than asserted: 16 isolates carrying Y132H + T123I with
wild-type *ERG3*, *ERG2* and *TAC1*; their MIC range 2–256 µg/mL; the cohort's
median coverage 157×. All three match.

**The paragraphs claim nothing about the unrun test.** They state that
zygosity was discarded, that the 16 isolates are indistinguishable in the
published table, and that a fixed 0.15–0.85 window was applied without depth
weighting. They explicitly decline to explain the MIC spread, name the efflux
regulators and chromosome-level copy number as live alternatives, and say the
dosage test is pre-registered and not reported here. If v1.24 returns null or
backwards, these paragraphs stand unchanged.

### 2026-12-24 — v1.24 enters the multiplicity table, and the matcher is fixed

Registering v1.24 took the plan from 29 test-bearing sections to 30, and the
count guard in `tests/test_multiplicity_table.py` failed as designed. What it
exposed was worse than a stale number.

`FAMILY_RULES` matched with a bare `keyword in heading`, so the key `"v1.2"`
matched the heading `"...v1.24..."` and filed the new section under
**"Probabilistic buffering sensitivity / outside BH (sensitivity)"**. That is
not a cosmetic mislabel: it would have recorded a pre-registered primary test,
with its own three-part decision rule, as a sensitivity analysis exempt from
multiplicity correction. The same bug filed v1.23 under v1.2 in December and
was then "fixed" by listing v1.23 ahead of v1.2 — an ordering patch that had
to be redone for every future version and was not redone for v1.24.

The matcher now compares a version key against the version the heading
actually declares, exactly; prose keys such as "Primary endpoint" still match
as substrings. Verified by snapshotting all 29 prior assignments before the
change and confirming that exactly one moved: v1.24, off the wrong family and
onto the unassigned default, which the second test then refused until it was
classified explicitly.

v1.24 is its own family — **"ERG11 allele dosage (CHIF-NET)", own family;
single primary, three-part conjunctive rule**. No other section tests that
endpoint or that cohort, so it joins no BH set, and the conjunction of
permutation p < 0.05, a bootstrap CI excluding zero and ΔAIC < −2 must be met
in full. The table was regenerated in the same change, as its own docstring
requires, and the expected count moved to 30.

### 2026-12-24 — the manuscript has a Limitations section

Eight paragraphs before the Acknowledgements. The draft had none, which was a
standing rejection risk for a methods paper.

It leads with the one that matters most: **nothing here is validated
experimentally.** The word did not appear anywhere in the draft because no
allele-replacement or isogenic series was built, and the central buffering
claim has a direct experimental test this work does not perform. The section
says so plainly and names the test.

It then records what a reviewer would otherwise find: the priors are fixed
constants, not fitted — `priors=(0.6, 0.3, 0.1)` and `loh_residual_het=0.02`,
both verified against the live signature — and the zygosity windows trace to a
single published protocol, since both shipped presets are `scott2025` with
`hom_ref <= 0.05`. Denominators are small (the complete truth set evaluates
14 rows; the conflict rule rested on two labels, three after DSY348) and one
endpoint declared itself untestable. Calling is single-reference, so
structural variation is invisible and aneuploidy is inferred from depth rather
than resolved. MIC is a proxy with no outcome data behind it. The thesis
applies only to diploids, and within diploids the evidence is concentrated in
two species. The v1.24 test is registered and unreported, and the section says
that outright rather than letting its absence pass unmentioned. The large
intermediates a clean clone lacks are listed last.

All eleven factual claims in the section were verified programmatically
against the package and the artifacts before it was committed.

### 2026-12-25 — all five experimental papers read from source; all five hold

Every figure in the allele-dosage table was an unverified search snippet,
barred from the manuscript until read. All five have now been read in the
published full text on PMC, and **every claim checks out** — which is not what
happened with Bergin, where three of four quoted strings proved absent from the
published version.

| paper | PMC | claim | verdict |
|---|---|---|---|
| Coste 2006, *Genetics* | PMC1456413 | "codominant with wild-type alleles", hyperactive "only when homozygous" | **both phrases, in one sentence** |
| Heilmann 2010, *AAC* | PMC2798556 | A643T raises MIC from one allele, "further elevated" from two | **verbatim** |
| Hartuis 2024, *AAC* | PMC11620491 | CRISPR het/hom series, "the influence of allelic dosage" | **verbatim** |
| Kim TY 2022, *AAC* | PMC9664844 | het (n=2) MIC 16, hom (n=10) MIC 64 to >256 | **exact, both counts and both ranges** |
| Dunkel 2008, *Mol Microbiol* | PMC2678921 | *MRR1* homozygosity selected under drug pressure | **stated as the paper's own conclusion** |

**The sentences that matter, verbatim.**

Coste 2006: *"Both hyperactive alleles TAC1-5 and TAC1-7 were codominant with
wild-type alleles and conferred hyperactive phenotypes only when homozygous."*

Heilmann 2010: *"Replacement of one of the endogenous UPC2 alleles in a
fluconazole-susceptible strain by the UPC2A643T allele resulted in ERG11
overexpression and increased fluconazole resistance, which was further
elevated when the A643T mutation was also introduced into the second UPC2
allele."* And, on the selective logic: *"a change from heterozygosity to
homozygosity for the mutated allele confers a selective advantage in the
presence of the drug."*

Hartuis 2024: *"Homozygous mutants displayed higher fluconazole MIC than their
heterozygous relatives, whatever the SNP and the genetic background
considered."* With *"up to >170 fold-MIC increase for the homozygous mutant"*.

Kim 2022: *"Two Y132F isolates with K177N + heterozygous S614P in MRR1 had a
fluconazole MIC of 16 mg/L"* and *"Ten Y132F isolates with K177N + homozygous
S614P in MRR1 had a fluconazole MIC of 64 to >256 mg/L"*.

Dunkel 2008: *"The majority of the MDR1 overexpressing strains had become
homozygous for the mutated MRR1 alleles, demonstrating that the increased
resistance level conferred by two gain-of-function alleles provides sufficient
advantage to select for the loss of heterozygosity in the presence of
fluconazole both in vitro and within the host."*

**Two findings beyond what was claimed.**

*The mechanism is experimentally established, by CRISPR, in a diploid
Candida.* Hartuis 2024 engineered heterozygous and homozygous mutants of seven
substitutions in two backgrounds and found the dosage effect for every SNP in
both. That is the allele-replacement experiment the Limitations section says
this work does not perform — performed, by others, and absent from the draft.

*Chromosome duplication is an independent route to functional homozygosity,
which is why chr5 copy number belongs in v1.24 as a covariate.* Coste 2006:
loss of *TAC1* heterozygosity "can occur by recombination between portions of
chromosome 5 or by chromosome 5 duplication". Dunkel 2008 reports the same for
*MRR1* on chromosome 3, with "complete loss of one chromosome and duplication
of the chromosome containing the mutated MRR1 allele". The covariate was
registered on the reasoning that a chromosome-level gain changes dosage without
changing the genotype call; two of these papers demonstrate exactly that
happening at two different loci.

All five are now citable. Nothing from them has entered the manuscript yet.

### 2026-12-25 — the mBio C. tropicalis supplements, opened: no MIC, but allelic depths

Opened all the relevant supplements of Chowdhary et al. (2026) *mBio*
17(4):e00235-26 (PMC13059750, BioProject PRJNA1334599) through the PMC
proof-of-work gate. What is there, and what is not:

| table | contents | MIC? |
|---|---|---|
| S1 (1,630 isolates) | MLST allele profiles, hospital, source | **no** |
| S2 (716 isolates) | accession, country, source, strain, date, MTL locus | **no** |
| S4 (825 variants × 142 isolates) | full VCF dump, `GT:AD:DP:GQ:PGT:PID:PL` | no |
| S5 (131 isolates) | copy-number ratio + status for 10 resistance genes | binary only |

**Per-isolate MIC is published nowhere.** The main text gives strata only
("all 52 FLU-R (MIC >= 8 mg/L) and randomly selected 50 FLU-S (MIC 0.5-2
mg/L)"), and S5 carries a binary `type` column: 30 Resistant, 101 Susceptible.

**So v1.24 cannot be replicated on this cohort.** Its endpoint is continuous
log2(MIC); that variable does not exist in the published data, and no amount of
read calling creates it. Registering a replication here would mean changing the
endpoint, which is a different test, not a replication, and it is a weaker one:
binary classification carries far less information than a dose.

**What this cohort does hold is more interesting than a replication.** Table S4
is a variant call file with per-isolate allelic depths across 40 genes
including *ERG11*, *ERG3*, *ERG2*, *MRR1*, *TAC1*, *UPC2*, *MDR1* and *CDR1* --
for example `0/1:58,57:115` and `1/1:0,184:184`. Those two integers are exactly
what `posterior_from_counts(ref_depth, alt_depth)` takes. **P(no wild-type
copy) is computable for this cohort straight from the published supplement, with
no reads fetched, no alignment and no Kaggle kernel.** Table S4 also carries
`PGT`/`PID` phase sets, so some calls arrive already phased.

And Table S5 publishes, per isolate, the copy-number ratio at *ERG11* itself
and at nine other resistance genes. The covariate v1.24 registers as a chr5
proxy is here **measured at the gene**, which is the thing the proxy stands in
for.

**Not run, and not to be run before registration.** No posterior has been
computed on these numbers and no association with the R/S label has been looked
at. If a test on this cohort is to mean anything, its endpoint, its model and
its decision rule must be fixed first, exactly as v1.24 was, and the fact that
the data is already on disk makes that discipline more important rather than
less -- there is nothing to stop a premature look but the rule itself.

The fetched files are untrusted downloads and live outside the repo, in the
session scratchpad, not tracked here.

## v1.25 — ERG11 allele dosage in the Indian *C. tropicalis* clone (NOT RUNNABLE)

**Registered 2026-12-25, before the outcome label was read, and closed at
registration.** Chowdhary et al. (2026) *mBio* 17(4):e00235-26, PMC13059750,
BioProject PRJNA1334599.

**What was intended.** The same test as v1.24 — does `P(no wild-type copy)` at
*ERG11* explain resistance among isolates whose reported substitution is
identical — on an independent cohort, a second species, and data where the
instrument's input is already published rather than needing to be called.

**Why it cannot be run. The exposure and the covariate are confounded 28 to 1.**

Of the 30 isolates carrying a called *ERG11* Y132F, **28 also carry an *ERG11*
duplication** (copy-number ratio 3.1 to 8.6); one has normal copy number and one
is a true homozygote. The second substitution, S154F, has the same structure: 28
called, 1 of normal copy number. Across the whole cohort 97 of 131 isolates have
normal *ERG11* copy number, and those 97 carry essentially no *ERG11*
substitutions beyond singletons. The resistance alleles in this collection
arrived on an amplified locus in one clonal expansion, so "has lost the
wild-type copy" and "has amplified the mutant copy" are the same isolates. A
model carrying both terms is unidentifiable, and one carrying either term alone
measures the pair, not the mechanism. No choice of prior, threshold or
estimator repairs a design with one isolate in the off-diagonal cell.

**The paper reports this itself**, which is worth stating plainly because it
bears on novelty rather than on feasibility: *"ERG11 gene duplication was
observed in 28 of the 30 AZO-R isolates (Table S5)."* It also already reasons
about allele count -- *"implying that the resistant isolates possessed more than
two alleles of ERG11 gene"* -- and attributes the gain to gene-level
amplification rather than aneuploidy. The cross-tabulation this registration
would have rested on is in the published text, not hidden in an unjoined
supplement, and it is not a finding of ours.

**Two further bars, either of which would be sufficient alone.**

*No endpoint.* Per-isolate MIC is published nowhere (S1, S2, S4, S5 all lack
it). The only outcome is a binary azole-resistant/susceptible label, 30 against
101. v1.24's endpoint is continuous log2(MIC), so this was never a replication
of it.

*No power.* Thirty called isolates against a binary outcome, with 28 of them
in one cell, is below the not-evaluable floor v1.24 already fixed ("fewer than
30 isolates successfully called").

**Status: registered NOT RUNNABLE. No p-value, effect size or posterior from
this cohort may be reported, and this entry is not a null result** -- the test
was never performed, and a cohort that cannot discriminate yields no evidence
either way about buffering. It is recorded so the cohort is not revisited as
though it were untried, and so the reason is on file: the confounding, not the
result, is what closed it.

**What was examined before this was written, and what was not.** Read: the
variant table's structure, per-isolate genotypes and allelic depths at *ERG11*,
per-isolate copy-number ratios, and the paper's own text. **Not read: the
resistant/susceptible label per isolate.** The genotype extraction deliberately
skipped column B of Table S5, and no posterior was computed on any of these
numbers. The sequence matters: the data was already on disk, so only the order
of operations kept this registration honest.

**One thing in this cohort does remain unjoined**, and it is a capability note,
not a test. The paper estimates copy number from coverage ratios and reports
duplication as a status; it does not combine that ratio with the per-site
allele fraction to infer how many of the N copies carry the mutation. For
P1_112, 57 reference against 296 alternate reads at a locus present in about
four copies implies most but not all copies are mutant. That quantity is what a
ploidy-aware model computes and a diploid-assuming caller cannot represent.
Reporting it here would be a demonstration on 30 isolates with no endpoint, so
it is not registered as a test and must not be presented as one.

### 2026-12-25 — the dosage model cannot reach the headline metric

Chasing whether anything could be added to strengthen the software, found that
the thing worth adding is mostly already written and is not connected.

`posterior_from_counts_extended` already computes a dosage posterior over
arbitrary copy number -- states such as `1/4`, `3/4`, `7/8` -- and at
`copy_numbers=(2,)` with `include_subclonal=False` it reproduces
`posterior_from_counts` **bit-identically to 1e-12** (verified). So the
generalisation from diploid to N copies exists and is a strict superset of the
shipped model.

**It cannot be handed to `p_no_wild_type_copy`.** That function calls
`posterior.as_tuple()` (buffering.py:267), which `DosagePosterior` does not
have; its `.zygosity` returns a `Zygosity` enum, not a posterior, and for an
amplified locus returns `UNKNOWN`. Both routes raise `AttributeError`. The
quantity the paper is named for is sitting in the dosage model as the
all-mutant state's mass and cannot be passed to the function whose only job is
to report it. Separately, `annotate()` rejects `declared_ploidy` outside
`(1, 2)` and treats it as provenance that "does not change genotype or
allele-fraction interpretation".

**What that costs, on real published numbers.** Taking the mBio cohort's own
copy-number estimates:

| isolate | ratio | ref,alt | paper's call | diploid `P(no WT)` | dosage-aware |
|---|---|---|---|---|---|
| P1_112 | 4.02 | 57,296 | `0/1` | het 0.477 / hom_alt 0.523 | **3/4 at 0.983** |
| P1_118 | 8.63 | 52,766 | `1/1` | **1.0000** | **0.0852** |
| P1_66 | 1.22 | 56,34 | `0/1` | het 1.000 | 1/2 at 1.000 |

P1_118 is the case that matters. The shipped path reports **P(no wild-type
copy) = 1.0000**; the dosage model reports **0.0852**. These are opposite
answers given confidently, and the dosage one is the defensible side: there are
52 reference reads at depth 818, and reaching 1.0000 requires treating every
one of them as sequencing error. A `1/1` call cannot represent 52 reference
reads, and neither can a three-state posterior built on `1/1`'s assumption.
P1_66, which genuinely is near-diploid, comes out the same under both -- so the
dosage model does not simply add noise where the diploid one was right.

**Why this is worth doing rather than interesting.** The same paper reports
gene-level amplification, not aneuploidy, as "the predominant mechanism" of
azole resistance in that population, and 28 of its 30 resistant isolates carry
*ERG11* at 3 to 8 copies. Coste et al. (2006) and Dunkel et al. (2008) both
document chromosome duplication as a route to functional homozygosity, at
*TAC1* and *MRR1*. So amplified resistance loci are common, they are
mechanistically central, and on every one of them a diploid-assuming instrument
returns a confident wrong answer. No caller emits `7/8`.

**Scope, honestly.** This is a capability claim, not a hypothesis test: it
needs no p-value and must not be dressed as one, it does not make v1.24 more
likely to come out positive, and it is not validated against ground truth --
nobody measured the true allele counts in these isolates, so "0.0852" rests on
trusting the authors' copy-number ratio and the binomial model. What is
demonstrable by inspection is the narrower and still substantial point: the
shipped path cannot express the state these isolates are in, and the library
already contains the machinery that can.

**Not implemented.** Recorded as a finding; the change itself is unwritten.

## A learned baseline against the analytic posterior, v1.26 — registered before any model is trained

**Registered 2026-12-25, before any network is built, trained or evaluated.**

**What this is, and what it is not.** This is a methods comparison on simulated
data. Truth is known because it is generated. It makes **no biological claim**,
it is **not a replication of v1.24 or of anything else**, and no result from it
may be reported as evidence about any isolate, cohort or species. It cannot
substitute for the registered primary, which remains unrun. It is registered
because it has a decision rule and a direction it could come out, and anything
with those must be fixed in advance here rather than described afterwards.

The question it asks is narrow: **in the regimes where the analytic posterior is
measurably weak, does a model trained on the same information do better?**

### What was known when this was registered. Stated, not hidden.

Two weaknesses were measured earlier today, both on synthetic data, both
recorded with their artifacts:

- At a supplied copy number of eight under the beta-binomial generator, the
  all-mutant call -- the unbuffered state -- reaches only 0.771 to 0.869
  accuracy, and the exact dosage label only 0.504 to 0.564, against 0.990 for
  the well-specified generator. Dispersion, not depth, is the binding
  constraint (`data/validation/supplied_copy_number_calibration.md`).
- When the supplied copy number is wrong, the error direction splits. At a true
  four copies read as two, a locus retaining one wild-type copy is called
  unbuffered in 0.188 of cases at depth 50 and **0.210 at depth 400** -- it rises
  with depth, because more reads make a misspecified posterior more confident in
  the wrong state (`data/validation/copy_number_error_calibration.md`).

So the analytic posterior is known to be weak in two specific places before this
registration is written. That is why this comparison is worth running and why it
is registered rather than explored: the weaknesses were found first, and a
comparison designed after seeing them could otherwise be aimed at them.

### The registered hypothesis

A feedforward network trained on simulated read counts, given exactly the
information the analytic posterior is given, recovers the binary
"does any wild-type copy remain?" more accurately than the analytic posterior
does, in the misspecified-copy-number, overdispersed regime.

**Generative process, fixed.** The two generators already in
`examples/calibrate_supplied_copy_number.py`: `beta_binomial` (concentration
20) and `binomial`, error rate 0.01. True copy number `n_true` in 2..8, true
mutant copies `alt_copies` in 1..n_true, depth drawn log-uniformly in [10, 400].
The copy number the model is *told*, `n_assumed`, is `n_true + offset` with
offset drawn uniformly from {-2, -1, 0, +1, +2} and clamped to >= 2 -- the same
misspecification grid already measured.

**Target.** The binary `alt_copies == n_true`, which is the quantity the library
reports, not the dosage label, which is already known not to be identifiable
above four copies and is not the subject of this comparison.

**Features, and the fairness condition.** The network sees
`(ref_depth, alt_depth, n_assumed)` and deterministic functions of them
(alt fraction, log total depth). **It sees nothing the analytic posterior is not
also given.** It does not see `n_true`, `offset`, `alt_copies`, or which
generator produced the row. Any feature outside that list invalidates the
comparison, and adding one later would make this a different study requiring its
own section.

**The asymmetry, declared now because it determines what a positive result
means.** The network is trained on the offset distribution and can therefore
learn to hedge against copy-number error; the analytic posterior takes
`n_assumed` as exact and models no uncertainty in it. This is a real advantage
and is not corrected for, because correcting it would mean modelling copy-number
uncertainty analytically, which is precisely the fix a positive result would
recommend. **If the network wins, the conclusion registered now is that the
analytic model should marginalise over copy number, not that the library should
ship a neural network.**

**Splits.** Seeds partition the data: train `20261225:train:*`, validation
`20261225:val:*`, test `20261225:test:*`, disjoint by construction. 2,000,000
training rows, 250,000 validation, 250,000 test. A second out-of-distribution
test set of 100,000 rows uses `n_true` in {10, 12}, never trained on, reported
separately and never pooled with the primary test set.

**Architecture and tuning budget, fixed now.** An MLP on the five features,
ReLU, Adam, learning rate 1e-3, batch 4096, 30 epochs. Hidden sizes are chosen
from exactly three configurations -- (64, 64), (128, 128), (256, 256) -- by
validation balanced accuracy. **The test set is evaluated once, after that
choice.** If the network loses, a larger network, a longer schedule, a different
optimiser or an extra feature are not tried: that is the result. This clause is
the whole point of registering a comparison that a motivated analyst could
otherwise tune until it won.

**Primary metric.** Balanced accuracy on the binary, computed on the
beta-binomial test rows with non-zero offset -- the misspecified, overdispersed
cells. Balanced rather than raw accuracy because only one of `n_true` states is
all-mutant and raw accuracy is dominated by the majority class.

**Decision rule, fixed now.**

- *Positive (the learned model is better):* network balanced accuracy exceeds
  the analytic posterior's by **>= 0.05 absolute**, and a 10,000-sample
  bootstrap 95% CI on the paired difference excludes zero.
- *Negative (the analytic model holds):* the difference is below 0.05, or the CI
  includes zero. Reported as a negative result in the same detail as a positive
  one, including in the manuscript.
- *Not evaluable:* training loss fails to fall below 0.60 of its initial value on
  the training set (the network did not fit at all), **or** the analytic
  baseline's accuracy on the test rows differs by more than 0.02 from the values
  already recorded in `supplied_copy_number_calibration.md` and
  `copy_number_error_calibration.md` for the matching cells, which would mean the
  harness is wrong rather than the model.

**Pre-specified secondary, one only.** The same comparison on the
correctly-specified cells (offset 0), where the analytic posterior is exact by
construction and is expected to win. This is a control: if the network also wins
there, the harness is suspect and the primary is void rather than positive.

### The ways this fails, written before anything is trained

1. **The network wins, and it is an artifact of the asymmetry.** It learns the
   offset distribution rather than anything about read counts, and would collapse
   the moment a real copy-number caller's error distribution differed. The
   out-of-distribution test at `n_true` in {10, 12} is the check; a win there
   that does not survive it is reported as such.
2. **The network loses, decisively.** Most likely outcome: the analytic
   posterior is exactly correct for the generating process in the offset-0
   cells, and close to it elsewhere, so there is little to recover. This is a
   negative result and goes in the manuscript as one. It would strengthen rather
   than weaken the model's claim, and it is the result I expect.
3. **Both do badly and the comparison is uninformative.** If the misspecified
   regime is simply hard, two bad classifiers are not a finding. The not-evaluable
   branch does not cover this, so it is named here: a difference under 0.05 with
   both below 0.75 balanced accuracy is reported as "neither recovers the state",
   not as a win for the analytic model.

**None of these is a reason to re-cut the design.** The generators, the feature
list, the splits, the architecture grid, the metric and the thresholds are fixed
as of this section.

**What a positive result would and would not license.** It would license one
sentence in the manuscript: that a learned model extracts information the
analytic posterior leaves behind when copy number is uncertain, and that the
analytic model should therefore carry a prior over copy number. It would **not**
license shipping a trained model in the package, any claim about real isolates,
or any statement that the library predicts resistance. A model trained on a
simulator inherits the simulator's assumptions, and the simulator here is the
package's own likelihood -- so this measures self-consistency under
misspecification, nothing more.

**Compute, declared.** 2.6M simulated rows, generated on CPU in minutes; three
MLP configurations for 30 epochs each on GPU, well under one GPU-hour in total.
This is small for a GPU and is declared as such: the GPU is not required and the
work is not GPU-bound. **It will not be started until b6 through b9 are pushed,**
because Kaggle GPU sessions may compete for the concurrent-session slots the
48-isolate calling run is currently waiting on, and that run is the priority.

**Status: registered, unrun.** No data generated, no network built, no weight
initialised.

### 2026-12-25 — v1.26 started locally; the deferral condition and its rationale

The registration above says the comparison "will not be started until b6 through
b9 are pushed". It is being started now, before that, and the departure is
recorded here rather than applied silently.

**The stated reason for deferring does not apply to how it is being run.** The
reason given was that *Kaggle* GPU sessions may compete for the concurrent batch
CPU session slots the 48-isolate calling run is waiting on. This run touches no
Kaggle resource: data generation and training are local, on CPU. b6 through b9
remain unpushed and still blocked by the session cap, the watcher is still
sweeping for slots, and nothing here changes their position in that queue. The
priority stated in the registration -- that the calling run comes first -- is
preserved, because the two no longer contend for anything.

**The framework is scikit-learn's `MLPClassifier`, not a GPU framework.** Every
hyperparameter fixed in the registration is settable on it and is set: ReLU,
Adam, learning rate 1e-3, batch 4096, 30 epochs, hidden sizes (64, 64),
(128, 128) and (256, 256). The registration declared the GPU "not required" and
the work "not GPU-bound", so running on CPU is what it describes rather than a
substitution. Confirmed against the installed version (1.10.0) before starting.

**Nothing else changes.** The generators and their parameters, the feature list,
the seed-disjoint splits, the out-of-distribution set at copy numbers 10 and 12,
the architecture grid, the selection-on-validation rule, the single test
evaluation, balanced accuracy as the primary metric, the +0.05 threshold with a
bootstrap CI excluding zero, the control at offset 0, and the three named
failure modes are all as registered. `scikit-learn` is installed into the
development environment only and is not added to the package's runtime
dependencies.

### 2026-12-25 — v1.26 ran: NEGATIVE, and a named failure mode that did not happen

Run once at the registered scale, reported in
`data/validation/learned_baseline_comparison.md`. Primary arm: analytic 0.9551,
network 0.9668, difference **+0.0117** with bootstrap 95% CI [+0.0105, +0.0130].
The interval excludes zero -- the network is reliably better -- and the margin
fixed before the data existed was 0.05, so this is **negative** and is recorded
as negative. The threshold was not moved and the architecture grid was not
widened to chase the remaining 0.038. The control at offset 0 gave +0.0043,
below the margin, so the primary stands rather than being void. All four harness
cells reproduced the already-published figures within tolerance, and two
independent runs returned every figure identical to four decimals.

**Failure mode 1 did not materialise, in the direction opposite to the one
registered.** It predicted a network win would be an artifact of learning the
offset distribution and would collapse out of distribution. At copy numbers 10
and 12, never trained on, the network scores 0.9480 against the analytic
posterior's 0.8370 -- the widest gap in the study and in the network's favour.
That arm is reported separately and not pooled, as registered, so it does not
change the verdict. It localises the remaining headroom at high copy number,
which is where the dispersion limit was already measured, and it supports the
registration's pre-committed reading: the fix to try is a prior over copy number
in the analytic model, not a shipped network.

### 2026-12-25 — the calling notebooks' reference URL 404s, and what that does and does not mean

All five pushed CHIF-NET kernels (b1 to b5) failed at the same step, and the
cause was not the batching, the cohort or the isolates: the notebook requests
`.../GCF/000/182/965/GCF_000182965.3_ASM18296v3_genomic.fna.gz`, concatenating
the filename onto the accession instead of descending into the accession's own
directory. NCBI returns 404 for that and 206 for
`.../965/GCF_000182965.3_ASM18296v3/GCF_000182965.3_ASM18296v3_genomic.fna.gz`.
Fixed in `kaggle/gong_chifnet_call/gong_chifnet_call.ipynb` and the nine push
directories regenerated from it.

**The same flat form is in every other calling notebook in `kaggle/`** -- ford,
mctaggart, coste2007 and the LOH atlas kernels -- while this repository's own
`examples/make_real_vcf.sh` and `workflow/Snakefile` build the correct path with
the directory descent.

**A first version of this note concluded from that the reproducibility claim for
those kernels does not hold. That was wrong, and the correction is the useful
part.** The notebook prefers an attached Kaggle dataset and only falls back to
downloading: `REF_DS` searches `/kaggle/input/calb-sc5314-reference` for
`calb.fa` and uses it when present. The dataset
`harshinisuresha/calb-sc5314-reference` exists (calb.fa, calb.gff, uploaded
2026-12-10), and **every other calling kernel attaches it through
`dataset_sources`** -- coste2007, coste_group_a, the repairs, and the
ctropicalis atlases with their own reference. Those kernels never execute the
download path, so the wrong URL is dead code in them, not a failure. The
reproducibility claim for them stands; the URL should still be corrected, but as
tidying rather than repair.

**The actual root cause is narrower and is gong's alone.**
`kaggle/gong_chifnet_call/make_push_dirs.py` wrote `"dataset_sources": []`. With
no reference attached, b1 through b5 fell through to the download path that
every other kernel bypasses, and died on the bad URL after about 24 minutes
each. Both halves are now fixed -- the generator attaches the dataset, and the
URL descends into the accession directory -- and all nine push directories were
regenerated and verified to carry the dataset, the corrected URL, the right
BATCH and internet access.

## Does the caller change the posterior? v1.27 — registered before either caller is run

The library consumes allelic depths and returns P(no wild-type copy). Every
result in this project therefore inherits whatever `bcftools` does to those
depths. That dependence has never been measured, and it is the tractable core of
a question raised while assessing GPU callers: swapping the caller is only safe
if the posterior does not move when you swap it.

**Substrate.** SC5314 (SRR1635038), the reference strain, 3,735,380 mapped reads
over the eight nuclear chromosomes, about 26x. **A methods control and nothing
else.** SC5314 is not a clinical isolate, carries no resistance claim here, and
is chosen precisely so that no biological conclusion can attach to the result.
This arm does not touch the Coste 2007 cohort and does not touch the v1.24
CHIF-NET set, which remains unrun and uninspected.

**Callers.** `bcftools mpileup` + `bcftools call` as the project already uses,
and `freebayes` as an independent implementation with a different model. Both
run on the identical BAM, with the identical reference, in the same session. No
realignment, no recalibration, no filtering beyond what is fixed below.

**Sites.** Biallelic SNVs on the eight nuclear chromosomes, intersected on
(CHROM, POS, REF, ALT). Indels are excluded: the two callers represent them
differently and a representation difference is not a depth difference.

**Measurement.** For each shared site, take (ref_depth, alt_depth) from each
caller's own AD field, pass both through `posterior_from_counts` and
`p_no_wild_type_copy` with the package defaults and `p_loh = 0.0`, and compare
the two posteriors.

**Primary, fixed now.** The fraction of shared sites where the two callers' P(no
wild-type copy) fall on **opposite sides of 0.5** -- that is, where substituting
the caller flips the buffering call. **The caller is declared to matter
materially if that discordance exceeds 5% of shared sites.** At or below 5% the
library's binary output is reported as robust to caller choice at this depth.
The threshold is fixed here, before either VCF is read, and will not be moved.

**Secondary, reported and never substituted for the primary.** Median and 95th
percentile absolute difference in P(no wild-type copy); median absolute
difference in alt fraction; and the count of sites private to each caller.
Private sites are expected -- the callers have different sensitivity -- and are
**not** evidence about the posterior, because a site one caller never emits has
no posterior to compare.

**What this cannot measure.** Accuracy. There is no truth set for SC5314's
heterozygous sites in this study, so a disagreement says the two callers differ,
never which is right. Any sentence of the form "caller X is more accurate" is
out of scope for this arm, whatever the numbers show.

**Not evaluable** if `freebayes` does not emit per-allele depths in a form that
maps onto (ref_depth, alt_depth); if fewer than 1,000 sites are shared, which
would leave the primary underpowered; or if either caller fails to complete on
this BAM. Each of those is reported as not evaluable rather than worked around.

**What a positive licenses.** A stated limitation that P(no wild-type copy) is
caller-dependent, and a recommendation that users report the caller alongside
the posterior. It licenses no change to the model and no claim that either
caller should be preferred.

### 2026-12-25 — v1.27 ran: NEGATIVE on the primary, with a caveat that outweighs it

Reported in `data/validation/caller_sensitivity.md`. Of 57,791 shared biallelic
SNVs on SC5314, the buffering call flips at **48** -- a discordance of **0.0008**
against a threshold of 0.05 fixed before either VCF existed. Median absolute
change in P(no wild-type copy) is 0.000003, 95th percentile 0.0012. The
posterior is robust to caller choice at this depth, and the threshold was not
moved.

**The caveat is more consequential than the primary and is recorded as such.**
The callers agree about the posterior where both call a site; they disagree
about which sites to call. 17,295 sites (23.0% of bcftools' biallelic SNV calls)
are absent from freebayes' output, and 4,995 (8.0%) the other way. The
registration rightly excluded private sites from the primary -- a site one
caller never emits has no posterior to compare -- but a user who swaps caller
gets a different set of positions, and reporting only the primary would mislead.
That question is flagged, not resolved here.

**A reading of mine was wrong and the correction is kept.** The first few flips
inspected looked like a systematic bias, bcftools reporting zero reference reads
where freebayes saw several. Checking all 48 rather than the first five showed
otherwise: direction is balanced (bcftools higher at 22 of 48), zero-reference
depth appears in 17% of flips while both callers report `ref_depth == 0` at
essentially equal rates across all shared sites (0.66% against 0.64%), and flips
concentrate at low depth (median 11 against 20 overall). That is a sampling
difference, not a model difference.

This arm cannot measure accuracy -- there is no truth set for SC5314's
heterozygous sites here -- and says nothing about a learned caller carrying a
trained prior on heterozygosity, which remains the separate objection in
`docs/gpu_acceleration_assessment.md`.

## Does a protein language model predict ERG11 azole resistance? v1.28 — registered before any sequence is scored

ESM variant scoring is established in this clade: a 2025 mBio study scored Erg3
substitutions across five *Candida* species by the log-likelihood gap between
mutant and wild-type residue. Searching for the same applied to **ERG11**, the
azole target itself, returns nothing. This arm asks whether it works, and is
registered before a single residue is scored.

**Why circularity is not the threat it would normally be.** The usual objection
to scoring a curated database with a language model is that the curation may
itself rest on conservation or structural reasoning, so the model recapitulates
the label. FungAMR's confidence scale makes that testable and, in this stratum,
moot: strength 3 means *quantified by bulk competition assay*, that is deep
mutational scanning. Those labels are **measured competitive fitness under
drug**, not inference from alignments. A language model cannot recapitulate a
phenotype it was never shown.

**Data, fixed now.** *C. albicans* ERG11 substitutions in
`FungAMR_070425.tsv` at confidence strength exactly 3, single amino-acid
substitutions only, where the sign is unambiguous across all rows for that
substitution. That is **3,263 substitutions, 712 labelled resistance and 2,551
labelled sensitivity**, 21.8% positive, spanning positions 55 to 511. The 556
substitutions carrying both signs within the stratum are **excluded**, decided
here and not after seeing scores. Substitutions at any other confidence strength
(43 of them) are excluded, because mixing evidence types would mix label
meanings.

**Sequence.** The Erg11/Cyp51 protein as ChroQueTas extracted it from
SRR1542425, the susceptible progenitor, 529 aa. Every one of the 3,819 tier-3
FungAMR substitutions has a wild-type residue matching this sequence at its
stated position, so the coordinate frame is verified rather than assumed.

**Model and score.** ESM-2 at 650M parameters, inference only, no fine-tuning
and no training of any kind. Each substitution scores as the masked-marginal
log-likelihood ratio, `log P(mutant | context) - log P(wild-type | context)`,
with the position masked -- the standard zero-shot formulation and the one the
Erg3 study used. One forward pass per masked position.

**Correction, same day, before scoring.** The sentence above originally read
"457 distinct positions". That was wrong: 457 is the span from position 55 to
511, not the count of positions carrying a labelled substitution, which is
**201**. The error was in the registration text, not the design -- the method is
one forward pass per masked position whatever that count turns out to be -- and
it is corrected here rather than quietly, because a registration that gets
silently edited is worth nothing.

**Primary, fixed now, and two-sided on purpose.** The area under the ROC curve
for the log-likelihood ratio separating resistance-labelled from
sensitivity-labelled substitutions. **Separation is declared if
|AUROC - 0.5| >= 0.15** -- that is, AUROC at or above 0.65 or at or below 0.35
-- **and** a 10,000-replicate bootstrap 95% CI excludes 0.5.

The test is two-sided because the direction is genuinely unknown in advance and
pretending otherwise would be dishonest. A language model scores evolutionary
plausibility. Azole resistance substitutions sit under positive selection only
in the presence of drug, and several cluster at conserved catalytic-site
positions, so they may well score as *implausible*. If resistance variants score
low, ESM is detecting "this residue matters" rather than "this confers
resistance", and that distinction will be stated in the result whichever way the
number falls.

**Controls, specified now.**
- Shuffled labels, same scores: AUROC must land within 0.5 +/- 0.03, or the
  harness is suspect rather than the finding real.
- Position-only baseline: AUROC from the residue position alone. If position
  alone matches the model's AUROC, ESM has added nothing beyond "which part of
  the protein", and the primary is reported as uninformative regardless of its
  value.
- Wild-type residue identity baseline, same logic.

**Not evaluable** if ESM-2 cannot be obtained or run; if fewer than 200
resistance-labelled substitutions survive filtering; or if the masked-marginal
score is constant or degenerate across substitutions. Each is reported as not
evaluable rather than worked around.

**What a positive licenses.** A statement that a zero-shot protein language
model carries signal about ERG11 azole resistance, and -- the part this project
is actually for -- permission to ask the composite question nobody has asked:
whether a substitution's predicted severity combined with its **zygosity and
copy number** predicts resistance better than either alone. That composite is
**not** tested here and is not claimed by this arm.

**What it does not license.** No clinical use, no claim that ESM should replace
curation, no claim about any isolate, and no extrapolation to other genes, other
drugs or other species. The arm scores one protein against one database's
phenotype-backed tier.

## Amortized neural posterior over copy number, v1.29 — registered before any model is built

**Registered knowing v1.26 already returned NEGATIVE on a neighbouring
question, and knowing that reaching for a larger method until the answer changes
is the failure pre-registration exists to prevent.** That risk is the reason the
margin, the splits and the expected outcome are all fixed here, in advance, and
the reason this section states plainly what would make it illegitimate.

**What makes this a different question rather than a bigger hammer.** v1.26
trained a discriminative classifier on a fixed binary label with copy number
**supplied as a feature**, and asked whether it was more accurate. This arm
estimates the **joint posterior over (copy number, alt copies)** from read counts
and **marginalises copy number out**, which is the object v1.26's own
registration named as the step a win would license: "marginalising over copy
number in the analytic model, not shipping a neural network". The quantity
compared is therefore not accuracy but **calibration** of P(no wild-type copy)
when copy number is unknown -- a different question about a different object.
If this arm were scored on balanced accuracy against a supplied copy number it
would be a rerun of v1.26, and it is not to be rescored that way afterwards.

**Comparator.** The analytic posterior marginalised over copy number under a
uniform prior on 2..8, which is the honest analytic treatment of an unknown copy
number and is what the library would do today if asked.

**Data.** Freshly generated with seed tags `20261226:npe:*`, **disjoint from
v1.26's `20261225:*` tags**, so no row of v1.26's test set appears here. Same
generator: beta-binomial at concentration 20, error rate 0.01, depth log-uniform
on [10, 400], true copy number 2..8.

**Primary, fixed now.** Expected calibration error of P(no wild-type copy) on
held-out rows where copy number is not supplied. **The neural posterior wins only
if ECE improves by at least 0.02 absolute AND the bootstrap 95% CI on the paired
difference excludes zero.** Both conditions, not either.

**Control that can void the primary.** At copy number 2 the analytic posterior is
exact by construction. If the neural posterior beats it there by more than the
margin, the harness is wrong rather than the finding real, and the primary is
void.

**Expected outcome, recorded in advance: NEGATIVE.** v1.26 found the analytic
model holds, and the prior expectation here is that it holds again. This section
exists so that a negative is publishable as a negative and so that a positive
cannot be manufactured by rescoring.

**Not evaluable** if torch is unavailable on the runner, if training diverges or
fails to reach a loss ratio below 0.60, or if no GPU is allocated and the run
cannot complete at the registered scale. Each is reported as not evaluable.

**What a win licenses.** Adding an explicit copy-number prior to the analytic
model, and nothing else. No trained network is shipped, serialised or committed,
and torch does not become a runtime dependency.

### 2026-12-25 — v1.28 ran on GPU: UNINFORMATIVE, beaten by its own baseline

Reported in `data/validation/erg11_esm/erg11_esm_result.md`. ESM-2 650M scores
AUROC **0.6108** (95% CI [0.5893, 0.6317]) separating resistance from
sensitivity across 3,263 substitutions. The interval excludes chance, so there
is signal; it is 0.1108 from chance against a margin of 0.15 fixed in advance,
so the primary fails. More decisively, **both registered baselines beat it**:
the wild-type residue alone gives 0.6220 and the residue position alone gives
**0.9415**. By the rule fixed before scoring, a baseline that matches or beats
the model renders the primary uninformative whatever its value.

Resistance in ERG11 is a property of specific structural positions, and the data
say so at 0.94. A language model scores evolutionary plausibility, which turns
out to be a different quantity. **The registration's guess about direction was
also wrong**: it speculated resistance variants would score as implausible, and
they score as more plausible. The test was two-sided because the direction was
unknown, and the guess is recorded as wrong rather than dropped.

**Two faults in my own analysis, both caught before reporting, both making the
negative firmer.** The baselines were initially fitted on the labels they were
scored against, inflating the wild-type baseline from 0.6220 to 0.6702; they are
now leave-one-out. The position baseline initially scored by the raw coordinate,
which assumes resistance varies monotonically along the chain, and reported
0.5537 instead of 0.9415.

GPU confirmed: Tesla T4, 651M parameters, 528 masked forward passes in 122
seconds. The first attempt errored on a real bug -- ChroQueTas writes a trailing
`*` for the translation stop, which reached the model as an unknown token, and
only the end-of-sequence coordinate probe caught it, since all 3,819 FungAMR
substitutions sit at or below position 511.

**The composite this arm was meant to unlock is now less attractive, not more.**
Combining predicted severity with zygosity and copy number needs a severity score
that carries signal; this one does not carry enough to be worth combining. That
is a real finding about where not to spend effort.

## Within-position discrimination at mixed ERG11 positions, v1.30 — POST HOC, registered before the stratum is scored

**This is post hoc and is labelled so everywhere it appears.** v1.28 ran once,
returned UNINFORMATIVE, and that verdict stands unaltered. Nothing here revises
it, and v1.28 is not re-run, re-scored, re-filtered or re-modelled. This is a
new question that v1.28's result raised and did not answer.

**Why it is a harder test and not an easier one.** v1.28 measured a
substitution-level AUROC on a label that is nearly a position-level property:
of 201 positions, 14 are all-resistance and 94 all-sensitivity, so 54% are
label-pure and the position baseline reaches 0.9415 by effectively naming them.
A model can therefore look good or bad for reasons that have nothing to do with
discriminating between substitutions.

The open question lives at the **93 mixed positions** -- 1,373 substitutions,
42.1% of the labelled set -- where the same residue position carries both
resistance and sensitivity labels. There, position carries **no** information by
construction, so any discrimination has to come from which substitution was
made. That is the question a variant effect predictor exists to answer, and
v1.28 never isolated it.

**The stratum is defined by the labels alone**, not by any ESM score, so its
selection cannot be score-dependent. That does not make it confirmatory. It is
post hoc, and a post hoc arm cannot establish anything v1.28 failed to.

**Arm 1, zero-shot, reusing the existing scores.** The ESM-2 650M
masked-marginal LLRs already computed on GPU for v1.28, restricted to the mixed
stratum. No new scoring, no new model, no re-tuning -- the identical numbers,
read on the subset where the question is open. AUROC with a 10,000-replicate
bootstrap CI.

**Arm 2, supervised, and the real test.** ESM-2 650M per-residue embeddings for
the wild-type and mutant residue at each position, with a logistic regression on
top, under **position-grouped cross-validation**: every substitution at a given
position goes to the same fold, so the model can never see a position in
training and be scored on it in test. Without that grouping any classifier would
memorise positions and reproduce the 0.94 baseline while learning nothing.

**Primary, fixed now, before either arm is computed.** Arm 2's grouped
cross-validated AUROC on the mixed stratum. **Signal is declared only if it
exceeds 0.60 and its bootstrap 95% CI excludes 0.50.** The margin is set against
chance rather than against the position baseline because at mixed positions the
position baseline *is* chance -- that is what makes the stratum the right place
to ask.

**Controls, fixed now.**
- Arm 2 with shuffled labels inside each fold: must land at 0.50 +/- 0.03.
- Arm 2 trained on wild-type/mutant residue identity alone, no embeddings, same
  folds. If identity alone matches the embedding model, the embeddings added
  nothing and the primary is reported as uninformative whatever its value --
  the same rule that decided v1.28, applied the same way.
- A random-position control: the same pipeline on an equal-sized sample of
  non-mixed positions, where the answer should be easy, to confirm the harness
  can detect signal when signal exists.

**Expected outcome, stated in advance so it cannot be claimed as a surprise
later: negative.** v1.28 showed zero-shot ESM carrying little signal on the full
set, and the mixed stratum is strictly harder. Registering this is worthwhile
because the question is well posed and currently unanswered, not because a
positive is anticipated. **A second negative is the most likely result and will
be reported as plainly as the first.**

**Not evaluable** if fewer than 150 resistance labels fall in the mixed stratum;
if any fold ends up single-class; or if embeddings cannot be obtained.

**What a positive would license.** A statement that sequence context
discriminates between substitutions at the same ERG11 position -- nothing about
clinical use, nothing about other genes, and nothing that reopens v1.28.

## The analytic posterior against the Bayes-optimal bound, v1.30 — registered before anything is run

v1.29 returned NOT EVALUABLE on a guard requiring training loss to fall below
0.60 of its starting value; it fell to 0.891. **Computing the Bayes-optimal
cross-entropy for that task afterwards gives 2.4490, and v1.29's network reached
2.4458 on validation. The network was not undertrained. It was at the
information-theoretic floor, and the guard fired on a model that had extracted
every bit of information the data contains.**

This arm therefore replaces the guard, and only the guard. **The primary margin
is unchanged at 0.02 absolute ECE with a bootstrap 95% CI excluding zero**, and
is not relaxed, because fixing a broken instrument and loosening what counts as
a win are different acts. v1.29's seeds are retired; this arm uses
`20261227:bound:*`.

**The guard, corrected.** The oracle cross-entropy is computable in closed form
from the generator: the true posterior over (copy number, alt copies) given the
counts, under the same beta-binomial the simulator uses. A run is evaluable only
if the trained network's validation cross-entropy comes within **0.02 of that
computed oracle**. This distinguishes "the model failed to train" from "the task
has high irreducible entropy", which the previous criterion could not.

**A third comparator, which is the real improvement.** Both the analytic
posterior and the network are compared against the **oracle posterior** itself,
not only against each other. That makes every outcome interpretable rather than
only the winning one.

**The prediction, stated before running and derived rather than hoped.** If the
library's marginalised analytic posterior is correctly specified, it *is* the
oracle on this generator, and a Bayes-optimal network is also the oracle.
**All three should then agree to within sampling noise, and the registered
margin should not be met.** A large gap between the analytic posterior and the
oracle would mean the library's marginalisation is misspecified -- which is a
finding about the library, and the one genuinely worth having here.

**Primary, unchanged from v1.29.** ECE of P(no wild-type copy) on held-out rows
with copy number unknown. Network wins only if ECE improves by at least 0.02
absolute **and** the bootstrap 95% CI on the paired difference excludes zero.

**Secondary, reported always.** ECE of the oracle posterior on the same rows, and
the absolute ECE gap between the analytic posterior and the oracle. A gap above
0.02 is reported as a misspecification finding regardless of how the primary
falls.

**Architecture.** Three sizes, (128,128), (256,256) and (256,256,256), selected on
validation cross-entropy only; test scored once. Selecting on test, or widening
the grid after seeing test, voids the arm.

**Control that can void the primary.** At copy number 2 the analytic posterior is
exact. If the network beats it there by more than the margin, the harness is
wrong rather than the finding real.

**Not evaluable** if torch is unavailable, if no architecture comes within 0.02 of
the oracle, or if the oracle computation itself fails. No further arm follows a
third NOT EVALUABLE: that would be the point to stop rather than to re-instrument.

### 2026-12-25 — v1.30 ran: NEGATIVE, as registered in advance

Reported in `data/validation/erg11_esm/mixed_position_result.md`. Arm 2's
position-grouped cross-validated AUROC is **0.5543** [0.5223, 0.5853] against a
margin of 0.60 fixed before either arm was computed. Negative, which the
registration named in advance as the expected outcome.

**Residue identity alone scores 0.5542 against the model's 0.5543** -- one part
in ten thousand apart, so the embeddings added nothing measurable. That is a
hair above the point at which the registered rule would have said *uninformative*
rather than *negative* (0.0543 against 0.0542), and the branch was decided by
noise. Both labels mean the same thing here.

**The harness is sound**: the identical pipeline scores **0.9320** on non-mixed
positions. So the near-chance result at mixed positions is an absence of signal,
not a broken apparatus -- which is exactly what that control was registered for.
Arm 1, the v1.28 zero-shot LLRs read on this subset with no rescoring, gives
0.6332, mildly better than 0.6108 on the full set, descriptive only and with no
pre-committed margin.

Taken with v1.28: at a given ERG11 position, which substitution is made barely
matters; that the position was hit is nearly the whole story. **The composite
this line existed to reach -- severity combined with zygosity and copy number --
has no substitution-level severity signal to build on, and is not worth
pursuing.** Establishing that cost about four minutes of GPU time across both
arms.

### 2026-12-25 — the CHIF-NET cohort: 23 of 48 isolates now have calls

The dataset and URL fixes worked. Batches 3 through 7 completed, producing ERG11
calls, coverage, flagstat and an index for **23 distinct isolates**, every one
with all four outputs present. Coverage QC: median mean depth **138x** (range 92
to 141), median breadth **99.87%** (minimum 99.56%), and **no isolate below
20x**. Uniformly high quality.

Batches 1, 2, 8 and 9 remain in error, still carrying the pre-fix notebook with
no reference dataset attached, because the concurrent-session cap prevented the
corrected version reaching them before the pusher stopped.

**No genotype, allele depth or posterior has been inspected.** v1.24 runs once,
on all 48, and reading the calls now would spend the registered test for nothing.
Only QC metrics were read to establish that the data is usable.

### 2026-12-25 — batches 1, 2, 8 and 9 pushed with both fixes; one isolate unaccounted

All four now run the corrected notebook, verified live by pulling each kernel
back: the reference URL descends into the accession directory and
`harshinisuresha/calb-sc5314-reference` is attached. They cover the 24
accessions the completed batches did not.

**Reconciling the cohort exposed a gap worth recording.** Batch sizes are
7, 6, 6, 3, 6, 5, 4, 5, 6 -- 48 in total. Batches 3 to 7 covered 24 accessions
and produced output for 23. **SRR13587621 ran inside a batch that completed and
produced no ERG11 calls, no coverage and no flagstat.** The batch reported
success, so nothing flagged it; only counting accessions against outputs found
it. Cause not yet established, and it is recorded as an open gap rather than
rounded away. If the four now running all succeed, the cohort stands at 47 of 48
with that one isolate outstanding.

Arithmetic, stated so it can be checked: 23 with calls, 24 now running, 1
missing, 48 in the cohort.

### 2026-12-25 — SRR13587621 diagnosed and re-running; 48 is now reachable

The missing isolate was not a bad path or absent data. Batch 6's log shows
`FAILED: could not fetch a valid
https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR135/021/SRR13587621/SRR13587621_1.fastq.gz`
after all eight retries. That URL returns **HTTP 206 now**, and ENA's own file
report lists both mates at 658,405,351 and 711,408,034 bytes. The accession
convention was also correct: an eleven-character accession takes its last two
digits as the subdirectory, so `021` is right.

So the cause was a **slow transfer, not a missing file**. The notebook caps each
attempt at `--max-time 900` with `--speed-limit 1024`, and 658 MB inside 900
seconds needs about 730 KB/s sustained; a slower link fails every attempt
identically, which is what the log shows.

`kaggle/gong_repair_srr13587621` re-runs that isolate alone with the cap raised
to 3,300 seconds and attempts from 8 to 12, carrying both earlier fixes. Running.

**A completed batch is not evidence that every isolate in it completed.** Batch 6
reported success with four of five isolates done, and nothing surfaced the gap --
it was found only by counting accessions against outputs. Worth remembering for
the batches now running.

With this, the cohort can reach 48: 23 already called, 24 across batches 1, 2, 8
and 9, and this one.

## ESM against the continuous DMS selection coefficient, v1.31 — registered before any correlation is computed

**This exists because v1.28 and v1.30 were posed on a weaker version of the
data than was available, and that is my error rather than a property of the
question.** FungAMR's confidence-strength-3 rows for *C. albicans* ERG11 are a
full deep-mutational-scanning panel: 3,819 substitutions measured against **six
azoles** -- clotrimazole, fluconazole, isavuconazole, itraconazole, posaconazole
and voriconazole -- each carrying a continuous **selection coefficient** in the
`MIC` field, parseable in 22,914 of 22,914 rows, spanning -1.122 to +0.645.

The binary label v1.28 and v1.30 used is essentially the **sign** of that
coefficient: 95.0% sign agreement, with median +0.145 for the resistance label
and -0.351 for sensitivity. So both earlier arms thresholded a quantitative
measurement, discarding its magnitude and collapsing six drugs into one label.
Neither verdict is withdrawn -- each answered what it asked -- but neither asked
the stronger question the data supports.

**No new GPU work.** The ESM-2 650M masked-marginal LLRs computed for v1.28 are
reused unchanged. Nothing is re-scored, no model is swapped, and no filtering is
revisited; only the response variable changes, from a sign to the number the sign
came from.

**Primary, fixed now, and position-controlled on purpose.** v1.30 established
that position carries nearly all of the binary signal (0.9415) while
substitution identity carries almost none. The question that remains open, and
that a variant effect predictor exists to answer, is whether ESM tracks the
selection coefficient **beyond what position alone explains**. The primary is
therefore the **within-position Spearman correlation**: per-position means are
removed from both the LLR and the coefficient, and the correlation of the
residuals is computed, per drug.

**Signal is declared only if the within-position Spearman reaches |rho| >= 0.20
in at least four of the six drugs, each with a 10,000-replicate bootstrap 95% CI
excluding zero.** Four of six is required so that a single drug cannot carry the
claim.

The 0.20 bar is set below ESM-2 650M's typical published performance on
deep-mutational-scanning benchmarks, which is a reason to treat clearing it as
unremarkable rather than impressive, and failing it as informative.

**Secondary, reported and never substituted for the primary**: the raw
uncontrolled Spearman per drug, which position will inflate exactly as it
inflated the binary AUROC; and the between-drug consistency of the per-drug
correlations.

**Controls, fixed now.**
- Shuffled coefficients within each position: within-position rho must land
  within 0.00 +/- 0.03.
- Residue-identity-only predictor, same within-position construction. If
  identity alone matches ESM, the primary is uninformative whatever its value --
  the rule that decided v1.28, applied unchanged.

**Expected outcome, stated in advance: negative on the primary, and plausibly
positive on the secondary.** The raw correlation should look respectable because
position drives it; the within-position correlation is where v1.30 already found
nothing on the binarised form, and a continuous response may or may not recover
more. Saying this now is what stops a strong secondary being presented later as
if it were the finding.

**Not evaluable** if fewer than 30 positions carry at least 3 substitutions with
coefficients for a given drug, leaving the within-position construction
underpowered for it; or if the LLR and coefficient tables cannot be joined.

**What a positive licenses.** A statement that sequence likelihood tracks
quantitative azole fitness within a position, and the composite question
reopens -- but at the **position level**, which is where the signal demonstrably
lives, not the substitution level where v1.30 found none.

### 2026-12-25 — v1.31 result: POSITIVE

Within-position Spearman at or above the pre-committed 0.20 in **6 of 6 drugs**
(+0.3562 to +0.3968, every CI excluding zero), and significantly ahead of a
leave-one-out residue-identity baseline in **6 of 6** (+0.0612 to +0.0832, every
difference CI excluding zero, bootstrapped by resampling positions so the
predictors stay paired). Shuffled controls inside tolerance in all six. Four of
six was the requirement.

The within-position correlation is **higher** than the raw correlation in every
drug, so position was slightly masking this signal rather than inflating it --
the opposite of what the registration predicted.

**The registration's stated expectation was wrong in both directions**: it
predicted a negative primary and an inflated secondary; the primary passed and
the secondary came in lower. Recorded rather than smoothed.

**Two faults in my first controls, both found before reporting, both of which had
favoured ESM.** The identity baseline was fitted on the coefficients it was then
correlated against -- the same leak that inflated v1.28's baseline, made a second
time -- reading +0.4871 and beating ESM, which would have returned UNINFORMATIVE.
Leave-one-out gives +0.2784 to +0.3326. And identity was computed on one drug and
compared against ESM's best drug, with no test that the gap exceeded noise; each
drug is now compared against itself.

What this establishes is narrow and should stay narrow: ESM-2 650M tracks
quantitative azole fitness within a position, consistently across six azoles,
beyond both position and residue identity. The margin over identity is small.
The absolute values sit in the ordinary range for this model on
deep-mutational-scanning benchmarks, which the registration said in advance
should make clearing the bar unremarkable. v1.30's negative stands: the binary
task remains at chance within position. The continuous response recovers
magnitude, not class.

Full result: `data/validation/erg11_esm/selection_coefficient_result.md`.

### 2026-12-25 — SRR13587621: both my earlier diagnoses were wrong

The repair run failed identically, and the detailed log gives the real cause:

```
RuntimeError: failed: gzip -t /kaggle/temp/SRR13587621/SRR13587621_1.fastq.gz.part
gzip: ... not in gzip format
```

The download **completes** and the integrity check rejects it, so this was never
a timeout. Probing ENA directly: the same byte-range request returns the gzip
magic `1f8b` on four attempts out of five and an empty body on the fifth, and a
neighbouring run returns a **`403 Forbidden` HTML page** where file content was
asked for. ENA is rate-limiting intermittently and serving error pages with a
200-shaped body; the notebook stored one and `gzip -t` correctly refused it.

**Both earlier readings are withdrawn.** "A slow transfer, not a missing file"
was wrong -- raising `--max-time` to 3,300 treated a cause that was not
operating. "The file is broken at ENA" was also wrong -- the data is there and
serves correctly most of the time. The timeout increase was harmless but
irrelevant.

What the evidence supports instead: **concurrency against ENA is the likely
trigger.** The repair ran alongside four other batches all pulling FASTQ from
the same host out of Kaggle's address range, which is exactly the shape that
earns a 403. The next attempt should run **alone**, after the four batches
finish, and the fetch helper should treat a non-gzip body as a retryable
response rather than a completed download.

Recorded in this order because the first diagnosis was confident and wrong, the
second was confident and wrong, and only reading the full log rather than its
last line gave the cause.

### 2026-12-25 — the v1.31 LLR table was not reproducible until now

`data/validation/erg11_esm/erg11_esm_llr.tsv` is matched by `*.tsv` in
`.gitignore`, so the table the v1.31 report names, and that its reproduction
command reads, was never committed. The result could not have been reproduced
from a clean clone, while the report presented a command implying it could. The
repository's own manifest test caught this; I did not.

The LLR table and the label table are now tracked with `git add -f`.

## Severity-weighted allele dosage in the CHIF-NET cohort, v1.32 — registered before any zygosity call is inspected

*Plan SHA-256 at registration, computed over this file immediately before this
line was added:* `d5c5440c083983fa66a050b48fefc04a6c11fabe0c0f55de87a27380282d9e1f`

**Why this section exists.** v1.31 established that ESM-2 masked-marginal LLRs
carry real **within-position** signal against continuous DMS selection
coefficients for *ERG11*: within-position Spearman +0.36 to +0.40 across six
azoles, ahead of leave-one-out residue identity in 6 of 6 drugs, 3,819
substitutions. That licensed one specific follow-up and no others: if severity
is measurable per substitution, then the quantity this package actually cares
about may not be P(no wild-type copy) but **P(no wild-type copy) weighted by how
damaging the substitution is**. A homozygous mild substitution and a homozygous
severe one are the same number under v1.24 and different biological situations.

### How this differs from v1.24, which is registered and has not yet run

They are not the same test and v1.32 does not supersede v1.24.

| | v1.24 | v1.32 |
|---|---|---|
| asks | does dosage add to the **count** of substitutions | does **severity-weighted** dosage add to unweighted dosage |
| new term | `p_no_wt` | `severity x p_no_wt` |
| baseline | substitution count | **v1.24's own full model** |

v1.32's reduced model contains v1.24's full model plus a severity main effect.
So v1.32 cannot return positive merely by rediscovering v1.24's effect, and a
v1.24 null does not make v1.32 unrunnable — the interaction is identified
whether or not the main effect is.

**Ordering, fixed now: v1.32 runs only after v1.24 has run and been reported.**
v1.24 is a one-shot test on all 48 isolates and must not be contaminated by
anything learned here. No zygosity call is inspected for v1.32 before v1.24's
verdict is written.

### What was known when this was registered. Stated, not hidden.

- **I have seen every fluconazole MIC in this cohort**, exactly as disclosed in
  v1.24, and for the same reason: the within-genotype MIC spread is why this
  cohort was adopted at all. A reader must discount this section accordingly.
- **I have seen the TAC1 and clade columns**, and the 2x2 of interpretation
  against TAC1 status: 16 of 20 resistant isolates carry TAC1 GOF, against 1 of
  17 SDD and 4 of 11 susceptible. That association is why `tac1_gof` is a
  covariate here as in v1.24, and it is also the main reason this cohort is
  underpowered for an ERG11-only story (see the power section).
- **I have confirmed that all twelve of the cohort's functionally-supported
  substitutions are scored in the v1.28 LLR table, and I have deliberately not
  looked at a single one of their LLR values.** Coverage is what registration
  needs; the values are the predictor.
- **No zygosity call for any isolate in this cohort has been inspected.** As of
  registration 42 of 48 isolates have ERG11 calls produced; only coverage,
  depth and breadth QC have been read from them. No allele depth, no genotype,
  no P(no wild-type copy).

So the asymmetry is the same as v1.24's and slightly stronger: outcome fully
seen, **both** components of the predictor unseen.

### The registered hypothesis

Among isolates carrying a functionally-supported *ERG11* substitution, the
product of substitution severity and P(no wild-type copy) explains fluconazole
MIC **beyond what severity and P(no wild-type copy) explain as separate main
effects**.

### Unit, predictors and model

One row per isolate; `log2_mic` is the CLSI broth-microdilution fluconazole MIC
from Gong Table S1, spanning 11 doubling dilutions from 0.25 to 256 ug/mL,
parseable in 48 of 48.

- `severity` is the **v1.28 ESM-2 650M masked-marginal LLR** for the isolate's
  *ERG11* substitution, sign-oriented so that larger means more damaging,
  reused unchanged. **No new GPU work and no re-scoring.** Where an isolate
  carries more than one functionally-supported substitution, the maximum is
  taken, matching v1.24's rule for `p_no_wt`.
- `p_no_wt` is `BufferingEstimate.probability` at the same call, maximum across
  substitutions, identical to v1.24.
- `composite` is `severity * p_no_wt`, both standardised to mean 0 and unit
  variance **before** multiplication, so the interaction is not collinear with
  its own main effects by construction.
- `n_functional_subs`, `tac1_gof` and `chr5_cn` are exactly as defined in v1.24.

Models:

- reduced: `log2_mic ~ 1 + n_functional_subs + tac1_gof + chr5_cn + p_no_wt + severity`
- full:    `log2_mic ~ 1 + n_functional_subs + tac1_gof + chr5_cn + p_no_wt + severity + composite`

**Inference.** Freedman–Lane permutation (10,000, **seed 20261225**)
sign-flipping reduced-model residuals at the isolate level; isolate bootstrap
(10,000) for the `composite` coefficient's 95% CI; delta-AIC from the same fits.
Identical machinery to v1.24, different term.

### Decision rule, fixed now

- **Positive:** Freedman–Lane p below its **Holm-adjusted** threshold,
  bootstrap CI for the `composite` coefficient excludes zero, **and**
  delta-AIC < −2. All three, as in v1.18, v1.19, v1.23 and v1.24.

**Holm correction, and why registering this section created the need for it.**
v1.24 and v1.32 are two primary tests on the same 48 isolates against the same
endpoint. v1.24's multiplicity entry previously recorded that no other section
tested that cohort, and writing v1.32 is precisely what made that false. Two
primaries at 0.05 each put the family-wise rate near 0.0975, so the two take
Holm together: the smaller p is tested at 0.025 and the larger at 0.05, exactly
as v1.18's two cohort primaries were handled. Calling them separate families
because the tested terms differ would be the convenient reading rather than the
correct one — the cohort, the outcome and the covariates are identical. The
multiplicity table and `tests/test_multiplicity_table.py` were updated in the
same commit as this section, so the correction is recorded before either test
runs rather than chosen afterwards.

Note the direction of this: Holm makes v1.32 **harder** to call positive than
the bare rule would, and it was adopted because registering a second test on one
cohort demanded it, not because a result suggested it.
- **Negative:** all three criteria fail.
- **Not evaluable:** fewer than 30 isolates successfully called; fewer than 5
  heterozygous *ERG11* calls with P(no WT) < 0.95; fewer than 3 isolates in each
  of the resistant and susceptible strata; **or fewer than 4 distinct severity
  values among called isolates**, since a composite needs variation in both
  factors and Y132H alone accounts for 33 of 48 isolates.

### Power, and what a null here will and will not mean

**Computed before registration, from the published metadata only.** Fisher-z
power to detect a within-cohort correlation at alpha 0.05, two-sided:

| rho | n = 48 | n = 27 (TAC1-WT only) |
|---|---|---|
| 0.25 | 0.40 | 0.24 |
| 0.30 | 0.55 | 0.33 |
| 0.40 | **0.81** | 0.55 |
| 0.50 | 0.96 | 0.77 |
| 0.60 | 1.00 | 0.92 |

At n = 48 this cohort reaches 80% power only from about rho = 0.40 upward, and
the interaction term is tested after five other predictors, so the effective
figure is worse than the table's.

**Therefore, pre-committed now, before any result exists: a negative verdict on
v1.32 is UNINFORMATIVE about the composite, not evidence against it.** It rules
out a large effect in this cohort and nothing more. It will be reported as
"negative, underpowered" and it will not be described as showing the composite
does not work. v1.31's within-position rho of about 0.38 was measured on 3,819
DMS substitutions; nothing licenses assuming that magnitude transfers to 48
clinical isolates against MIC, and this paragraph exists so that a null cannot
later be presented as a finding in either direction.

**No pre-specified secondary.** The TAC1-WT subset is the obvious one and it is
deliberately not registered: at n = 27 it needs rho = 0.52 for 80% power, and
registering a second arm this underpowered invites reporting whichever of the
two looks better. One test, one verdict.

### What would make this evaluable that is not true today

Six isolates are still uncalled (b8's five, plus SRR13587621). The 30-isolate
floor is already cleared at 42, so v1.32 is evaluable on the cohort as it
stands; the remaining six change precision, not evaluability.

### 2026-12-25 — the CHIF-NET cohort is complete: 48 of 48

`SRR13587621` was fetched and called at 19:19Z by the solo repair, and the
cohort registered for v1.24 is now whole. The fetch log settles the diagnosis
that took three attempts to get right: **`fetched on attempt 1`** for both
mates. Nothing about the file or the link had changed; the only difference was
that no other kernel was pulling from ENA at the same time. The 403 HTML pages
were concurrency, as the third diagnosis said and the first two did not.

QC across all 48, read without touching a genotype: breadth of coverage ranges
99.80% to 99.97%, median 99.94%, so **none of the 48 falls below the registered
0.95 floor**. SRR13587621 itself came in at 129x mean depth, mean mapping
quality 59, mean base quality 37.6.

**v1.24 is therefore evaluable as registered, on all 48 isolates, for the first
time.** It has not been run. No allele depth, genotype or P(no wild-type copy)
from this cohort has been inspected, and none will be before the test runs once
on the complete set, as registered. v1.32 waits behind it.

### 2026-12-25 — v1.24 ran: NOT EVALUABLE, by one isolate

Run once on all 48, registered seed, 10,000/10,000. The floor was 5 calls with
P(no wild-type copy) < 0.95; the cohort gave **4**. Every other floor cleared:
48 of 48 called against a minimum of 30, strata R=20 / SDD=17 / S=11 against a
minimum of 3.

**Neither threshold is being moved.** Four against five converts to a running
test with a one-character edit, and that edit would not show in the output. The
5 and the 0.95 were fixed before any genotype in this cohort was seen, and they
stand. Not evaluable is the result.

The saturation is real, inspected only after the verdict: 42 of 48 isolates sit
at allele fraction >= 0.98 and **36 have exactly zero reference reads**, at
depths of 87 to 155, so this is not a coverage or caller failure. The four
heterozygous calls are clean rather than marginal, P(no WT) = 0.0000 at allele
fractions 0.287 to 0.562.

Three of those four are susceptible while carrying a functionally-supported
substitution and the fourth is resistant at 128 ug/mL. That is recorded in
`data/validation/gong_allele_dosage.md` and is explicitly **not** offered as
evidence; a floor of five exists so that four cannot be written up as a trend.

**v1.32 is also unevaluable on this cohort**, for the same reason and without a
separate run: a severity-weighted composite needs variance in both factors, and
the zygosity factor has almost none here. Its registration stands unchanged for
a cohort that can carry it.

**The fourth cohort to fail this way, and the pattern is now the finding.**
v1.18, v1.19, v1.23 and now v1.24 all died on predictor variance rather than
statistics. Published *C. albicans* resistance cohorts are composed of isolates
that have already completed loss of heterozygosity: by the time an isolate is
sequenced for being resistant, the buffered intermediate this library models is
usually gone. That is a reportable property of the available data and a sharper
statement than any of the four nulls on its own.

## P(no wild-type copy) predicts azole MIC in *C. dubliniensis*, v1.33 — registered before the data exist

*Plan SHA-256 immediately before this line was added:* `4ee435bd5aeb2830d92dad43f824ad176098c10abab85ddba1472eb351454767`

**Why this is registered now.** Five endpoints (v1.18, v1.19, v1.23, v1.24 and
the cross-sectional *C. tropicalis* arm) have died on predictor variance rather
than on statistics, and the sweep of 6,536 public whole-genome runs across four
*Candida* species established that no currently released cohort combines
retained heterozygosity with phenotype variance. One deposit plausibly does:
**PRJNA1347061**, the companion to bioRxiv 2025.10.23.684142 — 33 *C.
dubliniensis* isolates from 12 patients, per-isolate fluconazole MICs in its
Table 1, **16 of 33 at or above the fluconazole ECV**, and a mean of **9,124
heterozygous SNPs per isolate** (range 918-13,361). It is embargoed; ENA returns
zero runs and NCBI returns no items, re-checked 25 December 2026.

This section exists so that when those reads release, the test is already fixed.
Registering after seeing data is worth nothing, and this is the only remaining
route to the prediction that does not require a wet lab or a collaborator's
unpublished collection.

**Everything below is fixed now and will not be moved after the data arrive.**

### Primary endpoint

Spearman correlation between P(no wild-type copy) at FungAMR-matched *ERG11*
resistance variants and log2 fluconazole MIC, across isolates, one observation
per isolate (the maximum P(no wild-type copy) over that isolate's matched
variants).

- **Threshold: rho >= 0.30 with a 95% CI excluding zero.** Below that, negative.
- **Unit of independence: the patient, not the isolate.** 33 isolates come from
  12 patients; intervals are patient-cluster bootstrapped and permutation nulls
  permute whole patients. 33 observations are not 33 independent units.
- **Minimum evaluable cohort: 20 isolates with an ERG11 call and an MIC, from at
  least 8 patients, with at least 5 isolates carrying P(no wild-type copy) < 0.95.**
  The last floor is the one v1.24 failed; it is set to the same value for the
  same reason and is the floor this cohort was chosen to clear.

### Secondary, reported separately and not pooled

1. Does P(no wild-type copy) add to a presence-only baseline? Nested model
   comparison, presence indicator against presence plus P(no wild-type copy),
   with the **pre-committed margin of 0.05** in held-out log-loss. This is the
   "does it help" endpoint and it is the one the manuscript currently cannot
   answer.
2. Voriconazole as a second drug, where co-reported (11 isolates per Table 1).

### Named failure modes, stated in advance

- **The reported *ERG11* F126L is homozygous in Cd-8, Cd-9 and Cd-10.** If the
  resistant tail turns out to be homozygous throughout, this cohort fails the
  same way the previous four did, and that is a negative result, not a reason to
  switch endpoint.
- *C. dubliniensis* zygosity windows are not calibrated; the shipped presets are
  *C. albicans*. **If the windows must be re-derived, that is a deviation and is
  reported as one**, and the primary is re-run only once, under the re-derived
  windows, with this fact stated.
- Isolate-to-accession mapping is not published. **If it cannot be recovered
  unambiguously from the deposit, the test is NOT RUNNABLE** and is reported as
  such rather than run on a guessed mapping.

### What is already known, disclosed

The preprint's abstract, its Table 1 MICs and its heterozygosity summary have
been read. **No sequence data, no genotype and no allele depth from this cohort
has been seen, because none is available.** That is the cleanest registration
state this project has had, and it is an accident of the embargo rather than a
virtue.

### Ordering

v1.33 runs once, on release, before any exploratory look at the reads. No
zygosity call is inspected beforehand.

## Held-out predictive value of the measured phase law, v1.34 — registered before the comparison is run

*Plan SHA-256 immediately before this line was added:* `6bc60fa85da4d3b06f34863286d4fc4c352a25c7bdd12c0700196f0ba0fc309c`

**What this adds that v1.29 did not.** The phase law is currently reported as a
*fit*: five functional forms, pooled AIC, and a leave-one-isolate-out comparison
of model **ordering**. What has never been computed is the thing a user of the
library actually cares about — **how much better the measured prior predicts
real phase than the assumed 0.5 does, on data not used to fit it.**

This matters because the manuscript's standing weakness is that it demonstrates
a quantity is computable without demonstrating that computing it helps. This
endpoint is the one place where that can be answered against ground truth with
data already in hand: read-resolved phase is observed, so there is a truth label
for every pair.

**Honesty about the outcome, stated before running.** The direction of this
result is not in doubt and I am not pretending otherwise. The asymptote measures
0.097 and the assumption is 0.5, so the measured law will predict held-out phase
better. **The contribution is the magnitude, not the sign**, and this is
registered as a measurement of effect size rather than as a hypothesis test. A
registration that claims suspense it does not have is worse than none.

What is genuinely uncertain, and what the thresholds below are for:
1. whether the advantage **holds in every held-out isolate** or is driven by a
   subset;
2. whether the measured law is **calibrated** on held-out data or merely closer;
3. whether a **flat prior fitted to the training isolates** — not 0.5, just the
   pooled training trans rate — captures most of the gain, which would mean the
   step-dependence contributes little and the law's shape is decoration.

Point 3 is the real test and is the one I expect to be informative.

### Design

Six isolates with per-step cis/trans counts (`phase_law/counts.json`, steps 1-32).
For each isolate in turn: fit on the other five pooled, predict on the held-out
one, score against its observed counts.

**Three predictors, all scored identically:**
- **assumed**: p_trans = 0.5 at every step (the literature's fixed asymptote);
- **flat-fitted**: p_trans = pooled training trans rate, constant over steps;
- **measured law**: p(s) = A(1 - exp(-s/tau)) fitted on the training isolates.

**Primary metric: held-out binomial log-loss per pair**, lower better.

### Thresholds, fixed now

- **Measured law beats assumed in 6 of 6 held-out isolates.** Fewer than 6 is a
  negative result for the universality of the claim, whatever the pooled margin.
- **Measured law beats flat-fitted in at least 5 of 6**, and by a pooled margin
  of at least **0.002 negLL per pair**. Below that margin I will report that the
  step-dependence is not doing useful work and that a fitted constant is
  sufficient — which would be a real finding against the law's current framing in
  the manuscript.
- **Calibration**: the measured law's held-out expected calibration error across
  the 32 step bins must be **below 0.02** to be described as calibrated. Above
  it, it is "better ordered but not calibrated".

### Named failure modes

- **The flat-fitted prior wins or ties.** Entirely possible: most pairs are at
  small separations where the exponential has barely risen, so a constant near
  the small-step rate may fit nearly as well. If this happens the manuscript's
  phase-law section must be rewritten to report an asymptote rather than a law,
  and the two-parameter form loses its justification.
- **One isolate dominates.** SC5314 contributes 2.2M of the 12.9M pairs. Scores
  are reported per isolate and the pooled figure is weighted by pairs, so a
  single-isolate effect will be visible rather than hidden.
- **Step counts are not independent.** One het site joins many pairs within an
  isolate, so log-loss per pair overstates effective sample size. No p-value is
  computed from it and none will be; this is reported as an effect size with
  per-isolate spread, not as a test.

### 2026-12-25 — v1.34 ran: NEGATIVE, and the consequence registered for it has been carried out

Reported in `data/validation/phase_law/phase_law_heldout.md`. Three thresholds of
four cleared. The one that failed is the one this registration named as the real
test.

**Cleared.** The measured asymptote beats the assumed 0.5 in **6 of 6** held-out
isolates, pooled held-out negLL per pair 0.304551 against 0.693147 — a **56.1%
reduction** — with held-out calibration error 0.0065 against a permitted 0.02.
The fitted asymptote is stable at 0.0950 to 0.1000 across the six folds.

**Failed.** The pooled margin over a constant fitted to the training isolates is
**+0.001066**, against a margin of 0.002 fixed before the run. A flat prior
reaches 0.305617 and the saturating exponential 0.304551: an advantage of 0.35%.
The step-dependence is not doing useful work, exactly as named failure mode 1
anticipated, because most pairs sit at small separations where the exponential
has barely risen.

**The registered consequence is being carried out rather than argued away.** This
section said that if the flat prior won or tied, the manuscript's phase-law
section must be rewritten to report an asymptote rather than a law and the
two-parameter form loses its justification. Section 3.2 of
`manuscript/bioinformatics_original_paper.md` now reports a measured asymptote,
names the saturating form as a fit cross-validation does not support over a
constant, and states the 0.35% rather than omitting it. The 0.002 was not moved.

**What the paper gains from a negative verdict.** The surviving claim is smaller
and stronger: the unresolved-phase trans prior should be about 0.097 rather than
0.5, and substituting the measured value more than halves held-out prediction
error against read-resolved ground truth. That is now supported by out-of-sample
prediction rather than by in-sample fit, and it is the only demonstration in this
work that computing a quantity properly improves a prediction — the gap the
manuscript is otherwise honest about not filling.

No p-value is computed: one het site joins many pairs, so log-loss per pair
overstates the effective sample size. Reported as an effect size with per-isolate
spread.

### 2026-12-26 — the PLOS drafts are retired, not merely unsynced

The entry above records that `ploscompbiol_software_draft.md` was "kept but no
longer synced". That is no longer the arrangement. The two PLOS drafts
(`ploscompbiol_software_draft.md`, `ploscompbiol_research_draft.md`) and their
two cover letters have been deleted. Keeping an unsynced draft of the same
findings is a liability rather than an asset: it carried figure references and
section summaries that no longer match the registered record, and anyone reading
the repository had no way to tell which document was authoritative. The
submission target is `manuscript/bioinformatics_original_paper.md` and that is
now the only paper-length document describing these results.

Nothing analytical is retracted and no verdict is rewritten. The earlier entries
that cite those files by name are left exactly as written, because they record
what was true when the decision was taken; this note is the correction, in the
place the project puts corrections.

**The figures are deliberately kept.** Dropping the PLOS draft frees no figure.
All ten of the older figures were checked against every other tracked file
before deletion was considered, and every one of them is still referenced:
eight by `manuscript/latex/main.tex`, six by `supplementary_tables.tex`, one by
`main_original_paper.tex`, one by `examples/hmm_sbc.py` and one by
`data/validation/phase_law/figfit.py` and its README. `examples/make_manuscript_figures.py`
is kept for the same reason — it is the generator those LaTeX documents depend on.

**A gap this opens, recorded rather than fixed.** Both deleted cover letters
were addressed to PLOS Computational Biology. There is now no cover letter for
the Bioinformatics submission, and one will have to be written.

**A defect this does not fix.** `manuscript/latex/main_original_paper.tex` is
the LaTeX of the submission target and includes exactly one figure,
`fig2_missed_calls.pdf`, which belongs to the superseded figure set. None of the
five current figures appears in it. The markdown carries all five captions and
the figures themselves are regenerated and gated by
`notebooks/manuscript_figures.ipynb`; the LaTeX has not been brought into line.
This is the same staleness that makes `tests/test_manuscript_latex_in_sync.py`
skip, stated plainly so it is not mistaken for a figure-numbering slip.

## The LOH HMM's mean tract length, v1.35 — registered before the grid is scored

*Plan SHA-256 immediately before this line was added:* `817c27bfb8fb3939c70ebac23eb6f32a018548f112e52c063d940aa102d78860`

**The gap.** `src/mycoamr/zygosity/hmm.py:48` sets
`DEFAULT_MEAN_TRACT = 1_000_000` with the comment "A tract is expected to run
about a megabase". Every other constant in that module traces to something
measured; this one traces to an expectation. It is load-bearing:
`p_switch = min(0.5, window_size / max(mean_tract, window_size))`, so at 10 kb
windows the assumption fixes the transition probability at 0.01. A mean of
20 kb would make it 0.5 — a different model, not a tuned one.

**What the atlas already shows.** `atlas_feature_coincidence.md` measures
called tracts at a median of 20 kb near contig ends and 10 kb in the interior,
with 1.75-4.61% reaching 100 kb and a maximum of 330 kb. The prior expects
tracts 50 to 100 times longer than the longest observed. That descriptive
result is already committed and reported; this endpoint asks whether correcting
the prior changes anything a user would see.

**Why SBC does not already cover this.** Section 3.2 of the manuscript states
that simulation-based calibration "calibrates the posteriors under the model
family they assume". SBC draws its data from the same geometric prior it then
checks, so it cannot detect a prior that does not match reality. Passing SBC
and having a wrong mean tract length are not in conflict.

### Design

Input: `data/atlas_merged/atlas_windows.tsv.gz` — 115,104 windows, 81 runs,
42 studies, columns `run, study, contig, start, end, covered_bp, het, hom, loh`.

Leave-one-study-group-out over **6 folds**, splitting by study so that no study
contributes to both sides. For each fold: fit `mean_tract` on the training
studies by maximising the HMM's own marginal likelihood over a fixed grid, then
score the held-out studies.

Grid, fixed now: `mean_tract` in {20_000, 30_000, 50_000, 100_000, 200_000,
500_000, 1_000_000, 2_000_000}. The assumed value is a grid point so it can win.

**Primary metric: held-out negative log-likelihood per window of the LOH state,
lower better.** Compared between the assumed 1 Mb and the fitted value.

### Thresholds, fixed before the grid is scored

1. The fitted value must beat 1 Mb by **>= 0.002 nats per window**, pooled.
2. It must win in **>= 5 of 6 folds**.

Both must hold. If either fails the registered verdict is **NEGATIVE** and is
recorded as negative. The margin is the same one v1.34 used, chosen for that
reason and not tuned to this endpoint. **The grid will not be widened, the fold
count will not be changed, and the margin will not be moved after seeing the
result.**

### Secondary, pre-specified as secondary and not a success criterion

Change in the number of called LOH windows, and in P(no wild-type copy) at
panel-gene variants, between the assumed and fitted priors. Reported whatever
it shows. No threshold attaches to it.

### Three ways this returns null, written down in advance

1. **Circularity.** The 10-20 kb tract measurement comes from the same HMM that
   carries the 1 Mb prior. The prior favours long tracts and the measurement
   still came out short, so the direction is conservative, but the two are not
   independent and a clean answer may not be extractable from called tracts.
2. **Censoring.** A 10 kb median is one window at 10 kb resolution. The
   distribution is censored from below; the true mean could be smaller than any
   grid point, in which case the grid's lower edge wins trivially and the fit is
   uninformative rather than a finding.
3. **The likelihood may dominate.** With hundreds of het calls per window the
   emission term may swamp the transition prior, leaving the calls unchanged.
   That is a perfectly good result and will be reported as one: the prior was
   wrong and it did not matter.

No p-value is computed. Windows within a tract are not independent, so a
per-window count overstates the effective sample size; this is registered as an
effect size with per-fold spread, as v1.34 was.

## Scaling the orthogonal-caller comparison from 4 to 28 isolates, v1.36 — registered before any new isolate is called

*Plan SHA-256 immediately before this line was added:* `d9887f5d31284c7ad3098ce001396ab6ee5ead1ccd88f30cd80e3b1c4f4f90d1`

**Why.** Section 3.4 is the manuscript's most striking claim and it carries its
own refutation in the text: "Four isolates cannot establish a trend and the
perfect rank ordering they give would arise by chance one time in twelve; we
report the direction because it is the one the representation predicts, not as
a demonstration." The paper names the fix. This endpoint applies it.

**Isolates, fixed now.** DeepVariant has been run on 4. The 73-isolate scaled
benchmark supplies 69 more with bcftools calls already committed. The 24 taken
are the **first 24 by sorted accession**, chosen by that rule and no other, so
the set cannot be curated after seeing any result:

```
SRR11235415 SRR11235420 SRR11235431 SRR11235432 SRR11347407 SRR11347408 SRR11347409 SRR11347413 SRR12130697 SRR12969466 SRR12969469 SRR12969475 SRR12969476 SRR12969478 SRR13587587 SRR13587591 SRR13587609 SRR13587615 SRR13587617 SRR13587623 SRR13587668 SRR13587728 SRR13587756 SRR13587758
```

Total after this run: 28. Any isolate whose kernel fails is reported as a
failure with its reason and is **not** replaced by another, because replacing
failures with successes is how a curated set is built by accident.

### The circularity this endpoint must avoid, and how

The obvious test — correlate the posterior's advantage
(`map_agreement - gt_agreement`) against isolate difficulty
(`1 - gt_agreement`) — is **mechanically positive**: `gt_agreement` appears on
both sides, so regressing a difference on its own negated term manufactures
correlation from nothing. The 1.8-to-12.3 percentage point spread quoted in
section 3.4 is vulnerable to exactly this. **That test is therefore not the
primary and will not be reported as evidence.**

**Primary, free of the shared term.** Regress `map_agreement` on
`gt_agreement` across the 28 isolates. The null is **slope = 1**: the posterior
degrades on hard isolates exactly as the caller does. The claim in section 3.4
predicts **slope < 1** — the posterior is attenuated against isolate difficulty.
Nothing is differenced, so no term is shared.

### Thresholds, fixed before any isolate is called

1. The **upper bound of the 95% bootstrap CI on the slope must fall below 1**
   (10,000 resamples over isolates, seed 20261226).
2. The posterior must hold its advantage in **>= 24 of 28** isolates.

Both must hold. If either fails the verdict is **NEGATIVE** and the manuscript's
"in all four isolates with no exception" is weakened in the revision, not
restated. **The isolate set will not be extended, the slope null will not be
moved off 1, and 24-of-28 will not be relaxed after seeing the result.**

### Secondary, pre-specified as secondary

Expected calibration error against the other caller's genotype, per isolate, and
whether the het-versus-hom-alt concentration of disagreement reported in section
3.4 survives at 28. Reported whatever it shows; no threshold attaches.

### Three ways this returns null, written down in advance

1. **The slope is 1.** The posterior may degrade on hard isolates just as the
   caller does, and the four-isolate ordering was the one-in-twelve coincidence
   the paper already warned it might be. This is the most likely null and it
   would require editing section 3.4 downward.
2. **Study confounding.** The original 4 and the new 24 come from different
   studies, so a slope below 1 could track sequencing depth or library
   preparation rather than the representation. Per-study spread is reported
   alongside the pooled slope for this reason; if the effect lives in one study
   it is reported as living in one study.
3. **Agreement is not accuracy.** This endpoint cannot become an accuracy claim
   however it lands, because neither caller is a reference truth. The existing
   sentence in section 3.4 saying so stands unchanged whatever the slope is.

No new accuracy claim is licensed by this endpoint under any outcome.

### v1.35 result — the prior is wrong by tenfold and it barely matters

Run 2026-12-26, `examples/loh_tract_length.py`, artifacts
`data/validation/loh_tract_length.{json,md}`.

**Primary: POSITIVE, and not marginally.** The fit lands on **100,000 bp in
every one of the six folds**, never on the assumed 1,000,000. Pooled held-out
gain **+0.1154 nats per window** against a registered margin of 0.002 — fifty-
eight times the threshold — and 6 of 6 folds clear it against a registered 5.
The assumed value was on the grid and lost in every fold.

The fitted 100 kb is an **interior** grid point, not the lower edge, so
registered null 2 (censoring at the 10 kb resolution floor) does not apply: the
data had 20,000 and 30,000 available and did not choose them. It is worth
noting that 100 kb is still five to ten times the 10-20 kb median of called
tracts, so the likelihood prefers a prior that sits between the assumption and
the observed tract lengths rather than at either.

**Secondary: the calls barely move.** 31,255 windows called LOH at 1 Mb against
31,450 at 100 kb, of 113,680 scored; **385 windows change call, 0.34%**. This
is registered null 3 almost exactly — "the emission term may simply swamp the
transition prior, in which case the calls barely move... the prior was wrong and
it did not matter."

**So both halves landed, and the honest headline is the pair.** The transition
prior is mis-specified by an order of magnitude, the held-out likelihood says so
without ambiguity, and a user's LOH calls move by a third of a percent. That is
a robustness result, not a correction: the HMM's posterior is dominated by the
Poisson emission term at the het depths these isolates carry, which is why a
tenfold error in the geometric prior survives in the output. It should be
reported that way and not as a bug fix.

P(no wild-type copy) at panel genes was **not computed**. It needs the
`annotate_vcf` path over per-isolate VCFs and the atlas carries only window
counts. Recorded as not computed rather than quietly dropped from the
secondary.

**Correction to this section's own design, found on running it.** The
registration says the atlas carries 42 studies and splits folds by study "so
that no study contributes to both sides". The merged atlas actually carries
**81 runs across 81 studies — one run per study**. Leave-one-study-out is
therefore identical to leave-one-run-out here, and the study-level grouping
provides no protection beyond what run-level grouping already gives. It does
not invalidate the held-out comparison, since held-out runs are genuinely held
out, but the stated rationale for grouping by study is vacuous on this artifact
and the "42 studies" figure in the design above is wrong. One run of 81 was
refused by the library's own heterozygous-diploid floor and is excluded, which
the artifact names.

### v1.36 scoring note, written before the result existed

`examples/score_v136_slope.py` was committed before the 28-isolate inputs were
assembled, so the protocol could not be shaped by the answer. It was checked
against three synthetic sets with known slopes: data generated at a true slope
of 1 returns 1.0006 with a 95% CI of 0.9851 to 1.0149 and the verdict NEGATIVE;
data generated at 0.3 returns 0.3002 with a CI of 0.2828 to 0.3156 and the
verdict POSITIVE; and a set with a slope far below 1 but an advantage in only
20 of 28 isolates returns NEGATIVE, confirming both thresholds bind
independently. The seed, the resample count, the slope null of 1 and the
24-of-28 floor are the registered ones and are not arguments.

## Does fluconazole selection drive loss of the wild-type copy at azole loci? v1.37 — registered before a single read is downloaded

*Plan SHA-256 immediately before this line was added:* `2cda1fdcb2ab6d1dbcb2bd0ed7f9e7ab3107d58e8ff6a1ad5c11471731f4669c`

**Why this endpoint and not the one we wanted.** Six registered endpoints
returned nulls, and the manuscript attributes them to the archive rather than
the model: no public cohort combines retained heterozygosity with phenotype
variance. A screen of the last year of deposits
(`data/validation/new_cohort_screen.md`) confirmed that claim and turned up no
cohort that can test the clinical prediction. It did turn up a design that can
test something smaller and adjacent, and this registration is for that and
nothing more.

**The scope limit, stated before any result exists.** These are laboratory
lineages of a laboratory strain under laboratory selection. **A positive result
here supports a mechanism and does not support a clinical claim**, and it does
not reverse, soften or replace any of the registered nulls. It will not be
written up as though it did. If the manuscript reports this at all it reports
it as a mechanistic observation in evolved lineages, with that sentence
attached.

**Data, fixed now.** PRJNA1394484 (*Cell* 2026, PMC13293528), the
*C. albicans* arm only: **51 runs**, separated from the project's 102
*S. cerevisiae* runs by NCBI per-run organism because ENA returns no tax_id
for this project. The split by the archive's own sample titles is **47
lineages evolved in 0.7 ug/mL fluconazole** and **4 untreated parents**:

```
parents (4):  SRR36652814 SRR36652816 SRR36652820 SRR36652821
```

The remaining 47 are the evolved arm. Group assignment comes from the
deposited sample titles and from nothing else. Any run whose calling fails is
reported as a failure with its reason and is **not** replaced, because
replacing failures with successes is how a curated set gets built by accident.

**Loci, fixed now by rule.** The 10 genes in this project's own committed
*C. albicans* panel whose `drug_classes` contains `azole`:

```
CDR1 CDR2 ERG11 ERG251 ERG3 ERG6 MDR1 MRR1 TAC1 UPC2
```

Selected by that rule, not by hand, and not revisited after any result. The
panel's 4 non-azole genes (FKS1, FUR1, FCY1, FCY2) are the **negative-control
locus set** described below.

### Primary endpoint

Mean P(no wild-type copy) across the 10 azole loci, per run. **One-sided
permutation test** of the difference in group means, evolved minus parents,
10,000 permutations, **seed 20261227**, alternative = evolved greater.

**The null is no shift**: fluconazole selection does not measurably drive loss
of the wild-type copy at azole loci over this experiment's duration. That is
the outcome this registration expects, on the same reasoning as every null
before it — 0.7 ug/mL is below the SC5314 MIC and the lineages were not
selected to fixation for resistance.

### Thresholds, fixed before any read is downloaded

1. Permutation **P < 0.05**.
2. Difference in mean P(no wild-type copy) **>= 0.10**.

Both must hold. Either failing gives **NEGATIVE**, which will be reported as
such. A statistically significant shift of 0.02 is not a finding and the
second threshold exists so that it cannot be presented as one.

### The falsification check this endpoint must pass

A genome-wide rise in homozygosity under any stress would move the azole loci
without being about azoles at all. So: the same statistic is computed on the
**4 non-azole panel genes**, for which no drug was applied. **If the
non-azole set moves by >= 0.10 as well, the primary is reported as
uninterpretable rather than positive**, whatever its P-value. This check can
veto a positive result; it cannot create one.

### Secondary, descriptive, no thresholds and no verdicts

Per-gene breakdown; genome-wide LOH tract burden in 10 kb windows for both
arms; and the `hsp104` wild-type against null split, which the source paper
treats as its own contrast. None of these can change the primary verdict.

**Power, stated honestly.** The baseline rests on **4 near-isogenic parents**.
That is a weakly estimated ancestral state, and a null here is therefore weak
evidence of absence rather than evidence of no effect. The registration says
so now so that a null is not later dressed up as a disproof.

**Scorer.** `examples/score_v137_loh_selection.py`, to be written and
committed **before** any run is called, and validated on synthetic sets with
known shifts, exactly as the v1.36 scorer was.

### v1.37 addendum — two gaps closed before any run was called (2026-12-26)

*Plan SHA-256 immediately before this addendum:* `1e6e09099adcfcc85e0d0c035590c4d3a3e8b58b77a519e91319b61f13c7998c`

Writing the annotation step exposed two things the registration above left
unspecified. Both are fixed here **before any VCF exists**, which is the only
honest time to fix them. Neither relaxes a threshold and neither can turn a
negative into a positive.

**1. A locus with no called resistance variant contributes 0.** The
denominator stays fixed at 10 azole loci and 4 control loci for every run. A
lineage with no resistance variant at *ERG11* has not lost its wild-type copy
there, so 0 is the faithful value; and a fixed denominator keeps the arms
comparable, where a denominator that varied with each run's variant count
would conflate variant count with zygosity. The statistic is therefore a
**per-run burden**, not a per-variant average, and will be described that way.

**2. A locus with several variants takes the maximum.** The question at a
locus is whether its wild-type copy is gone, so the strongest evidence at that
locus is the right summary. Mean across variants at one locus would let a
second, well-buffered variant mask a first, unbuffered one.

**The confound this creates, and the companion that exposes it.** Because
absent loci score 0, a run with *more* azole-locus variants scores higher even
with no change in zygosity at all — and fluconazole selection is expected to
generate azole-locus variants. The non-azole control set does not fully cover
this, because the drug acts specifically on the azole loci. So two further
quantities are **mandatory in the report**, not optional:

- the mean number of azole loci carrying a resistance variant, per arm;
- the mean P(no wild-type copy) **conditional on a variant being present** at
  the locus, per arm.

**Interpretive rule, fixed now.** If the primary passes both thresholds while
the conditional mean does **not** differ between arms by at least 0.10, the
result is reported as **driven by variant burden rather than by zygosity**,
and the buffering interpretation is not claimed. Like the control-set check,
this can only downgrade a positive; it can never create one.

### v1.37 note — the primary threshold is strict, recorded before the cohort is called (2026-12-26)

Exercising the builder on four already-called *C. albicans* isolates from
McTaggart 2020 — **not** the v1.37 cohort, which had not finished calling —
showed a property of the fixed-denominator statistic worth recording before
any v1.37 result exists, so that it cannot later read as excuse-making.

All four isolates carried a called resistance variant at **one** azole locus,
*ERG11*, and none at the other nine. Two retained a wild-type copy
(conditional P = 0.100, 0.100) and two had lost it (0.9995, 1.0000). The
fixed-denominator means were therefore 0.0100, 0.0100, 0.0999 and 0.1000:
a tenfold separation in the conditional quantity compresses to a difference
of about 0.09 once nine empty loci are averaged in.

**Consequence.** If v1.37's lineages likewise carry variants at one azole
locus, the fixed mean cannot exceed 0.1 even when the wild-type copy is
completely gone, so the registered threshold of 0.10 is at the very edge of
attainability and the primary is close to a one-sided impossibility. **The
threshold is not being moved** — it was committed before the data and it
stands. What follows is that a NEGATIVE verdict on this endpoint will be weak
evidence about zygosity rather than strong evidence against it, and the report
must say so rather than present a null as a refutation.

This is also why the addendum's conditional companion is mandatory: on these
four isolates the conditional quantity separates the groups by about 0.90
where the primary separates them by 0.09. The conditional figure carries no
threshold and no verdict, and nothing here changes that.

## Allele dosage at *ERG11* in the Fan 2023 global cohort, v1.38 — registered before any read is fetched and before the zygosity-by-MIC cross-tab is opened

*Plan SHA-256 immediately before this line was added:* `c4548fb6adc3336d87492bde8a8429b413ef9ade3e755138a846330565f6b342`

**This is the section v1.24 said would be required.** v1.24 declared: "the full
370 would be ~302 GB and is explicitly **not** being attempted; this
registration covers the 48 only, and extending to all 370 would require its own
section rather than being folded in afterwards as though planned." This is that
section, on a different and larger cohort, and it does not amend, re-run or
supersede v1.24. v1.24's NOT EVALUABLE verdict stands exactly as reported.

**Why this cohort and why now.** v1.24 failed its floor by one isolate: five
calls with P(no wild-type copy) < 0.95 were required and four were found,
because 42 of 48 isolates sat at alternate allele fraction >= 0.98. This plan
recorded Fan et al. 2023 and set it aside with the expectation that it would
"fail on the same step, at a larger n". **That reasoning was wrong in direction:
the floor is a count, not a rate, so a larger n is what clears it.** Opening
Supplementary Data 2 shows 119 carriers of an *ERG11* key substitution, of which
Fan report 92 heterozygous and 27 homozygous — the reverse of the earlier
saturation, plausibly because this is a global collection rather than one
national invasive-isolate series.

### Disclosure, before the hypothesis is tested

Weaker than a blind design and stated so a reader can discount it, as v1.24 and
v1.32 did.

- **Seen:** the count of *ERG11* substitution carriers (119); Fan's own
  heterozygous/homozygous split among them (92/27); the cohort-wide fluconazole
  MIC distribution (19 distinct values, 0.12–1024 mg/L, 612 isolates);
  the column headings of both supplementary files.
- **Not seen, and not opened until this section was written:** any
  cross-tabulation or per-isolate pairing of zygosity against MIC, and any
  association between them.

**The cohort definition is not selection on the outcome.** Membership is
"Fan et al. report an *ERG11* key substitution for this isolate", taken from
their published column and applied without reference to MIC. The criterion is
theirs, not ours, which is a stronger guarantee than v1.24 had.

### Species scope, fixed now

This cohort is ***C. tropicalis***. The manuscript's headline species is
*C. albicans*. A positive result here is **a replication of the quantity's
value in a second species, not a demonstration in the headline species**, and
will be written up that way or not at all.

### The registered hypothesis

Among isolates carrying an *ERG11* key substitution, P(no wild-type copy) at
that call explains fluconazole MIC beyond what the presence and number of such
substitutions explains.

**Zygosity is re-derived from the reads by this package and Fan's
`ERG11 Heterozygosity` column is never used as the predictor.** Their column
describes the cohort and nothing else. Using it would test their pipeline
rather than ours, and would risk circularity if their call was derived in any
way that tracks MIC.

**Cohort.** The carriers in `data/fan2023/supplementary_data_2.xlsx` that have
both a fluconazole MIC and an SRA accession; reads from `PRJNA946688`. The
exact accession list is written to `data/fan2023/v138_cohort.tsv` **before any
read is fetched**. Any run whose calling fails is reported as a failure with
its reason and is **not** replaced.

**Unit and model.** One row per isolate; `log2_mic` from Fan's fluconazole
column.

- reduced: `log2_mic ~ 1 + n_erg11_subs + erg11_cn + aneuploidy`
- full:    `log2_mic ~ 1 + n_erg11_subs + erg11_cn + aneuploidy + p_no_wt`

`erg11_cn` is Fan's reported *ERG11* copy number and `aneuploidy` their
reported aneuploidy flag, both covariates and **not filters**, mirroring
v1.24's treatment of `chr5_cn`. `p_no_wt` is this package's
`BufferingEstimate.probability` at the *ERG11* call, maximum across
substitutions where an isolate carries more than one, exactly as in v1.24.

**Censored MICs, fixed now.** Fan report censored values (`<8`, `>=8`, `>64`,
`>=64`, `>256`). The primary **includes them at their boundary value**, which is
standard for susceptibility data and avoids dropping the high-MIC tail that
censoring preferentially creates. A registered sensitivity analysis excludes
them. If the two disagree in verdict, **both are reported and the primary
stands**.

**Inference.** Freedman–Lane permutation (10,000, seed 20261228) sign-flipping
reduced-model residuals at the isolate level; isolate bootstrap (10,000) for the
increment coefficient's 95% CI; delta-AIC from the same fits. Identical
machinery to v1.24.

**Decision rule, fixed now — the same three conditions as v1.24, unchanged.**

- *Positive:* Freedman–Lane p < 0.05, bootstrap CI for the `p_no_wt`
  coefficient excludes zero, **and** delta-AIC < −2. All three.
- *Not evaluable:* fewer than 30 isolates successfully called, fewer than 5
  heterozygous *ERG11* calls with P(no WT) < 0.95, or fewer than 3 isolates in
  each of the resistant and susceptible strata.
- *Equivalence:* against the same SESOI of |β| = 1.0 log2(MIC) fixed in
  `examples/p_no_wt_equivalence.py` on 2026-12-24, not revisited here.

**No secondary endpoint is registered.** v1.24 had one and it is not carried
over, because the subgroup that motivated it is specific to that cohort.

### The ways this fails, written before the data exist

1. **Our calls disagree with Fan's.** Their 92 heterozygous may not survive
   re-derivation from the reads at our thresholds. If fewer than 5 clear
   P(no WT) < 0.95, the `not evaluable` branch fires again, and that is a
   reportable finding about published zygosity calls rather than a reason to
   adopt their column.
2. **Copy number absorbs it.** If `erg11_cn` explains the residual and
   `p_no_wt` adds nothing, the answer is gene amplification — which is the
   paper's own thesis, tandem duplication — and the honest report says so.
3. **The effect runs backwards.** If high-MIC isolates are the heterozygous
   ones, the buffering thesis is contradicted in the largest cohort yet
   examined, and that is the result.

**Each is a result to report, not a reason to re-cut the cohort.** The cohort
definition, model, covariates, decision rule and SESOI are fixed as of this
section.

**Compute, declared.** Only carriers need calling, not all 459 public runs:
roughly 119 runs at about 1.4 GB each, near 170 GB, which is comparable to
work already done here. The remaining 340 runs are **not** being called and
extending to them would require its own section.

**Status: registered, unrun.** No read fetched, no BAM built, no call made, and
the zygosity-by-MIC cross-tab unopened.

---

## v1.39 — Does the posterior carry information, or merely avoid tracking difficulty?

Registered 2026-12-28, after v1.36 scored POSITIVE and before this endpoint's
scorer was run on a single isolate.

### Why this exists

v1.36 asked whether the posterior's accuracy degrades with isolate difficulty
and found that it does not: slope 0.0079, CI upper 0.086, advantage in 27 of
28. That result stands and is not reopened here.

But `data/validation/v136_null_audit.md` records a negative control that
v1.36's criteria do not reject. A predictor that **ignores the data entirely**
and emits one constant answer has no variance, so its slope is exactly 0 and
criterion 1 passes; at the observed mean agreement it also beats the hard
caller on 28 of 28, so criterion 2 passes. An information-free predictor
clears the registered test. v1.36 is therefore necessary but not sufficient:
it shows the posterior is not the hard caller relabelled, not that the
posterior knows anything.

This endpoint is built so that the constant predictor fails **by
construction**, not by luck of the data.

### The test

For every site both callers scored in an isolate, mycoamr's posterior gives a
probability vector over (0/0, 0/1, 1/1) from the read counts. Proxy truth is
the orthogonal caller's genotype at that site. Proxy truth is not truth: it
carries the same caveat as v1.36, and genuine caller differences in read
counting appear here as posterior error.

Primary metric: the **multiclass Brier score**, a strictly proper scoring
rule, of the posterior against proxy truth, computed per isolate.

Comparator: **climatology** — the single constant probability vector equal to
that isolate's own empirical genotype frequencies. This is the most
favourable constant available, fitted in-sample on the very data it is scored
against, so the comparison is deliberately stacked against mycoamr.

    BSS = 1 - Brier(posterior) / Brier(climatology)

### Pre-committed criteria

1. The 95% bootstrap CI on the mean BSS, resampling **isolates** (10,000
   resamples, seed 20261228), must have a **lower bound strictly above 0**.
2. BSS must be **> 0 in >= 24 of 28** isolates.

The 24-of-28 bar is v1.36's, reused unchanged rather than chosen for this
endpoint, so it cannot be tuned to the answer.

### Why a constant fails by construction

A predictor that ignores the data and emits a constant vector is exactly
climatology when that constant is the base rate, giving BSS = 0, which fails
criterion 1 (strictly above 0 required) and criterion 2. Any other constant is
worse, because climatology minimises the Brier score among constants. Perfect
calibration does not rescue it: climatology is perfectly calibrated and still
scores 0. Only **sharpness** — real information about which site is which —
beats it. That is the property v1.36 could not test.

### What would make this NEGATIVE, and it is a real possibility

The posterior is computed from read counts, and proxy truth is another
caller's genotype, also from reads, so some shared-information advantage is
expected. Against that, the posterior can lose outright: a strictly proper
score punishes confident errors hard, and if the posterior is overconfident
at low depth, or its priors are wrong for this species, its Brier can exceed
climatology's and BSS goes negative. v1.35 already found one of its priors
wrong by tenfold. A NEGATIVE here would say the posterior's probabilities are
not trustworthy as probabilities, whatever v1.36 showed about their ranking.

### Fixed before the run

The metric is the multiclass Brier score and will not be switched to log loss
after seeing it. Climatology is the per-isolate empirical frequency and will
not be redefined. The isolate set is the same 28 as v1.36, with the same
disclosed Coste dependence, and will not be extended, trimmed or reweighted.
Neither threshold moves. A failure to score an isolate is reported, not
replaced.

---

## v1.40 — Does the posterior beat a thresholding rule, on isolates nobody has looked at?

Registered 2026-12-28, before any DeepVariant call exists for this cohort.

### Why this exists

v1.39 is POSITIVE and its criteria are sound: an information-free constant is
climatology, scores exactly 0, and fails by construction. But
`data/validation/v139_audit.md` records that climatology is weak. A crude
allele-fraction rule with no model -- thresholds at 0.2 and 0.8, flat 0.9 on
the chosen class and 0.05 on the others -- scores mean BSS +0.9185 and beats
climatology on 28 of 28. A bar that rule clears cannot carry the claim.

Against that rule the posterior was ahead by mean +0.0563 in 27 of 28. That
comparison was computed **after** v1.39's result, so it is exploratory and
cannot be written up as registered. This endpoint is its confirmatory form,
on isolates whose posteriors have not been computed by anyone.

### The cohort, and why it needs new calls

The v1.38 *C. tropicalis* cohort -- the **Fan 2023 global cohort**,
`data/fan2023/v138_cohort_resolved.tsv`, 119 resolved runs: a different
species from the manuscript's headline *C. albicans*, a different study, and
no posterior from it has been scored.

**Correction, same day, before any call was made.** This section first named
BioProject PRJNA865384, which is Keighley 2022, not this cohort. The error
came from the v1.38 notebooks' markdown header, which still carries the
*C. tropicalis* template's original study and batch numbering; the code and
the accessions were always Fan 2023. The operative definition below -- the
first 28 accessions in sorted order of the v1.38 cohort -- selects exactly
the same isolates either way, because it was defined by reference to the
cohort file and never by the BioProject number, so no part of the test
changes. The 28 are pinned here to remove any remaining ambiguity:

    SRR12823711 SRR12823723 SRR20760346 SRR20760347
    SRR20760357 SRR20760358 SRR20760369 SRR20760377
    SRR20760397 SRR20760408 SRR20760416 SRR20760417
    SRR23915232 SRR23915238 SRR23915240 SRR23915242
    SRR23915244 SRR23915258 SRR23915261 SRR23915264
    SRR23915276 SRR23915283 SRR23915290 SRR23915294
    SRR23915299 SRR23915302 SRR23915305 SRR23915307

That cohort is currently called by bcftools alone. Scoring a posterior built
from bcftools' own AD against bcftools' own genotypes would be circular, so
this endpoint requires an orthogonal caller: DeepVariant, with the same
containerless build and `--model_type=WGS` used for v1.36, against the
*C. tropicalis* MYA-3404 reference.

Isolates: the **first 28 accessions in sorted order** of the v1.38 cohort,
fixed now so the set cannot be chosen after the fact. A run that fails to
call is reported, never replaced. If fewer than 24 isolates yield calls the
endpoint is **NOT EVALUABLE** -- neither POSITIVE nor NEGATIVE.

### The test

Per site scored by both callers: the posterior from DeepVariant's read
counts, and proxy truth from the bcftools genotype, exactly as v1.39.
Multiclass Brier score throughout.

The comparator is no longer climatology but the AF rule, **fixed here in
full**: allele fraction below 0.2 is 0/0, at or above 0.8 is 1/1, between is
0/1; the chosen class gets 0.9 and the others 0.05 each; zero depth gives a
flat third. These constants are those used in the v1.39 audit and are not
adjustable.

Per isolate, the paired difference

    delta = Brier(AF rule) - Brier(posterior)

is positive when the posterior is better.

### Pre-committed criteria

1. The 95% bootstrap CI on mean delta, resampling **isolates** (10,000
   resamples, seed 20261228), must have a **lower bound strictly above 0**.
2. delta must be **> 0 in at least 24 of 28** isolates.

The 24-of-28 bar is v1.36's and v1.39's, reused unchanged for the third time
rather than chosen for this endpoint.

### What would make this NEGATIVE

The exploratory margin was +0.0563, which is small beside the 0.9185 both
methods score against climatology: the two predictors agree far more than
they differ. A margin that size need not survive a different species, whose
heterozygosity structure and depth profile differ, and *C. tropicalis* is not
the obligate heterozygous diploid *C. albicans* is. If the posterior's priors
are miscalibrated for this species it can lose outright, as v1.35 found one
prior wrong by tenfold. A NEGATIVE here would mean the probabilistic
treatment earns nothing over thresholding where it has not been tuned, and it
would be reported as plainly as a POSITIVE.

### Fixed before the run

The comparator rule and its constants, the metric, the isolate set and its
sort order, both thresholds, and the NOT EVALUABLE condition. None moves
after a number is seen. v1.39's verdict is not restated in light of this.

## v1.41 — Does the measured *trans* asymptote replicate in a second species?

*Plan SHA-256 immediately before this line was added:* `b2d32f2278bd191a488a9665c723e0cff1f4eef783489aaad7659d16cf7d78fa`

Registered 2026-12-31, **before any alignment, kernel or scorer for this
endpoint exists**, and before any *C. tropicalis* BAM has been built.

### Why this exists

Section 3.3 is now the paper's lead result: the unresolved-phase *trans*
asymptote is **0.097 (95% CI 0.090-0.104)**, 5.2-fold below the 0.5 that
published practice assumes, and substituting it cuts held-out phase log-loss by
56.1% in six of six isolates. It is the one result here shown to improve
prediction against ground truth on data excluded from its own fit, and the one
that does not depend on buffering affecting phenotype.

Its weakness is the obvious one. The measurement rests on **six isolates of a
single species** -- SAMN53807987, SAMN53807988, SAMN53807991, SAMN53807993,
SAMN53807995 and SC5314, five of them consecutive samples from one study plus
the reference strain. The paper currently says the number is "directly usable
by anyone phasing *C. albicans*", which is as far as six isolates of one
species can carry it. A reviewer will ask whether 0.097 is a property of
*C. albicans*, of that study's isolates, or of heterozygous diploid fungal
genomes generally. We do not know, and this endpoint asks.

### The isolates, fixed here

The **12 accessions ranked 29th to 40th in sorted order** of the resolved
v1.38 *C. tropicalis* cohort (`data/fan2023/v138_cohort_resolved.tsv`).
Ranks 1-28 are the v1.40 set; taking the next twelve in the same fixed order
means the replication set is defined by position, not chosen after any
measurement:

    SRR23915309 SRR23915310 SRR23915324 SRR23915325
    SRR23915339 SRR23915344 SRR23915351 SRR23915353
    SRR23915357 SRR23915358 SRR23915362 SRR23915363

*C. tropicalis* MYA-3404, `GCF_000006335.3_ASM633v3`, digest
`ab3ff7d089c5089d`: the reference already fingerprinted for v1.38 and v1.40.
A run that fails to produce a measurement is reported, never replaced.

### The measurement

Identical to Section 3.3's, through the package's own supported entry point --
`mycoamr calibrate` / `calibrate_trans_prior`, the same code that produced
the archived *C. albicans* artifacts. Reads aligned with the same bwa path used
for v1.38, heterozygous sites called with bcftools, read-resolved heterozygous
pairs extracted from the BAM. **DeepVariant is not required**: this endpoint
needs read-backed phase, not an orthogonal caller.

### Pre-committed criteria

**NOT EVALUABLE** unless at least **8 of the 12** isolates yield a measurement
with at least **100,000 read-resolved pairs** each. Below that the endpoint
returns neither a replication nor a failure.

1. **Primary — is the published assumption wrong in this species too?**
   The pooled *C. tropicalis* asymptote's **95% CI upper bound must lie below
   0.25**, i.e. at least twofold below the assumed 0.5. This tests the claim
   the paper actually makes about the literature, and does not presuppose any
   particular value.

2. **Secondary — is the *value* transferable, or species-specific?**
   Whether the pooled point estimate falls within **[0.070, 0.130]**, a window
   fixed here around the *C. albicans* 0.097. Reported separately from the
   primary and **not** combined with it.

3. **Tertiary — does the measured value still predict?**
   Leave-one-isolate-out binomial log-loss per pair, fit on the others and
   scored on the held-out isolate, exactly as Section 3.3. The measured value
   must beat the assumed 0.5 by at least **0.002 per pair** -- the same margin
   registered for v1.34 -- in a **majority of evaluable isolates**.

### What each outcome would mean, written before any of them is known

- **Primary met, secondary met.** The asymptote replicates across species at a
  transferable value. The paper's claim widens from *C. albicans* to two
  species and the number becomes a recommended default rather than one
  organism's measurement.
- **Primary met, secondary failed.** The literature's 0.5 is wrong in both
  species, but the correct value is species-specific. This is still a
  replication of the paper's *argument* and a refutation of its *constant*, and
  it would require Section 3.3 to recommend measuring rather than adopting
  0.097. We would report it that way.
- **Primary failed.** The *C. tropicalis* asymptote is not far below 0.5. The
  *C. albicans* measurement would then stand as a single-species finding with
  its generality explicitly denied, and the abstract would have to say so. This
  is a real possibility: *C. tropicalis* is not the obligate heterozygous
  diploid *C. albicans* is, its heterozygosity density is lower, and the
  quantity being measured depends on that structure.
- **NOT EVALUABLE.** Reported as such, with the per-isolate pair counts.

### Fixed before the run

The isolate set and its ordering, the reference, the measurement code path, all
three thresholds, the pair-count floor, the evaluability floor, and the
interpretation of each outcome above. None moves after a number is seen.
Sections 3.3 and the v1.34 verdict are not restated in light of this.

### v1.41 amendment 1 — prior knowledge found after registering, before any run

Reading `mycoamr.zygosity.calibrate` to build the kernels surfaced something
that bears on the secondary criterion and that should have been accounted for
when the thresholds were set. It is recorded rather than used to move them.

The module documents that the trans prior **"does not transfer unchanged"**
between genomes, and carries two published constants for orientation:
`REFERENCE_P_TRANS_ADJACENT = 0.042` across eight laboratory-adjacent isolates
against `REFERENCE_P_TRANS_ADJACENT_DIVERGENT = 0.272` for one divergent
clinical isolate -- a 6.5-fold spread, and the CLI already tells a user to
calibrate rather than assume.

**These are adjacent-site values, not the long-range asymptote this endpoint
measures**, so they are not directly comparable to 0.097 and do not predict the
secondary's outcome. The two statistics differ by construction: adjacent
heterozygous sites are mostly in *cis*, which is why their trans rate is low,
while the asymptote is the limit at large separation. We state this because the
looser reading -- that the published range 0.042-0.272 straddles the registered
[0.070, 0.130] window -- would be wrong, and we would rather correct it here
than have it quoted.

What the warning does establish is that **between-genome variability in this
quantity is real and large enough that the library already refuses to assume
it**. That lowers the prior probability that a second species' pooled asymptote
falls in a narrow window around *C. albicans*'s, and it means a failed
secondary should be read as the expected behaviour of a genome-dependent
parameter rather than as a surprise.

**No threshold moves.** The primary stays at a 95% CI upper bound below 0.25,
the secondary at [0.070, 0.130], the tertiary at 0.002 per pair in a majority
of isolates, and the evaluability floor at 8 of 12 isolates with 100,000 pairs.
Had this been noticed first, the secondary would have been described as a test
of transferability expected to fail rather than as a replication criterion; the
window itself would have been the same, because it was set from the published
confidence interval and not from an expectation about the answer.

### v1.41 amendment 2 — the reference digest in this registration was wrong

All four kernels refused to start, correctly, because the reference
fingerprint did not match. The guard was right and the registration was wrong.

v1.41 above quotes the *C. tropicalis* MYA-3404 digest as
`ab3ff7d089c5089d`. **That value's recipe was never recorded anywhere in this
repository**, and it reproduces under none of the recipes tried. The v1.38 and
v1.40 kernels, which this registration says the fingerprint came from, never
computed a digest at all: they checked contig count only.

What was checked, and what it gives, on the exact reference file v1.40 used
(`data/v140/calling/retry_1/ref/ctrop.fa`):

| quantity | value |
|---|---|
| contigs (`grep -c '^>'`) | **24** |
| bases (sequence lines, newlines stripped) | **14,630,139** |
| sequence only, newlines stripped, `acgtn` folded to upper, SHA-256, first 16 | **`7dd0fcbf98d1d73c`** |
| whole file, SHA-256, first 16 | `9b5c2af22dc5c3a9` |
| sequence only, no case folding, SHA-256, first 16 | `9e80a9c650f6a8cb` |

The Kaggle kernels independently computed 24 contigs, 14,630,139 bases and
`7dd0fcbf98d1d73c` from a fresh NCBI download, which agrees with the local file
v1.40 called against. **The assembly is the right one**; only the constant
written into this plan section was not.

**The operative fingerprint for v1.41 is therefore 24 contigs, 14,630,139
bases, and `7dd0fcbf98d1d73c` under the recipe named in the third row above.**
The recipe is stated rather than implied so this cannot happen again.

This corrects a provenance error, not a threshold. No criterion, isolate,
margin or floor changes, and the identity of the assembly was independently
confirmed by two quantities that were always reproducible.

## v1.42 — Does the *trans* asymptote hold in the same species, a different study?

*Plan SHA-256 immediately before this line was added:* `1ec05d9cf42e5ae192d85d82bf1fe874518d6fff9c297998e10572b4e8ac13fb`

Registered 2026-12-31, **before the kernel for this endpoint exists**.

### Why this exists, and how it differs from v1.41

Section 3.3's measurement rests on six *C. albicans* isolates --
SAMN53807987, SAMN53807988, SAMN53807991, SAMN53807993, SAMN53807995 and
SC5314 -- five of them consecutive samples from one study plus the reference
strain. That is **two** weaknesses, not one: a single species and a single
source. v1.41 tests the species half in *C. tropicalis*. This tests the source
half, in the same species and a different study, so the two together separate
"the number is specific to *C. albicans*" from "the number is specific to
those isolates".

### The isolates, fixed here

The **first 3 accessions in sorted order** of `data/scott2026_cohort.tsv`:

    SRR27719056 SRR27719057 SRR27719058

Scott 2026, a *C. albicans* cohort from a different BioProject than the six,
in a different accession series. It was characterised in this plan as
"useless for MIC -- 100 of 101 isolates sit at fluconazole MIC50 0.5", and
that is exactly what recommends it here: isolates that have not been selected
for resistance **retain heterozygosity**, which is the structure this
measurement needs. A run that fails to produce a measurement is reported,
never replaced.

Reference: *C. albicans* SC5314, `GCF_000182965.3` (ASM18296v3), the
assembly `data/reference/calb.fa` carries. **Fingerprint, with its recipe
stated** -- the omission v1.41 amendment 2 had to correct: **8 contigs**,
**14,282,666 bases** (sequence lines, newlines stripped), and SHA-256 of the
sequence with newlines stripped and `acgtn` folded to upper case, first 16
hex characters, **`504c7ff6b5592170`**. Verified against the local file
before this section was written.

### Pre-committed criteria

**NOT EVALUABLE** unless at least **2 of the 3** isolates yield a measurement
with at least **100,000 read-resolved pairs** each.

1. **Primary.** The pooled asymptote's **95% CI upper bound below 0.25**, the
   same bar as v1.41: is the published 0.5 wrong in these isolates too?
2. **Secondary.** Whether the pooled point estimate falls within
   **[0.070, 0.130]**, the same window as v1.41, around the published 0.097.

**The secondary carries more weight here than it does in v1.41, and that is
stated before the answer is known.** Across species, a value outside the window
is the expected behaviour of a genome-dependent parameter, as v1.41 amendment 1
records. Within the same species and a different study, a value outside the
window would mean the published 0.097 is specific to six isolates rather than
to *C. albicans*, which is a materially worse outcome for Section 3.3 and
would require it to say so.

**Descriptive only, not a criterion: held-out log-loss.** Three isolates cannot
support the leave-one-isolate-out comparison v1.34 registered at six. The
per-isolate log-loss against the assumed 0.5 is reported because it is cheap
and informative, and it is **explicitly not** scored against the 0.002 margin.
Calling it a criterion at n = 3 would repeat exactly the error the MDE
extension exposed in the four MIC arms: a threshold on a design that cannot
reach it.

### What each outcome would mean, written before any is known

- **Primary and secondary met.** The number survives a change of study within
  the species. With v1.41 this is the strongest available support for 0.097 as
  a recommended default.
- **Primary met, secondary failed.** The assumption of 0.5 is wrong in these
  isolates, but 0.097 is specific to the original six. Section 3.3 would have
  to recommend measuring per genome and withdraw the number as a default. We
  would report it that way, and the abstract would lose "0.097" as a
  transferable figure.
- **Primary failed.** These isolates' asymptote is not far below 0.5, which
  would put the original measurement itself in question rather than merely its
  generality. This is the outcome that would most damage the paper, and it is
  registered as a possibility rather than treated as unthinkable.
- **NOT EVALUABLE.** Reported with per-isolate pair counts.

### Fixed before the run

The isolates and their ordering, the reference and its fingerprint recipe, both
criteria, the pair floor, the evaluability floor, the demotion of the log-loss
to descriptive, and the reading of each outcome. None moves after a number is
seen. Section 3.3, v1.34 and v1.41 are not restated in light of this.

### v1.42 — result

*Plan SHA-256 immediately before this line was added:* `0d7af919421cfd35dda56e471b4cbd85106b105974677b7896451f7ac3d9daee`

Scored 2026-12-30 by `examples/score_v142_trans.py` from
`data/v142/trans_prior/`, the committed Kaggle output. All three registered
accessions — SRR27719056, SRR27719057, SRR27719058 — produced a measurement;
the kernel's failure list is empty. The reference guard passed with the
registered fingerprint printed back: **8 contigs, 14,282,666 bases,
`504c7ff6b5592170`**.

**EVALUABLE.** 3 of 3 isolates clear the 100,000-pair floor (214,165 to
288,916 read-resolved pairs each), against a registered requirement of 2 of 3.

| | registered | observed | |
|---|---|---|---|
| primary | pooled 95% CI upper bound < 0.25 | **0.1090** | **met** |
| secondary | pooled point estimate in [0.070, 0.130] | **0.1083** | **met** |

Pooled over 765,719 read-resolved pairs, 82,920 of them in *trans*:
**0.1083, 95% CI [0.1076, 0.1090]**. Descriptive only, as registered:
binomial log-loss per pair is 0.342926 against the assumed 0.5's 0.693147.
It is **not** scored against v1.34's 0.002 margin, and the registration says
why.

This is the registered "primary and secondary met" outcome: *the number
survives a change of study within the species*. The pooled 0.1083 sits above
the published 0.097 but inside the window fixed before the answer was known,
and the window is what was registered — the point estimate is not adjusted
toward 0.097 and 0.097 is not restated as 0.108.

**No generality claim is made here.** `examples/multiplicity_table.py`
declares v1.41 and v1.42 as one Holm-corrected family for exactly that claim,
and v1.41 is not yet scored. Section 3.3 is left untouched until it is.

#### A correction to the kernel, not to the result

The kernel wrote its own `resolved_pairs` and `meets_pair_floor` fields by
summing a `genomewide` list of per-bin dicts. **`mycoamr calibrate` does not
emit that shape here**; it emits a top-level `n_resolved_pairs` alongside a
`fit.models` block. Those two kernel-written fields therefore read `0` and
`false` in every output file of both v1.41 and v1.42, and are wrong.

The measurement itself is unaffected — the kernel derived nothing from those
fields — but they must not be read as a floor failure, and nothing should be
scored from them. `score_v142_trans.py` reads `n_resolved_pairs` and
`fit.models.flat.p_trans`, which is also the estimator behind the published
0.097: the flat model's `p_trans` is the proportion of read-resolved pairs in
*trans*, so pooling is a sum of counts and the interval is Wilson on that
proportion. The shape recorded in earlier notes as "verified" described a
different invocation and should not be relied on again without checking.

### v1.41 — result

*Plan SHA-256 immediately before this line was added:* `14c8c1afb24c7d0dde409550bb39c265c8d085a811cd815e114ffcefa9c7fddc`

Scored 2026-12-30 by `examples/score_v141_trans.py` from
`data/v141/trans_prior/`. All twelve registered accessions produced a
measurement and every kernel's failure list is empty. The reference guard
printed back the fingerprint corrected in amendment 2: **24 contigs,
14,630,139 bases, `7dd0fcbf98d1d73c`**.

**EVALUABLE.** 12 of 12 isolates clear the 100,000-pair floor against a
registered requirement of 8 of 12 (151,791 to 183,460 pairs each).

| | registered | observed | |
|---|---|---|---|
| primary | pooled 95% CI upper bound < 0.25 | **0.1913** | **met** |
| secondary | pooled point estimate in [0.070, 0.130] | **0.1908** | **FAILED** |
| tertiary | LOO advantage ≥ 0.002/pair in a majority | **12 of 12** | **met** |

Pooled over 1,979,816 read-resolved pairs: **0.1908, 95% CI
[0.1902, 0.1913]**. Leave-one-isolate-out, the measured value beats the
assumed 0.5 by 0.1656 to 0.2291 per pair in every one of the twelve — two
orders of magnitude above the 0.002 margin.

**This is the registered "primary met, secondary failed" outcome, and the
registration says what it obliges us to do.** The literature's 0.5 is wrong
in *C. tropicalis* too, decisively. But 0.1908 is nowhere near the *C.
albicans* 0.097 and sits far outside a window fixed before the answer was
known — **the constant is species-specific**. Section 3.3 must recommend
*measuring* the prior per genome rather than adopting 0.097 as a default, and
the abstract can no longer offer 0.097 as a transferable figure.

The window is not widened to fit 0.1908, and the secondary is not reported as
"approximately met". It failed.

### The two arms together

With v1.42 both arms are in, and they separate the two weaknesses exactly as
designed:

- **Same species, different study** (v1.42, *C. albicans* Scott 2026):
  0.1083, inside the window. The number is **not** an artefact of the
  original six isolates.
- **Different species** (v1.41, *C. tropicalis*): 0.1908, outside the window.
  The number **is** specific to the species.

Holm across the two replication primaries, as `examples/multiplicity_table.py`
registers for any generality claim: both pooled proportions differ from the
published 0.5 at |z| of 870 and 686 against N of 1,979,816 and 765,719, so
the two-step ladder leaves both standing at any conventional alpha. **The
generality claim that survives correction is "0.5 is wrong", not "0.097 is
the value".**

This is also the outcome `mycoamr.zygosity.calibrate` already anticipated:
it documents `REFERENCE_P_TRANS_ADJACENT = 0.042` against
`REFERENCE_P_TRANS_ADJACENT_DIVERGENT = 0.272` and states that the prior does
not transfer between genomes. v1.41 amendment 1 recorded those as
adjacent-site values, not asymptotes, and declined to read them as a
prediction. They were pointing the right way regardless, and the endpoint was
scored on its registered criteria rather than on that expectation.

## v1.43 — Is the *C. tropicalis* asymptote the species', or Fan 2023's?

*Plan SHA-256 immediately before this line was added:* `afc6ac23828b50d86abb85f46bacd8078cd6c95bb5a0420b129f6624e17e9ed6`

Registered 2026-12-30, **before the kernels for this endpoint exist** and
before any read of these studies has been measured.

### Why this exists: we created the hole we are now closing

v1.42 was motivated by a stated weakness in Section 3.3 — the six
*C. albicans* isolates were, bar the reference strain, **one study**. v1.41
then concluded that the asymptote is **species-specific** on the strength of
twelve *C. tropicalis* isolates that are, in exactly the same way, **one
study**: all twelve come from PRJNA946688 (Fan 2023).

That is the same criticism we levelled at the original measurement, and a
reviewer will make it. 0.1908 is currently consistent with "the
*C. tropicalis* value" and equally consistent with "Fan 2023's value". This
endpoint separates them before the claim is published, not after.

### The studies and isolates, fixed here

From `data/ctropicalis_ena_snapshot.tsv`, the **four non-Fan study accessions
with the most qualifying runs**, where a run qualifies if it is paired (two
FASTQ URLs) and has `base_count` at least **500,000,000** — about 34-fold of
the 14.6 Mb genome. From each, the **first 3 qualifying run accessions in
sorted order**:

| study | isolates |
|---|---|
| PRJNA1334599 | SRR35650153 SRR35650154 SRR35650155 |
| PRJNA865384 (Keighley 2022) | SRR20760335 SRR20760336 SRR20760337 |
| PRJNA604451 | SRR10999803 SRR12823702 SRR12823703 |
| PRJNA1261104 | SRR33510693 SRR33510695 SRR33510696 |

Twelve isolates, four independent BioProjects, **none of them PRJNA946688**.
The selection rule is stated here in full so the set can be regenerated; no
isolate is swapped afterwards, and a run that fails to produce a measurement
is reported rather than replaced.

Reference: *C. tropicalis* MYA-3404, `GCF_000006335.3` (ASM633v3), the same
assembly v1.41 used, with the same fingerprint and the same recipe: **24
contigs**, **14,630,139 bases**, SHA-256 of the sequence with newlines
stripped and `acgtn` folded to upper case, first 16 hex characters,
**`7dd0fcbf98d1d73c`**.

### Pre-committed criteria

**NOT EVALUABLE** unless at least **3 of the 4 studies** yield at least **2
isolates each** with at least **100,000 read-resolved pairs**. A single study
replicating is not a species result and will not be reported as one.

1. **Primary.** The pooled asymptote over all usable new isolates has its
   **95% CI upper bound below 0.25** — the same bar as v1.41 and v1.42. Is
   0.5 wrong outside Fan 2023 as well?
2. **Secondary.** The pooled point estimate falls within **[0.150, 0.230]**,
   a window fixed here around Fan 2023's 0.1908. **This is the test that
   matters**: inside, 0.1908 is the species' value; outside, it was
   Fan 2023's, and v1.41's "species-specific" reading is wrong.
3. **Tertiary — consistency, not just the pool.** The number of evaluable
   studies whose **own** pooled point estimate falls inside [0.150, 0.230].
   At least **3 of 4** (or all evaluable studies, if only 3 are). A pooled
   estimate inside the window that is an average of studies scattered either
   side would not support a species-level constant, and pooling alone cannot
   show that.

**Why the window is absolute, ±0.04, and not relative.** v1.41 and v1.42 used
[0.070, 0.130] around 0.097, which is roughly 0.72x to 1.34x the anchor. The
same relative width around 0.1908 would reach 0.256 and collide with the
primary's own 0.25 bound, making the two criteria incoherent — a point
estimate could sit inside the secondary window while failing the primary. An
absolute ±0.04 avoids that. It is stated here, with the reason, before any
measurement exists.

**Descriptive only, not a criterion: heterozygosity density.** Each
measurement records `n_het_sites`. Whether the asymptote tracks it across all
cohorts is the obvious mechanistic question and would turn "the constant does
not transfer" into "here is what predicts it". It is **not** registered as a
criterion here, for a reason that must be on the record: **the asymptote and
the het-site count have already been seen for the 21 isolates measured in
Section 3.3, v1.41 and v1.42.** Any relationship fitted including them is
exploratory, and will be reported as exploratory. If it looks worth testing,
it gets its own registration and its own untouched cohort.

### What each outcome would mean, written before any is known

- **Primary and secondary met, tertiary met.** 0.1908 is the species' value,
  established across five independent studies. "Species-specific" stands, and
  Section 3.3 can say the asymptote is a property of the genome rather than of
  a dataset — the strongest version of the current claim.
- **Primary and secondary met, tertiary failed.** The pool lands in the window
  but the studies disagree among themselves. Then the quantity varies **below**
  the species level, and neither 0.097 nor 0.1908 is a species constant. We
  would report that the prior must be measured per isolate set, which is a
  weaker and more awkward claim than the one we currently make.
- **Primary met, secondary failed.** 0.5 is still wrong, but 0.1908 was Fan
  2023's number, not *C. tropicalis*'s. **v1.41's central reading would be
  wrong and Section 3.3 would have to be rewritten again**, saying the
  asymptote varies between studies of the same species. We would report it,
  and the two-species framing of Section 3.3 would not survive.
- **Primary failed.** Some *C. tropicalis* studies sit near 0.5. That would put
  v1.41 itself in question and is registered as possible rather than dismissed.
- **NOT EVALUABLE.** Reported with per-study, per-isolate pair counts.

## v1.44 — A third species: is 0.5 wrong everywhere, or only in *Candida*?

*Plan SHA-256 immediately before this line was added:* `3d124d04f80c457d4b585b18c40271ba3af9f6349496d0e0879d8a1fd880e8c0`

Registered 2026-12-30, **before the kernel for this endpoint exists** and
before any read of this species has been measured.

### Why this exists

Section 3.3 plus v1.41 and v1.42 give two species and a claim that the
asymptote is genome-dependent. Two points define a line through anything. A
third species tests whether "0.5 is wrong" is a general property of
heterozygous diploid fungal genomes or a fact about *Candida albicans* and
*C. tropicalis*.

*Pichia kudriavzevii* (*Candida krusei*) is the right third case and not a
convenient one. It is a heterozygous diploid, so the quantity is defined; it
is intrinsically fluconazole-resistant, so it is squarely in this paper's
subject matter; and it is **substantially more divergent between its
haplotypes** than either *Candida* here. That last point is why it is a real
test rather than a formality: `mycoamr.zygosity.calibrate` records
`REFERENCE_P_TRANS_ADJACENT = 0.042` against
`REFERENCE_P_TRANS_ADJACENT_DIVERGENT = 0.272`, so a divergent genome is
exactly where the asymptote might **not** sit far below 0.5, and where our
primary criterion might fail. We register it anyway, at the same bar.

### The isolates and reference, fixed here

From `data/pkudriavzevii_ena_snapshot.tsv` — an ENA query for taxon 4909,
WGS, Illumina, paired, committed with this registration — the study with the
most qualifying runs, a run qualifying if `base_count` is at least
**350,000,000** (about 32-fold of the 10.8 Mb genome). That is
**PRJNA1084001**, with 28 qualifying runs, and from it the **first 3
accessions in sorted order**:

    SRR28254451 SRR28254452 SRR28254453

Reference: *P. kudriavzevii* `GCF_003054445.1` (ASM305444v1), the NCBI
reference genome for the taxon. **Fingerprint, with its recipe, verified
against the downloaded file before this section was written**: **5 contigs**,
**10,812,555 bases** (sequence lines, newlines stripped), and SHA-256 of the
sequence with newlines stripped and `acgtn` folded to upper case, first 16
hex characters, **`230ca1f15650b91f`**. The base count agrees with NCBI's own
reported assembly length.

### Pre-committed criteria

**NOT EVALUABLE** unless at least **2 of the 3** isolates yield a measurement
with at least **100,000 read-resolved pairs** each. A more divergent genome
may also be a harder one to resolve pairs in, and that outcome is reported,
not worked around.

1. **Primary.** The pooled asymptote's **95% CI upper bound below 0.25** —
   the same bar as v1.41, v1.42 and v1.43, unchanged for a species where we
   expect it to be hardest to clear.

**No secondary window is registered, deliberately.** v1.41's and v1.42's
windows were anchored on a prior measurement in the same species; v1.43's on
Fan 2023's. There is no prior measurement in *P. kudriavzevii*, so any window
here would be a number invented to be met. Instead the pooled estimate is
**classified**, and the three readings are fixed now:

- **inside [0.070, 0.130]** — the *C. albicans* range. The asymptote would
  then not be simply genome-dependent, and two distant species landing on the
  same value would need explaining.
- **inside [0.150, 0.230]** — the *C. tropicalis* range, with the same
  implication.
- **outside both** — a third distinct value, which is what "the prior must be
  measured per genome" predicts and what we expect.

Expecting the third is not the same as being allowed to call it a success:
the only scored criterion here is the primary.

### What each outcome would mean, written before any is known

- **Primary met, third distinct value.** The strongest form of Section 3.3's
  conclusion: 0.5 is wrong across three species and three genera-worth of
  divergence, and the correct value is specific to the genome. `calibrate`
  stops being a convenience and becomes the only defensible way to set this
  prior.
- **Primary met, value inside an existing window.** 0.5 is still wrong, but
  the asymptote is not freely genome-dependent and may cluster. We would say
  so and stop short of "measure every genome".
- **Primary failed.** In a divergent diploid the asymptote is **not** far
  below 0.5. That would be the most interesting negative in this work: the
  assumption we have spent three endpoints refuting would turn out to be
  defensible in precisely the genomes where phase is hardest, and Section 3.3
  would have to be bounded to low-divergence genomes. It is registered as a
  real possibility because the library's own constants point at it.
- **NOT EVALUABLE.** Reported with per-isolate pair counts.

## v1.45 — Does the LOH HMM recover tracts it was not told about?

*Plan SHA-256 immediately before this line was added:* `ee7ade9ca128bdfee8f9dafd9ca9791bfc0f2ea5aae9263a2fa991c6bb3c394c`

Registered 2026-12-30, before the harness exists and before any recovery
number has been computed.

### Why this exists, and what it cannot settle

Section 3.2 reports the LOH model as calibrated, and
`examples/loh_tract_length.py` fits its tract-length prior. Neither shows the
model **recovers a tract whose position it was not given**. A reader is
entitled to ask whether the HMM finds LOH or merely reports the absence of
heterozygous calls it was handed.

**State the limit first, because it is the honest part.** This endpoint
simulates tracts from a generative process we control and asks whether the
inference recovers them. That tests the estimator, not the biology. It cannot
show the HMM recovers *real* LOH events, because that needs a cohort with
orthogonally established LOH boundaries, which we do not have and which this
work does not obtain. A pass here removes "the inference machinery may be
broken" from the table; it does not remove "the model has never been checked
against a real LOH event". We will say exactly that when we report it.

### Design, fixed here

200 simulated genomes. Three 2 Mb contigs, heterozygous sites at 50 per 10 kb
window outside tracts and 1 per window inside, matching the model's own
residual rate of 0.02. Each genome carries exactly one injected tract, on a
uniformly chosen contig, with start uniform over the positions that fit and
length uniform over **500 kb to 1.5 Mb**. The lower bound is forced, not
chosen for convenience: `scan_hmm` requires 50 windows at 10 kb, so a shorter
tract is below what the model will call at all, and including such tracts
would manufacture failures the model never claimed to avoid. Seed **20261230**,
fixed here, with the RNG drawn once per genome in index order.

Scored with library defaults, which means `DEFAULT_MEAN_TRACT` (1 Mb).

### Pre-committed criteria

**NOT EVALUABLE** unless at least **180 of 200** runs return a usable report.

1. **Primary.** Recall at or above **0.80**: the fraction of injected tracts
   overlapped by at least one called candidate at **50% reciprocal overlap**.
2. **Secondary.** Median absolute boundary error at or below **20,000 bp**,
   taken over both boundaries of every recovered tract. Two windows, because
   the scan cannot localise a boundary finer than the window it works in.
3. **Tertiary.** At most **0.10** of called candidates failing to overlap the
   injected tract at all.

A failure on any of these is reported as a defect in the model, not explained
away. Should the primary fail, Section 3.2's description of the LOH model will
be narrowed to what the calibration actually shows.

### Declared descriptive, not scored

The same recovery at `MEASURED_MEAN_TRACT` (100 kb) beside the default 1 Mb.
This is **not** a test: `examples/loh_tract_length.py` already selected 100 kb
in six of six folds and we have seen that result, so any comparison here is
reported for information and carries no claim.

### v1.45 — result

*Plan SHA-256 immediately before this line was added:* `bb9efd0c8b900c5d7f102606398e375769347b79a815d79464ade925366b63f5`

**EVALUABLE. All three criteria met.** 200 of 200 runs
usable against a floor of 180.

| criterion | threshold | measured | |
|---|---|---|---|
| recall at 50% reciprocal overlap | >= 0.80 | **1.0000** | met |
| median absolute boundary error | <= 20,000 bp | **2,720 bp** | met |
| candidates not overlapping truth | <= 0.10 | **0.0000** | met |

Boundary error is over 400 boundaries of
200 recovered tracts, and sits below one 10 kb window, which is
the finest the scan can localise.

#### A correction to the fixture, made before the result was reported

The first run returned recall 1.0000 and a median boundary error of **0 bp on
all 400 boundaries**. That is not a good result, it is a broken fixture: the
harness drew tract starts and lengths as multiples of the 10 kb window, so
every true boundary fell exactly on a window edge the scan already works in.
The registration above says start and length are uniform and says nothing
about snapping to windows, so the implementation was stricter than what was
registered, in the direction that made the test easier.

Corrected to draw both uniformly in base pairs, and to suppress heterozygous
sites by each site's own position against the true boundary rather than by its
window, so a boundary falling mid-window leaves that window partly
heterozygous -- which is the case the model actually has to handle. The
thresholds were not touched. The numbers above are from the corrected harness;
the 0 bp figure is recorded here only as the error it was.

#### The descriptive arm

At the fitted 100 kb prior the recovery is recall 1.0000 and
median boundary error 2,720 bp -- **identical to
the 1 Mb default**. The tract-length prior improves the marginal likelihood,
which is what selected it, but makes no difference to whether a tract of this
size is recovered or where its edges are placed. Reported for information, as
registered, with no claim attached.

#### What this does and does not establish

It removes "the inference machinery may be broken" from the table: given
tracts of 500 kb to 1.5 Mb at a 50:1 heterozygous-site contrast, the HMM finds
them and places their edges to within a window.

It does **not** show the model recovers real loss of heterozygosity. The
tracts here come from the generative process the model assumes, at a
signal-to-noise ratio real data will not always offer, and with exactly one
tract per genome. Establishing recovery of real LOH needs a cohort with
orthogonally determined boundaries, which this work does not have and does not
obtain. The manuscript will state the limit in those terms rather than let a
simulation stand in for a validation.

## v1.46 — Does an independent phasing tool give the same asymptote?

*Plan SHA-256 immediately before this line was added:* `0ce859fc0f4a0b9d87d8f24fe2568de0e70a932cadb068b8f8a137d8204743d1`

Registered 2026-12-30, before the harness exists and before any WhatsHap
phasing has been summarised. WhatsHap 2.8 was installed and run on one
chromosome first, to confirm it produces a phased VCF at all; no trans
fraction was computed from it before this section was written.

### Why this exists

Section 3.3's asymptote is measured by mycoamr's own read-backed phasing.
Every number in it therefore depends on one implementation of one idea, ours,
and a reviewer is entitled to ask whether 0.097 is a property of *C. albicans*
or of our pair-resolution code. The paper also offers no quantitative
comparison against any established phasing tool, which for a phasing claim is
a gap.

WhatsHap \citep{patterson2015whatshap} is the natural comparator: read-based,
widely used, independently implemented, and solving the weighted
minimum-error-correction problem rather than counting read-level majorities as
we do.

### The isolates and reference, fixed here

The four *C. albicans* isolates already aligned in this repository with both a
BAM and a VCF, in sorted order:

    SRR1542425 SRR1544598 SRR1544616 SRR1544621

Reference `data/reference/calb.fa`, SC5314 `GCF_000182965.3`, the assembly
these BAMs were aligned against: 8 contigs, 14,282,666 bases, digest
`504c7ff6b5592170`. WhatsHap is run genome-wide with `--ignore-read-groups`
and the same reference.

From each phased VCF, every pair of heterozygous sites sharing a phase set and
separated by no more than mycoamr's own `MAX_DISTANCE_DEFAULT` is classified
*cis* where the two sites carry the same haplotype assignment and *trans*
otherwise. Pooling is a sum of counts across isolates, with a Wilson 95%
interval, exactly as in v1.41 and v1.42.

### A methodological difference, registered before the result

**WhatsHap's phase sets are transitively linked and ours are not.** Within a
block WhatsHap asserts a consistent assignment propagated through chains of
overlapping reads, so a pair tens of kilobases apart can be phased without any
single read spanning it. mycoamr requires direct read-level evidence for each
pair. WhatsHap will therefore classify more pairs, and its longer-separation
pairs rest on chained inference.

This is a real difference in what is being measured, not noise, and it could
move the estimate in either direction: chaining adds pairs that our method
declines to call, and an error anywhere in a chain flips everything downstream
of it. **This endpoint is therefore a check of the same quantity by a
different route, not a replication of our measurement**, and it will be
described that way whatever it returns.

### Pre-committed criteria

**NOT EVALUABLE** unless at least **3 of 4** isolates yield **100,000 or more**
classifiable pairs.

1. **Primary.** WhatsHap's pooled 95% CI upper bound **below 0.25** --- the
   same bar as v1.41 to v1.44. This asks whether an independent implementation
   also puts the asymptote far below the 0.5 convention.
2. **Secondary.** WhatsHap's pooled point estimate inside **[0.070, 0.130]**,
   the window already registered for the *C. albicans* asymptote in v1.41 and
   v1.42 and not invented here. Falling inside it would mean 0.097 is not an
   artefact of our phasing code; falling outside would mean the two methods
   disagree about the quantity, which we would have to report as a limitation
   of the measurement rather than a fact about the genome.

### Declared descriptive, not scored

The same fraction restricted to pairs close enough that both methods have
direct read evidence, and the per-isolate counts of pairs each method
classifies. These are descriptive because the restriction threshold is chosen
after seeing how WhatsHap distributes its phase-set sizes, and no claim rests
on them.

### What a failure would mean

If the secondary fails, the honest reading is **not** that WhatsHap is wrong.
It is that the asymptote is method-dependent, and Section 3.3 would have to
report it as such --- a weaker claim than the one currently made, and one we
would make.

### v1.18 secondary — result (the enrichment-affected all-isolate frame)

*Plan SHA-256 immediately before this line was added:* `eac577f01a061edc2a8c5b029d055c91e1780afe868c721f61b70f4873daeb25`

v1.18 registered two frames: the 50-isolate national survey as the primary and
**the all-isolate frame as a labelled enrichment-affected secondary**. The
primary was reported; the secondary had never been run. It is run here, under
its registration, because the primary's result invited exactly one question --
whether a null at n = 50 was a null or a power failure.

**It is a null, and a flatter one than the primary.**

| | primary, n = 50 | secondary, n = 80 |
|---|---|---|
| increment coefficient | +2.103 | **+0.2566** |
| 95% bootstrap CI | — | **-0.7285 to 2.5797** |
| Freedman-Lane p | 0.1019 | **0.5546** |
| delta-AIC (full - reduced) | -0.265 | **+1.68** |
| leave-one-out RMSE, reduced -> full | 1.199 -> 1.088 | **1.019 -> 1.046** |

Isolates: 50 national survey, 19 Australia other, 11 enriched. Three of the 83
are excluded under v1.18's standing rule -- no VCF, counted and named, never
imputed -- and they are **SRR20760338, SRR20760354, SRR20760412**.

#### What this settles

The primary's +2.10 doublings at p = 0.10, with held-out RMSE falling from
1.199 to 1.088, looked like an underpowered trend. A 60% increase in isolates
**including the enriched ones the cohort was chosen for, which carry the MIC
spread the national-survey frame lacks**, does not strengthen it. The
coefficient falls to +0.2566 with a confidence interval
spanning zero, the AIC now favours the model *without* P(no wild-type copy),
and held-out prediction gets **worse** rather than better
(1.019 to 1.046).

So the null is not an artefact of sample size. The trend at n = 50 was noise,
and adding the isolates most likely to reveal an effect removed it. This is a
stronger and more honest position than the primary alone: the bound in
Section 3.6 now survives the most favourable frame the data allow.

#### The secondary model, reported because it was registered

With the allele-fraction sum in the model, the increment is
**-1.1909** (95% CI -2.4487 to
0.5493, Freedman-Lane p = 0.0298).
That is *negative* and nominally significant before correction. We do not
claim it: it is a registered secondary, its direction is opposite to the
hypothesis, and across the two models in this frame it does not survive Holm.
It is recorded because suppressing an inconvenient nominal result is the
failure mode pre-registration exists to prevent. What it rules out is any
reading in which a positive signal is hiding in this cohort.

#### Why no further cohort is pursued for this endpoint

The limiting factor was never *n*. It is that an isolate must be **both**
heterozygous at a resistance locus **and** carry a quantitative MIC, and the
national-survey frame has almost no MIC spread (45 of 52 at 0.5-2 mg/L, three
resistant) while the frames that do have spread are selected for resistance.
Adding more isolates of either kind cannot fix that, as this run demonstrates
rather than assumes.

## v1.47 — Is the trans asymptote identified at all?

*Plan SHA-256 immediately before this line was added:* `ad43815ce0c42534dc835432187ea0e8920a3bf7d9b8a00cdd1b969d45b43d42`

Registered 2026-12-30, before any free-asymptote fit has been run. The support
was inspected first -- pair counts per het-site step, **not** their cis/trans
split -- to establish that the question is answerable; no trans fraction
entered this registration.

### The defect this addresses

Section 3.3 reports a "long-range asymptote" of 0.097 in *C. albicans* and
v1.41 reports 0.1908 in *C. tropicalis*, each taken from the **flat** model's
fitted constant. Re-reading our own model set shows this cannot bear the
weight placed on it:

- `fit_trans_switch_models` compares four models. The flat model fits one
  constant. The step, bp and both models **hold the asymptote at 0.5 by
  construction** -- the code says so: "The per-step and per-bp models hold the
  asymptote at 0.5 (independence)", and `trans_probability_model` defaults
  `asymptote = 0.5` with the fit never overriding it.
- **No model in the set has a free asymptote.** The comparison on offer is
  therefore "flat at a fitted level" against "rising towards 0.5", and nothing
  asks what the rise tends to.
- `best_model` is **not** flat in 14 of the 15 isolates measured so far -- it
  is `both` in 11 and `step` in 3 -- at ΔAIC of 119 to 2,461 against flat.
  Those are not marginal preferences.

So the data say, decisively, that P(trans) rises with separation within the
measured range, and the flat constant we have been calling the asymptote is
the worse description almost everywhere. The asymptote is not refuted by our
measurement; **it has never been estimated.** A reviewer reading
`best_model` in any committed artefact can see this.

### What is fitted here

The two-parameter model with the asymptote free:

    P(trans | k steps) = a * (1 - (1 - 2q)^k),    0 < a <= 1, 0 <= q < 0.5

fitted by maximum binomial likelihood jointly in (a, q) on the committed
per-bin records in `measurement.genomewide`, which carry distance, steps, cis
and trans for every bin. All **15** isolates already measured: the twelve
*C. tropicalis* of v1.41 and the three *C. albicans* of v1.42. Confidence
intervals for `a` by profile likelihood at the 95% level
(2*Delta-loglik <= 3.841), pooled by summing counts across isolates within a
species as v1.41 and v1.42 pool.

### Pre-committed criteria

**NOT EVALUABLE** unless the joint fit converges for at least **13 of 15**
isolates.

1. **Primary.** The pooled 95% profile-likelihood interval for `a` **excludes
   0.5**, in each species separately. This is the refutation Section 3.3
   currently asserts and does not possess: a fit that is *allowed* to return
   0.5 and does not.
2. **Secondary.** That interval's **width is at most 0.20**, which is what
   would license quoting a value rather than only a bound. A wider interval
   means the asymptote is bounded but not measured, and Section 3.3 must say
   so.
3. **Tertiary.** The free-asymptote model beats all four existing models by
   AIC in at least **13 of 15** isolates. If it does not, the extra parameter
   is not earning its place and the flat value should be reported as what it
   is -- a near-range trans fraction -- with no asymptote claim at all.

### The limit, registered in advance

Even a tight interval here is **model-dependent extrapolation**. The data
reach 8 het-site steps and 600 bp; 99.9% of resolved pairs sit within 400 bp.
Nothing in this measurement observes behaviour beyond that, so `a` is whatever
the geometric switch form implies if that form holds all the way out. It is
not an observed long-range frequency, and the manuscript will say that
wherever the number appears.

### What each outcome rewrites

- **Primary and secondary met.** Section 3.3 can keep a quantitative asymptote
  claim, restated as a model-based estimate with its interval, and the
  comparison against 0.5 becomes a real test rather than a comparison against
  a convention. The reported value changes from the flat constant to `a`.
- **Primary met, secondary failed.** The honest claim becomes "the asymptote
  is below 0.5 but is not pinned by these data". Section 3.3 loses its point
  estimate and keeps a bound. The abstract's "5.2-fold below" goes.
- **Primary failed.** 0.5 is inside the interval and Section 3.3's central
  claim does not survive. We would report the near-range trans fraction as the
  measured quantity -- which it is, and which remains useful, since the
  buffering calculation applies it to same-gene partner pairs that are close
  -- and withdraw the asymptote claim entirely.

The near-range result is unaffected in every branch: the leave-one-out
comparisons in Section 3.3, v1.41 and v1.42 scored the measured constant
against 0.5 on held-out *close* pairs, and that comparison stands whatever `a`
turns out to be.

### v1.47 — result

*Plan SHA-256 immediately before this line was added:* `c1a70cbb31d203c5e8877166f8850cdacd28411655dc2781b6b369132a1ee23e`

**EVALUABLE**, 15 of 15 converged. **Primary MET in both arms: the asymptote
is below 0.5 even when the model is free to return 0.5.** Secondary failed.
Tertiary failed on the registered arm and is met on the amendment.

| | *C. albicans* (3 isolates) | *C. tropicalis* (12 isolates) |
|---|---|---|
| registered 2-param, `a` | **0.1626** [0.1602, 0.3720] | **0.1987** [0.1980, 0.3990] |
| amendment 3-param, `a` | **0.1626** [0.1602, 0.3720] | **0.2439** [0.2428, 0.4329] |
| interval width (3-param) | 0.2118 | 0.1902 |
| excludes 0.5 | yes | yes |
| resolved pairs | 765,719 | 1,979,816 |

The three-parameter model beats all four existing models by AIC in **15 of
15** isolates; the registered two-parameter model in only 6, because it omits
the per-base-pair term `bp` and `both` carry. For *C. albicans* the fitted
block length pegs at the upper bound, so the distance term is unused there and
the two arms coincide exactly.

**In all 15 isolates the free asymptote exceeds the flat constant**, by about
1.3 to 1.5 fold (per-isolate values in the artefact). That is the direction
theory requires: where P(trans) rises with separation, a flat average over
close pairs must sit below the limit it is rising towards.

#### A correction to the result committed in 511448c

That commit reported `a = 0.8150` for *C. albicans* and `a = 1.0000` for
*C. tropicalis*, with intervals spanning 0.5, and concluded that the primary
had failed and Section 3.3's central claim did not survive. **Those numbers
were an optimisation failure, not a result, and the conclusion drawn from them
was wrong.**

The coordinate ascent needs far more rounds than is obvious. An explicit
convergence check at 40, 120 and 300 rounds shows the pooled *C. albicans* fit
returning `a = 0.483` at 40 rounds and only settling at `0.1626` past 120;
*C. tropicalis* is stable throughout. The first implementation also evaluated
the likelihood per bin in Python, which made the three-parameter profile
interval intractable and was replaced with a vectorised one. The iteration
counts in `examples/free_asymptote_fit.py` are now set from that check and the
check is recorded in the file, because an under-converged optimum here reads
exactly like a finding.

#### What this changes in the manuscript

**The argument survives and the numbers do not.** A model permitted to return
0.5 does not return it, in either species: that is the test Section 3.3
asserted and did not have, and it passes. But the asymptote is **not** 0.097
or 0.1908. Those are flat constants over read-resolvable pairs — near-range
trans fractions — and the asymptote they sit below is
**0.163 [0.160, 0.372]** in
*C. albicans* and
**0.244 [0.243, 0.433]** in
*C. tropicalis*.

The secondary failed: at widths 0.212 and
0.190 against a 0.20 cap, the asymptote is **bounded, not
pinned**. By the registration's own branch, Section 3.3 therefore keeps a
bound and an interval and loses its point estimate as a headline. The
abstract's "5.2-fold below" goes: against the point estimates the factor is
about 3.1 in *C. albicans* and 2.1 in *C. tropicalis*, and against the upper
confidence limits only about 1.3.

#### Scope, stated precisely

These fits cover the 15 isolates whose per-bin records are committed: the
twelve *C. tropicalis* of v1.41 and the **three** *C. albicans* of v1.42. The
original six *C. albicans* isolates behind Section 3.3's 0.097 are **not**
among them, because their per-bin records are not in the repository. The
*C. albicans* asymptote above therefore rests on three isolates, and the
manuscript will say so rather than implying it refits the original six.

#### The limit, unchanged

`a` remains a model-based extrapolation. The data reach 8 het-site steps and
600 bp, with 99.9% of resolved pairs inside 400 bp, so `a` is what the
geometric switch form implies if that form holds beyond the range observed. It
is not an observed long-range frequency, and the interval does not cover
error in the functional form itself.

### v1.46 — result

*Plan SHA-256 immediately before this line was added:* `5632f79fbb8ff52b6bf107173d237ab7632e9549316c40d2846058b07b834c5e`

**EVALUABLE**, 4 of 4 isolates usable. **Primary MET: an independent phasing
tool also puts the trans fraction far below 0.5.** **Secondary FAILED, and the
reason is the finding.**

WhatsHap 2.8, pooled over 2,889,392 resolved pairs within
600 bp: **0.2033**
[0.2028, 0.2038]. The upper limit is far
under the 0.25 bound, so 0.5 is excluded by a second implementation. But
0.2033 sits well outside the registered
[0.070, 0.130] window.

#### The confound, and closing it

The four isolates phased here are the ones with a BAM and a VCF already in the
repository -- Ford 2015 -- **not** the six behind Section 3.3's 0.097. So the
gap could have been method or cohort. We therefore ran `mycoamr calibrate` on
**the same four BAMs, the same VCFs and the same reference**:

| isolate | mycoamr | WhatsHap | ratio | mycoamr pairs | WhatsHap pairs | pair ratio |
|---|---|---|---|---|---|---|
| SRR1542425 | 0.0985 | 0.2026 | 2.06x | 236,787 | 813,236 | 3.43x |
| SRR1544598 | 0.1017 | 0.2014 | 1.98x | 230,724 | 761,806 | 3.30x |
| SRR1544616 | 0.1007 | 0.2039 | 2.03x | 237,848 | 797,957 | 3.35x |
| SRR1544621 | 0.1049 | 0.2063 | 1.97x | 156,522 | 516,393 | 3.30x |
| **pooled** | **0.1011** | **0.2033** | **1.97-2.06x** | | | **3.30-3.43x** |

**It is the method, not the cohort.** On identical inputs the two tools differ
by almost exactly a factor of two, and remarkably consistently: every isolate
falls in 1.97-2.06x.

Two things follow, and they point in opposite directions for the manuscript.

**For it:** mycoamr's own value on this third, independent *C. albicans*
cohort is **0.1011**, which is *inside* the
registered window. The window failure is entirely WhatsHap's higher value, not
drift in ours. Across three independent cohorts -- Section 3.3's six isolates
(0.097), v1.42's three (0.1083) and these four
(0.1011) -- mycoamr returns the same number.

**Against it:** the quantity is **implementation-dependent at the factor-of-two
level**, and the manuscript must say so. 0.097 is not "the *C. albicans* trans
fraction"; it is the trans fraction *under mycoamr's pair-inclusion rule*.

#### Why the tools differ, which is testable rather than hand-waved

WhatsHap classifies **3.3 to 3.4 times more pairs** than mycoamr on the same
reads. This is the methodological difference registered in advance: WhatsHap
phase sets link transitively through chains of overlapping reads, so a pair
with no read spanning it is still classified if a chain connects it, whereas
mycoamr requires direct read evidence per pair and declines the rest.

The extra pairs WhatsHap admits are therefore the **more weakly linked** ones
-- further apart, or bridged only through a chain. By the distance dependence
established in v1.47, those are exactly the pairs that are more often *trans*.
So the direction of the gap is the one that dependence predicts, and the
near-range fraction each tool reports is a property of **which pairs it is
willing to classify**, not of the genome alone.

#### What goes in the manuscript

1. The headline conclusion is **strengthened**: 0.5 is excluded by two
   independent implementations, on the same data, in both directions of the
   disagreement. Nothing about the 2x gap rescues 0.5 -- the tools bracket
   0.10 to 0.20, and 0.5 is outside both.
2. mycoamr's number **replicates on a third cohort**, inside its registered
   window.
3. The value is **implementation-dependent by a factor of two**, which we
   report as a limitation with its mechanism, not as a discrepancy to be
   explained away. A user substituting a measured asymptote should measure it
   with the tool they will annotate with.
4. v1.46 is in the Holm replication family and carries the correction already
   recorded there.

## v1.48 — is the posterior better than the genotype likelihoods the caller already gives you?

*Plan SHA-256 immediately before this line was added:* `2bfc56d9ffaa88759e07c7461d61706454602a02e2ffa918038153aaa19866cb`

**Why this endpoint exists.** Section 3.4 scores the genotype posterior against
two things: how well two hard callers agree with each other, and a crude
allele-fraction rule with no model. Neither is the comparator a reviewer will
reach for. Every modern caller already emits per-genotype likelihoods (the
`PL` field), and those are a probabilistic prediction of exactly the quantity
our posterior predicts. **If the caller's own `PL` is as well calibrated as our
beta-binomial posterior, then the posterior adds nothing at the genotype
level**, and the paper's claim that the probabilistic treatment is worth having
has to retreat to what it does downstream. That is a real possibility and the
reason to register before running.

GATK and Octopus are not available in this environment (GATK needs a Java
runtime that is absent), so this is not a head-to-head against those callers.
It is something more direct: a comparison against the genotype likelihoods
already present in the VCFs this paper analyses.

**Isolates.** The four *C. albicans* isolates with both a BAM and a VCF in the
repository: SRR1542425, SRR1544598, SRR1544616, SRR1544621. The same set as
v1.46. Four is what is available locally and the registration does not pretend
otherwise.

**Sites.** Biallelic SNVs where both bcftools and DeepVariant emit a call ---
the shared-site denominator Section 3.4 already reports, and whose optimism
Section 3.4 already quantifies.

**Predictors.**
- **A, mycoamr:** the beta-binomial genotype posterior from allelic depth,
  with the priors (0.6, 0.3, 0.1) already fixed in the library.
- **B, the caller's own likelihoods:** `PL` normalised to probabilities as
  `10^(-PL/10)` divided by their sum. Scored in two variants, both registered
  here so that neither can be chosen after the fact:
  - **B1, prior-matched:** `PL` combined with the same (0.6, 0.3, 0.1) priors,
    so the only difference from A is the emission model. **This is the primary
    comparator**, because comparing our posterior to a flat-prior likelihood
    would credit us for the prior rather than the model.
  - **B2, flat:** `PL` normalised with no prior, which is what a user reading
    the VCF would get.

**Truth.** DeepVariant's genotype call at the same site. Orthogonal to both
predictors, which are computed from bcftools' depths and likelihoods.

**Metric.** Multiclass Brier score over the three genotype states, per site,
averaged within isolate; paired by isolate.

**Primary criterion (pre-committed).** mycoamr beats B1 if **both** hold:
1. the mean paired Brier difference (B1 minus mycoamr) has a 95% bootstrap CI
   over isolates strictly above 0; **and**
2. mycoamr is ahead in **at least 3 of the 4** isolates.

**Secondary (pre-committed).** The same two conditions against B2.

**Evaluability floor.** At least 5,000 qualifying shared sites per isolate, and
at least 3 of 4 isolates usable. Below that the endpoint is reported as not
evaluable rather than as a result.

**What failure means, stated before the data are seen.** If B1 matches or beats
mycoamr, the manuscript will say so in Section 3.4 and will stop implying the
posterior is a better genotyper. The claim then available is narrower and still
true: the posterior propagates into P(no wild-type copy) with calibrated
uncertainty, which a `PL` field does not do. We will not reframe a loss as a
draw, and we will not substitute B2 for B1 if B2 is the flattering one.

**Known dependence.** A and B are both computed from the same reads, and
bcftools produced both the depths A uses and the likelihoods B uses. This is
not an independent-data comparison and is not presented as one; it asks
whether our model extracts more from the same evidence than the caller's own
likelihood does.

## v1.49 — does the C. albicans asymptote hold on more than three isolates?

*Plan SHA-256 immediately before this line was added:* see the stamp recorded
with this section's result, which is computed on the file as it stood before
v1.49 was appended.

**Why.** v1.47's *C. albicans* asymptote rests on the three isolates whose
per-bin records were committed. The manuscript says so, but three is thin for
a parameter the paper leans on.

**What is added.** The v1.46 calibration run produced full per-bin records for
four further *C. albicans* isolates (the Ford 2015 set), which will be
committed to `data/v146/trans_prior/`. Re-fitting the free asymptote over
**seven** isolates is the test.

**This is not blind, and we say so.** The three-isolate answer is known
(*a* = 0.1626, 95% profile CI [0.1602, 0.3720]). The criteria below are fixed
before the seven-isolate fit is run, but they are not fixed in ignorance of the
three-isolate one, and the result must be read with that in mind.

**Criteria (pre-committed).**
- **Primary:** the pooled seven-isolate 95% profile CI upper limit stays
  **below 0.5**. This is the claim the manuscript makes and the one that must
  survive a wider base.
- **Secondary:** the seven-isolate point estimate falls **inside** the
  three-isolate interval [0.1602, 0.3720]. Failure here means the three-isolate
  estimate was not representative, which we would report as such.
- **Tertiary:** the fit converges in **all seven** isolates under the
  convergence settings recorded in `examples/free_asymptote_fit.py`.

**Evaluability floor.** At least 100,000 resolved pairs per added isolate; at
least 6 of 7 isolates converged.

**What failure means.** If the primary fails, Section 3.3's central claim does
not hold on a wider base and the manuscript must retract it rather than report
the three-isolate version. If only the secondary fails, the bound stands and
the point estimate is withdrawn as unrepresentative.

### v1.48 — result

*Plan SHA-256 immediately before this line was added:* `29df4d6e952e02006123c58a5f636fb628477e6f3a4447a0ee9d47bfe59f6790`

**EVALUABLE**, 4 of 4 isolates usable. **Primary MET. Secondary MET.** The
posterior beats the caller's own genotype likelihoods, and does so in every
isolate.

| isolate | shared sites | mycoamr | PL, prior-matched | PL, flat | difference |
|---|---|---|---|---|---|
| SRR1542425 | 26,351 | 1.23569 | 1.35449 | 1.35225 | +0.11880 |
| SRR1544598 | 26,589 | 0.97978 | 1.13164 | 1.12911 | +0.15187 |
| SRR1544616 | 33,935 | 0.81841 | 0.91085 | 0.90870 | +0.09244 |
| SRR1544621 | 47,860 | 0.26794 | 0.32204 | 0.31932 | +0.05410 |
| **pooled** | **134,735** | | | | **+0.10430** |

Primary (prior-matched, the registered comparator): mean paired Brier
difference **+0.10430**, 95% bootstrap CI
**[+0.07027, +0.13701]**, ahead in
**4 of 4**. Both conditions met: the interval is strictly above
zero and the floor of 3 of 4 is cleared. Secondary (flat PL) agrees:
+0.10189 [+0.06767, +0.13457], ahead in
4 of 4. The two variants differ by about 0.002, so the result
does not depend on which prior the comparator is given, which is what
registering both was for.

**This is the comparator Section 3.4 was missing.** Not caller-versus-caller
agreement and not a crude allele-fraction rule, but the probabilistic output a
modern caller already hands the user. On the same reads, scored against an
orthogonal caller's genotypes, the beta-binomial posterior is better than the
`PL` field by about 0.10 Brier units in every isolate.

#### The caveat the absolute numbers force, which we report rather than bury

**The absolute Brier scores are bad.** A uniform predictor over three
genotypes scores 0.667; mycoamr scores 0.268 to 1.236 and the `PL` comparator
0.322 to 1.354. Three of four isolates are therefore **worse than guessing**
for both predictors. That is not a calibration failure peculiar to either one:
it is what happens when the scoring truth is another caller's opinion rather
than truth. Where bcftools and DeepVariant disagree confidently, any confident
predictor built on bcftools' evidence is punished, and both are.

So v1.48 supports a strictly relative claim: **given the same reads, our model
extracts more than the caller's own likelihood does.** It does not show the
posterior is well calibrated against genotype truth, and nothing here should be
read that way. Section 3.2's calibration numbers, which are measured against
simulated truth and against an orthogonal caller on real data, remain the only
absolute-calibration evidence in the paper.

#### Dependence, stated in the registration and repeated here

Both predictors come from the same reads, and bcftools produced both the
depths the posterior uses and the likelihoods the comparator uses. This asks
whether the model extracts more from the same evidence, not whether two
independent measurements agree.

#### What could not be done

GATK and Octopus are not installed in this environment and GATK requires a
Java runtime that is absent, so this is not a head-to-head against those
callers. A reviewer asking specifically for GATK HaplotypeCaller will not find
it here, and the manuscript will say that rather than implying the comparison
was made.

### v1.49 — result

*Plan SHA-256 immediately before this line was added:* `b4e62a3ad4356d68e9c52c6a6b97865f486686d8e59f5c1ec2054c6f714e9606`

**EVALUABLE.** **Primary MET, secondary MET, tertiary MET.** The
*C. albicans* asymptote holds on a wider base, and the three-isolate estimate
was representative.

| | v1.47, 3 isolates | v1.49, 7 isolates |
|---|---|---|
| *a* | 0.1626 | **0.1716** |
| 95% profile CI | [0.1602, 0.3720] | **[0.1695, 0.3787]** |
| resolved pairs | 765,719 | **1,627,600** |
| excludes 0.5 | yes | **yes** |

- **Primary met:** the upper profile limit is 0.3787, far below
  0.5. The claim Section 3.3 makes survives more than doubling the evidence.
- **Secondary met:** 0.1716 falls inside the three-isolate interval
  [0.1602, 0.3720], so the three-isolate estimate was not an outlier. The
  point estimate moved by 0.0090, upward.
- **Tertiary met:** all 19 isolates converged (12 *C. tropicalis*, 7
  *C. albicans*) under the settings recorded in the fitting script.

*C. tropicalis* is unchanged at 0.2439
[0.2428, 0.4329], as it must be: no isolates were
added to that arm, and reproducing it is a check that the widened run did not
disturb the existing one.

**v1.47's own secondary still fails, and that is the right answer.** The
seven-isolate interval is 0.2092 wide against the 0.20 cap
registered for quoting a value. More isolates bounded the asymptote better but
did not pin it, so **"bounded, not pinned" stands** and the manuscript keeps
reporting the bound rather than the estimate. Adding evidence did not rescue a
criterion that was failed on its merits.

**Reading this honestly: the criteria were not set in ignorance.** v1.49 was
registered knowing the three-isolate answer, which is stated in its
registration. The primary and secondary are the two ways this could have
embarrassed the paper -- the bound breaking, or the estimate moving outside its
own interval -- and neither happened. That is worth something, but it is not
the same as a blind test, and the record says so.

**What this fixes.** Section 3.3 said the *C. albicans* asymptote rested on
three isolates. It now rests on seven and 1.63 million resolved pairs, with the
four added isolates coming from a third independent study (Ford 2015) whose
per-bin records are committed under `data/v146/trans_prior/`.

### v1.43 — result

*Plan SHA-256 immediately before this line was added:* `d3e092712c7ffdc6afef253758fe3bc7a0f893e5f5d388d65158a244f92c3526`

**EVALUABLE** — all four studies yielded at least two isolates above the
100,000-pair floor. **Primary MET. Secondary MET. Tertiary MET.**
**0.1908 is the species' number, not Fan 2023's.**

11 of 12 isolates cleared the pair floor; SRR20760337 fell short at 92,528
pairs and is excluded, as registered, rather than admitted by relaxing the
floor. No download or calling failures in any of the four kernels.

| study | isolates | resolved pairs | pooled *p*(trans) | inside [0.150, 0.230] |
|---|---|---|---|---|
| PRJNA604451 | 3 | 458,055 | 0.1866 | yes |
| PRJNA1334599 | 3 | 370,209 | 0.2009 | yes |
| PRJNA1261104 | 3 | 500,401 | 0.2275 | yes |
| PRJNA865384 | 2 | 234,376 | 0.2300 | **no** |
| **pooled** | **11** | **1,563,041** | **0.2096** | **yes** |

Pooled asymptote **0.2096**, 95% Wilson CI
**[0.2090, 0.2102]** over
1,563,041 read-resolved pairs.

- **Primary met:** the CI upper bound is 0.2102, below the
  registered 0.25. 0.5 is wrong in *C. tropicalis* outside Fan 2023 as well.
- **Secondary met — this is the one that mattered.** The pooled estimate falls
  inside the window fixed in advance around Fan 2023's 0.1908. v1.41's reading
  survives: the asymptote is a property of the species, not of that cohort.
- **Tertiary met:** 3 of 4 studies have their own pooled estimate inside the
  window, so the pooled figure is not an average of studies scattered either
  side.

#### The one study outside, and why we are not rounding it in

PRJNA865384 (Keighley 2022) pools to **0.230028** against a window whose upper
bound is **0.230000**. It is outside by 28 parts per million. It would be easy
to call that inside, and we do not: the bound was written as 0.230 before any
of these reads were measured, and a criterion that bends by 0.00003 when the
result is close is not a criterion. It is recorded as outside, the tertiary is
scored 3 of 4 rather than 4 of 4, and the margin is stated here so no reader
has to discover it. The study also contributes only two usable isolates, the
minimum the registration allows, so its estimate is the least precise of the
four.

#### What this fixes in the manuscript

Section 3.3 reported 0.1908 from 12 isolates **all drawn from Fan 2023**, and
a reviewer could fairly have said the species claim rested on one cohort.
It now rests on **five studies and 23 isolates**: Fan 2023's twelve at 0.1908
and four further studies' eleven at 0.2096, with the new
pooled estimate inside a window fixed around the old one.

#### Descriptive, not a criterion

Held-out binomial log-loss per pair: **0.6931**
under the assumed 0.5 against **0.5134** under
the pooled estimate. Reported as descriptive because v1.43 registered no
held-out comparison; it is the same direction and rough magnitude as
Section 3.3's, and is not scored.

Heterozygosity density is recorded per isolate and remains descriptive by
registration: the asymptote and the het-site count have already been seen
together for 21 earlier isolates, so any relationship fitted including them is
exploratory and would need its own registration and its own untouched cohort.

## v1.50 — phase against a long-read phased diploid assembly

*Plan SHA-256 immediately before this line was added:* `b8891b5fc76f0ab52cad0f750457962e0d7696c03e22e5e3e0af2668eeeb9cf6`

**Why, and a correction.** Every validation of the phase prior in this paper
scores short-read evidence against short-read evidence. v1.45 shows the LOH
inference recovers tracts it generated itself; v1.46 shows two short-read
tools disagree by a factor of two. Neither measures phase against anything
determined independently of short reads. **We previously stated that no
orthogonal ground truth was obtainable from public data. That was wrong**, and
this registration records the correction: a phased diploid long-read assembly
determines, for a heterozygous pair, which alleles sit on the same homologue,
without using the short-read evidence mycoamr uses at all.

**Truth.** The two deposited haplotype assemblies of *C. albicans* NCYC 4144
(**GCA_005890765.1**, chromosome level, and **GCA_005890695.1**, contig
level), from the PacBio phased diploid assemblies of the oak-strain study
(PacBio reads SRR8928624/25/26 under PRJNA533645). Each assembly carries one
homologue's allele at a heterozygous site. Two het sites are in *cis* when
their alt alleles fall on the same assembly and in *trans* when they fall on
opposite ones. Both assemblies are aligned to the SC5314 reference this paper
uses throughout, with minimap2, so no coordinate lift between assemblies is
needed for the variant calls.

**Test data.** **ERR14839477**, Illumina reads for the NCYC 4144 parental
strain (PRJEB88226, 4.24 Gbp). Aligned and called with the same pipeline used
for every other isolate in this paper.

**Pre-committed criteria.**
1. **Primary — does read-backed phase agree with the assembly?** Among
   heterozygous pairs that the assemblies resolve unambiguously **and** that
   mycoamr resolves from spanning reads, agreement is at least **0.90**.
2. **Secondary — is the prior's regime right where reads cannot see?** Among
   pairs the assemblies resolve but mycoamr **cannot** resolve from reads, the
   observed *trans* fraction has its **95% CI upper bound below 0.25** — the
   same bar as v1.41, v1.42 and v1.43. This is the test that matters: it asks
   an independent method whether 0.5 is wrong for exactly the pairs the prior
   is applied to.
3. **Tertiary — is the measured value right, not just its regime?** That
   observed *trans* fraction falls inside **[0.070, 0.130]**, the
   *C. albicans* window fixed in v1.41 and v1.42.

**Evaluability floor.** At least **10,000** heterozygous pairs resolved by the
assemblies within the 600 bp window this paper measures, and at least
**60%** of SC5314 covered by an unambiguous alignment of both assemblies.
Below either, the endpoint is reported as not evaluable.

**Caveats registered in advance, because they bound what a pass would mean.**
- The Illumina run is the parental strain of a later evolution experiment,
  deposited years after the PacBio reads. The strain designation is the same;
  the passage is not. Real genetic difference between the sequenced stocks is
  possible, so disagreement cannot be attributed to method alone, and a
  failure of the primary would have to be read with that in mind.
- The assemblies are themselves inferred. FALCON-Unzip phases from long reads
  and can switch haplotypes; the published assemblies phase 84--92% of the
  genome, not all of it. "Truth" here means an independent inference from
  different data, not ground truth in an absolute sense, and the manuscript
  will say so wherever this result appears.
- Pairs the assemblies cannot resolve are excluded, and that exclusion is not
  random: it will favour regions that assemble cleanly. The fraction excluded
  is reported.

**What failure means.** If the primary fails, mycoamr's read-backed phase
disagrees with an independent determination and Section 2.4's phase handling
needs revisiting before anything downstream of it is trusted. If the secondary
fails, an orthogonal method does not support the claim that 0.5 is wrong for
unresolved pairs, and Section 3.3's central argument loses its only
non-short-read support. If only the tertiary fails, the regime holds and the
measured value does not transfer to this strain, which would be reported as a
further instance of the species- and method-dependence v1.43 and v1.46 already
establish.

### v1.50 — result

*Plan SHA-256 immediately before this line was added:* `5d8eeacc285aa3e8a15f395f6925784d5b3f5fdcfca13b67a0f96c2b3dc343b3`

**EVALUABLE** — 85.0% of the reference covered once
by both haplotypes, against a 60% floor, and
382,363 assembly-resolved
pairs against a 10,000 floor.

**Primary MET, and decisively. Secondary FAILED. Tertiary FAILED.**
This is the most informative endpoint in the paper and it does not say one
thing.

#### Primary: read-backed phase is right

On the **312,655** pairs that both the assemblies and the
reads resolve, mycoamr agrees with the assembly on
**99.87%** (312,254 agree, 401
disagree), against a registered bar of 90%. Where mycoamr says it knows the
phase, an independent determination from PacBio reads and a different
assembler says the same thing. Section 2.4's phase handling is validated
against something that is not short-read evidence.

#### Secondary: the prior is applied to a population it was not measured on

On the **69,708** pairs the assemblies resolve but the
reads **cannot**, the observed *trans* fraction is
**0.3808** (95% Wilson CI
[0.3772, 0.3844]). The
registered bar was a CI upper bound below 0.25. It is
0.3844. **The secondary fails, and not narrowly.**

The tertiary fails with it: 0.3808 is nowhere near
[0.070, 0.130].

**What this means, stated plainly.** Every asymptote in this paper is measured
on pairs the reads resolve and then applied to pairs the reads cannot. Those
are not the same population, and now we can see by how much they differ. A
pair is unresolved precisely because the evidence linking its two sites is
weak — greater separation, lower coverage, fewer spanning fragments — and
weakly linked pairs are more often in *trans*. The measured 0.097, and the
0.1716 and 0.2439 asymptotes of v1.47 and v1.49, describe the resolved
population. For the unresolved population the answer is about
**3.9 times larger**.

This is the same ordering every comparator in the paper has produced, and it
is now monotonic in how weakly linked the admitted pairs are: mycoamr's
directly resolved pairs 0.10, WhatsHap's transitively linked sets 0.20
(v1.46), and the pairs no short-read method can link at all
0.3808. v1.46 was read as implementation dependence. It
is better read as the same effect seen at a different point on the same
gradient, and v1.47's fitted distance dependence predicts the direction.

#### What it does not overturn

**0.5 is still excluded**, by an orthogonal method, on exactly the pairs the
prior is applied to: the CI upper bound is 0.3844. The
central claim of Section 3.3 — that the conventional 0.5 is wrong — survives
contact with long reads. What does not survive is the idea that the measured
resolved-pair value is the right number to substitute for it.

#### The consequence for the shipped library, which we are not changing here

`DEFAULT_P_TRANS_UNRESOLVED` is **0.5**, with the measured value shipped
alongside as `MEASURED_P_TRANS_UNRESOLVED` rather than made the default. That
decision was made for conservatism before any of this was known, and this
result vindicates it: for the unresolved pairs the default actually governs,
0.5 is wrong but far closer to right than the measured alternative would have
been. Had the measured value been promoted to the default, the library would
now be understating *trans* roughly fourfold on exactly those pairs. **The
default stays 0.5.** Choosing a new default is a separate decision that needs
its own registration and more than one strain; it is not made here, and it is
not made by this result.

#### Caveats, as registered before the measurement

- The Illumina run is the parental strain of a later evolution experiment
  (ERR14839477, PRJEB88226), deposited years after the PacBio reads
  (SRR8928624/25/26, PRJNA533645). Same strain designation, different passage.
  Real genetic difference between the stocks is possible. The 99.87% primary
  agreement bounds how much of it can matter: a strain that had drifted
  substantially could not agree with the assembly that well on a third of a
  million pairs.
- The assemblies are themselves inferred. FALCON-Unzip can switch haplotypes,
  and the published assemblies phase 84--92% of the genome. A switch inside a
  600 bp window would read as *trans*; switches at haplotig boundaries, which
  average roughly 180 kb apart here, are far too sparse to produce a 0.38
  *trans* fraction at this range, but mosaicism in the primary assembly cannot
  be excluded and would inflate the figure.
- Pairs either assembly leaves ambiguous (116,560
  of them) are excluded, and that exclusion favours regions that assemble
  cleanly.
- One strain. The secondary's failure is established here on *C. albicans*
  NCYC 4144 and is not a species constant; it is a demonstration that the
  resolved and unresolved populations differ, not a measurement of by how much
  in general.

### 2026-12-30 — what v1.50 does to the paper's one utility claim

*Plan SHA-256 immediately before this line was added:* `c8cb49cb492918560e7a92a0d5be92a2cc583f57ed85179c2fdef667309e64b9`

**Descriptive, not a registered endpoint.** Everything below is arithmetic on
v1.50's already-scored measurement, introducing no new data and no new
threshold. It is recorded because the implication is adverse and a reader is
owed it, not because it passed a test. A confirmatory claim in either
direction needs its own registration, and none is made here.

**The tension.** Section 3.3, the Discussion and the abstract all state that
substituting the measured *trans* value for 0.5 **reduces held-out prediction
error by 56% in six of six isolates**, and Section 3.3 calls it "the one
utility claim this paper establishes". Section 3.3 and the Discussion both
scope it, correctly, "against read-resolved ground truth". v1.50 measured the
*trans* fraction on the pairs the reads **cannot** resolve --- the population
the parameter is actually applied to --- at **0.3808** over 69,708 pairs. The
56% was therefore demonstrated on the population where the measured value is
right, while the library uses the parameter on the population where it is
wrong.

**How wrong, scored properly.** An earlier reading of this compared constants
by absolute difference from 0.3808, which is the wrong rule for a binomial
prediction and understates the case. Held-out binomial log-loss and Brier per
pair, against v1.50's own counts on the unresolved population:

| constant | log-loss | Brier | abs. difference |
|---|---|---|---|
| assumed 0.5 | 0.6931 | 0.2500 | 0.1192 |
| measured 0.097 | 0.9516 | 0.3163 | 0.2838 |
| v1.49 asymptote 0.1716 | 0.7878 | 0.2796 | 0.2092 |
| v1.47 *C. tropicalis* 0.2439 | 0.7104 | 0.2545 | 0.1369 |
| oracle (0.3808) | 0.6645 | 0.2358 | 0.0000 |

On this population, substituting 0.097 for 0.5 makes held-out phase prediction
**worse by 37.3% in log-loss and
26.5% in Brier**. The conclusion does not
depend on the scoring rule: every rule tried puts 0.5 closer than the measured
value, and the assumed constant is beaten only by the oracle and, narrowly, by
the *C. tropicalis* asymptote.

**What this does and does not overturn.** The 56% is **true as stated** and is
not retracted: on read-resolved pairs, the measured value really does predict
held-out phase better than 0.5. What fails is the inference a reader will draw
--- that substituting the measured value improves the library's behaviour. On
the pairs the library actually applies it to, it does the opposite. The claim
is therefore correctly scoped and wrongly suggestive, which is a scoping
problem and not a false statement.

**What was changed in the manuscript on the strength of this, and what was
not.** Changed: the abstract's utility sentence now carries the same
"read-resolvable pairs" scope its own preceding clause already carried, and
the Discussion names the population mismatch and points to the long-read
result. Both are statements of fact about what was measured on what, and
neither is a new claim. **Not changed:** the 56% figure itself, which stands;
and the degradation above is **not** written into the paper as a result. To
state "substituting degrades prediction by 37%"
as a finding would be a new utility claim in the opposite direction, decided
after seeing the data, which is the trap this plan exists to avoid. If it is
to be claimed, it gets a registration and a bar fixed first.

**Consistency note against our own earlier reasoning.** The same arithmetic was
used to conclude that `DEFAULT_P_TRANS_UNRESOLVED` should stay 0.5, and that
conclusion was drawn for the default without being carried over to the utility
claim in the same session. That was an inconsistency on our part, not a new
fact, and this note is where it is reconciled.

## v1.51 — Does the prior's population difference replicate, and does it change what the library outputs?

*Plan SHA-256 immediately before this line was added:* `627137efd03fbf607401f49907b9e3057e2973209397e929d3413bf1603ba28f`

Registered 2026-12-30, **before any genome beyond NCYC 4144 has been selected
or measured**, and before any annotation has been re-run under a switched
prior.

### What is already known, declared so this is not mistaken for a blind test

v1.50 measured, on *C. albicans* NCYC 4144, a *trans* fraction of **0.3808**
[0.3772, 0.3844] on the 69,708 pairs its assemblies resolve and its reads
cannot, against ~0.10 on pairs the reads do resolve. The note preceding this
section then scored the shipped constants on that population by log-loss and
Brier and found 0.5 closer than every measured value. **All of that is
already computed.** A registration that pretended the direction were unknown
on that strain would be theatre.

This endpoint therefore registers the two things that are **not** determined
by it, and fixes their bars before the data exist:

1. whether the population difference is a property of *C. albicans* or of one
   strain's assemblies, which needs genomes v1.50 did not use; and
2. whether the choice of prior changes **mycoamr's actual output**, which no
   endpoint in this plan has ever measured and which is the only question a
   user of the library has.

The second matters because the LOH analogue already came out the other way:
`DEFAULT_MEAN_TRACT` is wrong by an order of magnitude and changes only 0.34%
of calls. A parameter can be wrong and inert. We do not know which this is.

### Genome selection, fixed here

Candidates are public assemblies satisfying all of: a *C. albicans* genome
with **two haplotype-resolved assemblies** in GenBank from a single BioProject;
a short-read run for the **same strain designation** in ENA or SRA that is
paired, Illumina, and at least 350,000,000 bases; and no overlap with
PRJNA533645 or ERR14839477, which v1.50 used. Candidates are taken in
ascending BioProject accession order, and **the first two that satisfy every
condition are the set**. No genome is swapped afterwards, and one that fails
to produce a measurement is reported rather than replaced. The selection rule
is stated in full so the set can be regenerated.

### Pre-committed criteria

**NOT EVALUABLE** for the primary unless at least **2 qualifying genomes**
yield at least **10,000 assembly-resolved-but-read-unresolved pairs** each,
with at least **60%** of the reference covered once by both haplotypes --- the
same floors v1.50 registered. Fewer than two qualifying genomes is reported as
"not evaluable, no replication available", not as support.

1. **Primary --- does the population difference replicate?** In **each** of
   the qualifying genomes, the *trans* fraction on unresolved pairs has its
   95% Wilson CI **lower bound strictly above** that same genome's own
   resolved-pair *trans* fraction. Each genome is its own control, so this
   tests the difference and not the magnitude, and it cannot be met by a
   genome whose two populations agree.
2. **Secondary --- does it change the output?** Re-annotating the 28-isolate
   *C. tropicalis* cohort and the 6 *C. albicans* isolates of Section 3.3
   under `p_trans_unresolved` = 0.5 against the shipped measured value, the
   fraction of resistance-associated variant calls whose P(no wild-type copy)
   changes by more than **0.05** is **above 0.05** --- that is, more than one
   call in twenty moves materially. Met means the parameter is live; failed
   means it is inert and the whole dispute is academic for users, which is a
   result either way and will be reported as one.
3. **Tertiary --- does any verdict flip?** The number of calls whose buffered
   / not-buffered verdict changes sign at the library's own reporting
   threshold, as a count with its denominator. **No bar is set and none is
   implied**: this is registered as descriptive because we have no principled
   threshold for "enough flips to matter", and inventing one after seeing the
   count is precisely what this plan forbids.

### What this endpoint cannot do

It cannot establish the magnitude of the degradation on unresolved pairs, and
no criterion here attempts to. The constants being compared were measured on
the resolved population and the comparison is confounded with everything that
makes a pair unresolvable. A claim that substituting the measured value
degrades prediction by any particular factor would need its bar fixed before
the data, on genomes not yet used, and is **not** registered here.

It also cannot settle what the default should be. `DEFAULT_P_TRANS_UNRESOLVED`
stays **0.5** regardless of this outcome; changing a shipped default is a
decision about user impact, not a decision this endpoint licenses.

### v1.51 — amendment to the genome selection rule, before any candidate was listed

*Plan SHA-256 immediately before this line was added:* `9f452b97310a6a3b44fb672564b23f3a587b751cb65d3f4d82990456664ddabb`

The selection rule registered above requires "two haplotype-resolved
assemblies in GenBank **from a single BioProject**". That clause is factually
wrong about how NCBI represents haplotype pairs, and applied literally it
would exclude the very genome it was modelled on.

v1.50's pair, queried from the NCBI Datasets API:

| accession | BioProject | BioSample | strain | assembly_type |
|---|---|---|---|---|
| GCA_005890765.1 | PRJNA543141 | SAMN11464299 | NCYC 4144 | haploid |
| GCA_005890695.1 | **PRJNA543257** | SAMN11464299 | NCYC 4144 | **alternate-pseudohaplotype** |

The two haplotypes sit under **different BioProjects** and are linked by
**BioSample** and by `assembly_type`, not by BioProject. The clause was
written from an assumption about NCBI's data model that is simply untrue.

**Corrected rule.** A candidate is a pair of GenBank assemblies that share a
**BioSample accession**, where one carries `assembly_type` of
`alternate-pseudohaplotype` (or the pair is otherwise a principal and
alternate haplotype of one genome), with the short-read, exclusion and
ordering conditions unchanged: a paired Illumina run of at least 350,000,000
bases for the same strain designation; no use of SAMN11464299, PRJNA533645 or
ERR14839477; candidates taken in **ascending BioSample accession order**, and
the first two that satisfy every condition are the set.

**Why this is an amendment and not a result-driven choice.** It is made
*before any candidate has been listed*. What prompted it is a property of
v1.50's own assemblies, which were already in the plan, not anything about the
genomes this endpoint will use: at the time of writing we do not know how many
*C. albicans* BioSamples carry an alternate pseudohaplotype, which strains
they are, or whether any has matching short reads. Every bar in the
registration above --- the conjunctive per-genome primary, the 0.05 output
threshold, the 10,000-pair and 60%-coverage floors --- is **unchanged**, and
none of them is touched here.

**What is not fixed by this.** If fewer than two candidates satisfy the
corrected rule, the primary is reported as "not evaluable, no replication
available", exactly as registered. Widening the rule further to reach two
genomes is not permitted, and the ordering rule stays so the set cannot be
chosen for its answer.

### v1.51 — the selected set, fixed before any measurement

*Plan SHA-256 immediately before this line was added:* `25c0a34f104c327e840e590d1cd0ddb784d8db4ba95eba60f3c65d5a903846f5`

Applying the corrected rule to all 149 GenBank *C. albicans* assemblies
(NCBI Datasets API, taxon 5476), **four** BioSamples carry an alternate
pseudohaplotype. One is v1.50's and is excluded. In ascending BioSample
accession order the remainder are:

| BioSample | strain | haploid | alternate pseudohaplotype |
|---|---|---|---|
| SAMN11464300 | NCYC 4145 | GCA_005890775.1 | GCA_005890685.1 |
| SAMN11464301 | NCYC 4146 | GCA_005890745.1 | GCA_005890705.1 |
| SAMN39862059 | 101 | GCA_041438225.1 | GCA_041438215.1 |

**The first two are the set: NCYC 4145 and NCYC 4146.** SAMN39862059 is third
in order and is not used; it is recorded here so the rule can be checked
rather than taken on trust.

**Short-read tie-break, stated before measuring.** The registration requires a
paired Illumina run of at least 350,000,000 bases for the same strain
designation but does not say which run when several qualify, and several do:
13 for NCYC 4145 and 7 for NCYC 4146. We take the **direct analogue of
v1.50's choice** --- the parental-strain run of PRJEB88226, the same study and
the same passage role as v1.50's ERR14839477 --- so that the three genomes
differ in strain and in nothing else:

| strain | run | study | bases |
|---|---|---|---|
| NCYC 4145 | ERR14839478 | PRJEB88226 | 4,110,512,694 |
| NCYC 4146 | ERR14839479 | PRJEB88226 | 3,815,921,927 |

This rule is chosen for parallelism with v1.50 and is fixed here before either
run is aligned. It also carries v1.50's caveat unchanged and for the same
reason: these Illumina runs were deposited years after the PacBio reads, same
strain designation and different passage, so real divergence between stocks is
possible and the primary's agreement figure bounds how much of it can matter.

**Assembly coverage, measured before the reads were touched.** Both genomes
clear the registered 60% floor: NCYC 4145 covers 13,037,156 bp (**91.3%**) once
by both haplotypes with 99,848 heterozygous sites, NCYC 4146 covers
12,375,920 bp (**86.6%**) with 79,682. Assembly-wide *trans* fractions over all
pairs within 600 bp are 0.3269 and 0.3432 --- reported here as the inputs they
are, not as the endpoint, which is the resolved-versus-unresolved split and
needs the short reads.

### v1.51 — result

*Plan SHA-256 immediately before this line was added:* `c9c50570604b8ac6f6944e2fe2f896b223ca70c83a204914c5b6039fcb96b73f`

**Evaluable.** Two genomes qualify, both above every registered floor:
NCYC 4145 covers 91.3% of the reference once by both haplotypes with 91,155
unresolved pairs, NCYC 4146 covers 86.6% with 69,836. Floors were 60% and
10,000.

**Primary: MET, in both genomes.**

| genome | resolved *p*(trans) | unresolved *p*(trans) | 95% Wilson CI | lower bound − resolved |
|---|---|---|---|---|
| NCYC 4145 | 0.3080 (n = 392,719) | **0.3897** (n = 91,155) | [0.3865, 0.3929] | **+0.0785** |
| NCYC 4146 | 0.2949 (n = 299,627) | **0.3795** (n = 69,836) | [0.3759, 0.3831] | **+0.0810** |

The conjunctive test is satisfied in every qualifying genome. **v1.50's
population difference is a property of the species, not of NCYC 4144's
assemblies.** Both populations are judged against the same truth source --- the
two haplotype assemblies --- so this compares two populations of pairs, not two
methods.

**Scored with a new script, deliberately.** `examples/score_v150_assembly_phase.py`
tests v1.50's question (does the unresolved fraction clear a fixed 0.25 bar?).
Run on new genomes it answers that, and it answers it affirmatively here, but
that is a replication of v1.50 and not what v1.51 registered. v1.51's primary
is a *within-genome* comparison against that genome's own resolved fraction,
with no external constant, so it cannot be met by a strain whose assemblies are
merely noisy. `examples/score_v151_population_replication.py` implements the
registered test; the read-side classifier is the shipped library's.

#### An overstatement in v1.50 and in the paper, found by this endpoint

The resolved fractions above are **0.295 and 0.308**, and the library's own
`p_trans_adjacent` on the same reads is **0.2393 and 0.2483** --- not the 0.097
the abstract quotes. These are wild oak isolates, and mycoamr's own CLI help
states the range runs from 0.042 in laboratory-adjacent isolates to 0.272 in a
divergent clinical one, so 0.24 sits where these strains are expected to sit.

v1.50 compared its unresolved 0.3808 against **0.097**, a value measured on a
different and laboratory-adjacent cohort, rather than against NCYC 4144's own
resolved fraction --- which its scorer never recorded, the tally being absent
from the output. The published "about 3.9 times" and "understate *trans*
roughly fourfold" therefore **conflate the population effect with strain
divergence**. On these genomes the within-strain gap is about 0.08, and the
assumed 0.5 (off by 0.12 against an unresolved truth of 0.38) is roughly as
wrong as the measured value (off by 0.13) rather than fourfold better.

What survives, and what the paper should say: the population difference is
real, replicated, and within-genome at +0.0785 and +0.0810; `0.5` remains
excluded on the unresolved population; the resolved value is not a safe
substitute for it. What does not survive is the multiplier.

**Not registered, and reported as a diagnostic rather than a test:** NCYC 4144
is being re-measured directly, because the claim at issue is arithmetic already
in the abstract, not a new hypothesis. It is not admitted as a v1.51 genome and
the bars above are met without it.

**Secondary and tertiary** are not yet scored; they require the resistance-call
output comparison and the verdict-flip count, which are separate computations
from the phase populations measured here.

### v1.51 — the NCYC 4144 diagnostic, resolved

*Plan SHA-256 immediately before this line was added:* `7414c48ecbe83ccfce21d871fe090869003fee8462a6322f7034aee33847aaba`

NCYC 4144 re-measured from ERR14839477 and its own two assemblies, scored by
the same script as the two v1.51 genomes.

**v1.50's unresolved measurement is confirmed, essentially exactly.** An
independent reimplementation returns *p*(trans) = **0.3808**, 95% CI
[0.3772, 0.3844], on 69,711 unresolved pairs; v1.50 reported 0.3808
[0.3772, 0.3844] on 69,708. Three pairs differ out of ~70,000. The number in
the paper is right.

**The comparison attached to it is not.** NCYC 4144's own resolved fraction is
**0.2959** (pooled over the same window) and **0.2357** by the library's
adjacent-pair measure --- not 0.097. All three genomes agree closely:

| genome | resolved *p*(trans) | adjacent | unresolved *p*(trans) | within-genome margin |
|---|---|---|---|---|
| NCYC 4144 | 0.2959 | 0.2357 | 0.3808 | **+0.0813** |
| NCYC 4145 | 0.3080 | 0.2483 | 0.3897 | **+0.0785** |
| NCYC 4146 | 0.2949 | 0.2393 | 0.3795 | **+0.0810** |

The population effect is **+0.08, three times out of three**, strikingly
consistent. The published "about 3.9 times" is 0.3808/0.097, which divides one
strain's unresolved fraction by a different cohort's resolved fraction. The
within-strain ratio is **1.29**.

**The stated rationale for `DEFAULT_P_TRANS_UNRESOLVED = 0.5` does not survive
in the form it is written.** The paper argues that promoting the measured value
would understate *trans* roughly fourfold. Against NCYC 4144's unresolved truth
of 0.3808: the assumed 0.5 is wrong by **+0.1192**, and the strain's own
resolved value 0.2959 is wrong by **−0.0849**. The strain's own measurement is
the *closer* of the two. Fourfold applies only to promoting 0.097, a value
measured on other isolates.

**Keeping 0.5 remains right, for a reason the paper does not currently give.**
Higher *p*(trans) raises P(no wild-type copy) and so raises the chance of
calling resistance; understating it misses resistance, which is the worse
clinical error. 0.5 errs in the safer direction, and the resolved population is
demonstrably not the unresolved one. That is a judgement about **direction**,
not a claim of superior accuracy, and it should be written as such.

This diagnostic is descriptive. It introduced no bar, changed none of v1.51's
registered criteria, and the primary above is met without it.

### v1.51 — secondary and tertiary result

*Plan SHA-256 immediately before this line was added:* `dad54a097f24122ff9da95c94699b331399413443fcbe9c4abf8605e5be5d166`

**Secondary: MET, and not narrowly.** Annotating all 28 isolates twice through
the shipped CLI, once at `p_trans_unresolved` = 0.5 and once at the shipped
measured 0.097, **1,580 of 2,553** resistance-associated calls move
P(no wild-type copy) by more than 0.05 --- a fraction of **0.6189** against a
registered bar of 0.05, roughly twelvefold over it. The largest per-isolate
movement is ~0.59 in nearly every isolate.

**Tertiary, descriptive and with no bar, as registered:** **601 of 2,553**
calls (23.5%) change their buffered / not-buffered verdict at the library's own
reporting threshold. No bar was set and none is read into this.

**The parameter is live.** This was a real question and could have gone the
other way: the LOH mean tract length is wrong by an order of magnitude and
moves 0.34% of calls, so "wrong" and "matters" are genuinely separate. Here
nearly two calls in three move materially and nearly one in four changes
verdict. The 0.5-versus-measured choice is **not academic for users**, and the
population mismatch the primary established is therefore consequential rather
than a curiosity.

**It also settles the default, more sharply than the earlier note did.** The
diagnostic found 0.5 (wrong by +0.119 against the unresolved truth of 0.3808)
and the strain's own resolved value (wrong by −0.0849) roughly comparable in
accuracy, so the choice rested on the direction of the error. That reasoning
now carries weight it did not before: substituting the resolved-pair value
would move 62% of calls and flip 24% of verdicts **towards reporting a
surviving wild-type copy**, on exactly the pairs where assembly truth says
*trans* is more common, not less. Understating *trans* misses resistance.
`DEFAULT_P_TRANS_UNRESOLVED` stays 0.5.

**Coste 2007 dependence, checked rather than assumed.** Three of the 28
isolates come from that cohort. Excluding them: **1,403 of 2,309** moved
(0.6076) and **514** verdict flips (22.3%) --- materially identical, so the
result is not carried by those isolates. Both runs are recorded.

#### Two defects in the registration itself

**The cohort species is mislabelled.** The registered secondary says "the
28-isolate *C. tropicalis* cohort". The 28-isolate cohort is ***C. albicans***:
27 of 28 record `"species": "Candida albicans"` in their zygosity calls, and
the 28th (SRR33436583) carries identical reference contigs (NC\_032089.1
onward). The cohort itself is unambiguous --- it is v1.39's 28 --- so the test
was scored on the cohort the registration names and the label corrected here.
Scoring it as written was impossible, because no 28-isolate *C. tropicalis*
cohort exists in this project.

**The second arm could not be scored.** The registration also names "the 6
*C. albicans* isolates of Section 3.3". Those are keyed throughout by BioSample
(SAMN53807987, 88, 91, 93, 95 and SC5314) and the phase-law analysis worked
from read pairs, not annotation VCFs; no local mapping from those BioSamples to
called VCFs exists. That arm is **reported as unavailable rather than replaced
with a substitute cohort**, per this plan's rule that a set which fails to
produce a measurement is reported and not swapped.

### v1.44 — result

*Plan SHA-256 immediately before this line was added:* `5358f3ec36f63f1434872fb601ac58861155ccf8256f4a1a5be3e878bd2725b3`

**NOT EVALUABLE.** The registration fixed three accessions and required at
least **2 of 3** with at least **100,000** read-resolved pairs. **None of the
three reaches it.**

| isolate | read-resolved pairs | floor |
|---|---|---|
| SRR28254451 | 61,382 | below |
| SRR28254452 | 32,575 | below |
| SRR28254453 | 23,772 | below |

117,729 pairs across all three together, against a floor of 100,000 **each**.
The kernel completed, `v144_failures.json` is `[]`, and the cohort is complete:
all three registered accessions ran and returned a measurement. Nothing failed
mechanically. The isolates are simply not heterozygous enough, at these depths,
to supply the pairs the estimator needs.

**No *trans* value is quoted from these three, and that is the whole point of
the floor.** Each isolate's JSON carries one. Reporting it because the kernel
produced it --- or pooling the three to clear 100,000 --- would be exactly the
move this floor was registered to prevent, and the registration's own wording
("reported with per-isolate pair counts") anticipates this outcome. The
artefacts are committed under `data/v144/trans_prior/` so the counts can be
checked.

**The registration expected this.** It states that the primary criterion might
fail and registers it anyway at the same bar, and notes that a more divergent
genome yields fewer resolved pairs. *Pichia kudriavzevii* is more divergent
from its reference than either *Candida* species is from theirs, which is the
same property that made it the right third case.

**What this costs the paper.** The claim that 0.5 is wrong still rests on two
species, and this endpoint does not extend it to a third. "Two points define a
line through anything" was the stated motivation, and that objection stands
unanswered rather than answered negatively --- the result is an absence of
measurement, not a measurement of absence. Section 3.2's species claim is
unchanged and no text needs revising; what changes is that a reader asking
"does this generalise beyond *Candida*?" gets no answer from us.

**Runtime plan hash.** The kernel log stamps
`ee7ade9ca128bdfee8f9dafd9ca9791bfc0f2ea5aae9263a2fa991c6bb3c394c`, which is
not this section's prior hash. v1.39 and v1.40 share this: the kernel computes
the plan digest when it runs rather than carrying the digest fixed at
registration, so it reflects a later state of the file. Recorded, not
corrected --- rewriting the stamp would make the provenance worse, not better.

### v1.43 — consequence: the *C. tropicalis* species entry now ships

*Plan SHA-256 immediately before this line was added:* `e0a5e8987cbc2aba51262e49637de200f2bdb01893d5987f808fe0e755076e7d`

`MEASURED_P_TRANS_UNRESOLVED` carried only *C. albicans*. The comment beside it
stated the condition for adding *C. tropicalis* --- that 0.1908 rested on one
study, and the entry would be withheld "until that is settled". v1.43 settled
it, and the entry has now been added at **0.1991**.

The value pools **all five** studies: 705,306 *trans* of 3,542,857
read-resolved pairs, Wilson 95% CI [0.1987, 0.1995]. It is deliberately
neither Fan 2023's 0.1908 (1,979,816 pairs) nor v1.43's 0.2096 (1,563,041
pairs), and a test pins it against reverting to either.

**This changes no output.** Nothing in the library reads the table
automatically --- `grep` confirms the only consumers are the two `__init__`
re-exports and tests, and the `annotate` CLI never consults it. A caller must
ask for the value by name, `DEFAULT_P_TRANS_UNRESOLVED` stays 0.5, and an
unmeasured species still gets `None` rather than a guess. The entry makes a
measurement available; it does not apply it.

**The caveat travels with it.** The docstring now states on both entries that
these are measured on pairs the reads *resolve* while the parameter is applied
to pairs they cannot, that the unresolved fraction exceeds the resolved one by
about 0.08 in all three genomes with assembly truth, and that substituting a
table value therefore lowers P(no wild-type copy) on exactly the pairs where
*trans* is more common. Shipping the number without that warning would invite
the substitution v1.50 and v1.51 argue against.

Three tests encoded the old state and were updated rather than deleted. Two
named their own condition --- "while its question is open", "until it is
scored" --- so discharging it is what they asked for, and the replacement
records that the assertion was reversed and why. The third was written earlier
today and asserted the table was *albicans*-only; it now checks the thing that
actually matters for v1.51's secondary, which is that the 28-isolate cohort was
scored at the *albicans* value because the cohort is *albicans*.

## v1.52 — The third species, attempted again on different isolates

*Plan SHA-256 immediately before this line was added:* `796c554a10fc190892f52e5a8b1ea8d2b61c8da30eb36fc2f0df07160cacd569`

Registered 2026-12-30, after v1.44 returned NOT EVALUABLE and **before any
isolate selected by the rule below has been called**.

### Why this exists, and what went wrong before

v1.44 asked whether "0.5 is wrong" holds beyond *Candida* and returned no
measurement: none of its three *Pichia kudriavzevii* isolates reached the
registered 100,000 read-resolved-pair floor (61,382; 32,575; 23,772).

The diagnosis is **heterozygosity, not depth**. Those isolates carry
20,807--28,222 heterozygous sites against roughly 100,000 in the *C. albicans*
genomes measured here, while their resolved fractions were a healthy
0.62--0.79. Pairs within a fixed window scale steeply with heterozygous-site
density, so the shortfall is in the sites, not in the reads' ability to link
them. Sequencing the same strains deeper would not fix it.

All three came from **PRJNA1084001**. Heterozygosity varies between strains of
one species, so the reasonable next step is different strains from different
studies --- not more of the same.

### What is NOT changed

**The floors and the primary bar are identical to v1.44**: at least 2 of 3
isolates with at least **100,000** read-resolved pairs each, and the same
primary. Lowering a floor that a species has just failed would be moving a bar
after seeing data, which this plan forbids; if *P. kudriavzevii* cannot clear
it, the honest outcome is a second NOT EVALUABLE and this endpoint accepts
that in advance. **Pooling across isolates is not permitted**, for the same
reason it was not permitted in v1.44.

### Isolate selection, fixed here

From `data/pkudriavzevii_ena_snapshot.tsv` (575 runs), taking only runs that:

1. are **not** in study **PRJNA1084001** --- the study every v1.44 isolate came
   from, excluded as a block rather than isolate by isolate;
2. are not SRR28254451, SRR28254452 or SRR28254453;
3. carry a `base_count` of at least **2,000,000,000**;
4. list **two** files in `fastq_ftp`, that is, are paired.

Then: one run per study, the deepest; studies ordered by that run's
`base_count` descending; **the first three studies supply the set.**

**Disclosure.** The depth ranking of unused runs was inspected before this rule
was written, so the rule is not blind to `base_count`. It is blind to the
measured quantity: nothing about heterozygous-site count, resolved pairs or the
*trans* fraction of any candidate has been computed or read. Depth is a
covariate here and the outcome is pair count, which depth has just been shown
not to determine.

One study per isolate is required so that a second failure cannot again be a
property of a single study's strains.

### Criteria

1. **Primary** --- as v1.44: the *trans* asymptote is below 0.5, with its 95%
   interval excluding 0.5, in at least 2 of 3 isolates.
2. **NOT EVALUABLE** unless at least 2 of 3 isolates yield at least 100,000
   read-resolved pairs. Reported with per-isolate pair counts and per-isolate
   heterozygous-site counts, so a second failure is diagnosable rather than
   merely recorded.

### What this endpoint cannot do

It cannot make *P. kudriavzevii* heterozygous. If these three isolates also
fall short, the conclusion is that this species is not measurable by this
estimator at this window, which is a fact about the method's reach and will be
stated as a limitation rather than retried a third time on further isolates.
No isolate is swapped after measurement.

### Three limitations addressed, and a stale citation found while addressing one

*Plan SHA-256 immediately before this line was added:* `0d8ad400cc76feb45a6a6ddc9643238e5c82992be7ae8c41bcad59b9185b8dc6`

**The estimand ambiguity.** `MEASURED_P_TRANS_UNRESOLVED` is named for where
its values are *applied*, not where they were *measured*, which invites the
substitution v1.50 and v1.51 argue against. A second table,
`MEASURED_P_TRANS_ON_UNRESOLVED_PAIRS`, now carries the assembly-derived
measurements for the population the parameter actually governs --- 0.3808,
0.3897 and 0.3795 for NCYC 4144, 4145 and 4146 --- keyed by genome and not
by species, so it cannot be used as a lookup default. Read together the two
tables say that 0.5 is wrong on the resolved population and a resolved-pair
value is wrong on the unresolved one, which is why the shipped default matches
neither. No output changes.

**The framing.** The paper now states in the abstract and in a dedicated
Introduction paragraph that it is a measurement and instrument paper, that it
does not establish phenotypic prediction, and that the MIC bound is given
early because it bounds how the rest should be read. Nothing is retracted and
the null is no less prominent; what changes is what the paper claims to be.
The previous framing --- two aims, one achieved and one not --- invited the
reading that half the work failed, when the failed half is a scope statement
about what public cohorts can currently support.

**The truth-set denominator, which was stale.** Limitations said "the complete
truth set evaluates 14 rows". `ROADMAP.md` states that
`truth_report_complete` (six labels) and `truth_report_expanded` (14 labels)
are retained **as history**, and the SHA-256 of the shipped
`data/truth_set.tsv` matches only `truth_set_report.json`. The current report
evaluates **60 of 63 rows** and yields **18 evaluable variant labels**,
11/1/2/4 TP/FP/FN/TN, precision 0.917 on *n* = 12 (Wilson 95% CI 0.65--0.99)
and recall 0.846 on *n* = 13 (0.58--0.96). The manuscript was citing a report
retained as history and so **understating its own evidence**, and the "14
rows" figure appears to conflate that report's row count with the other
historical report's label count.

Corrected in both documents. The correction raises the denominator and at the
same time introduces 1 false positive and 2 false negatives that the paper had
never quoted, because the perfect 2/0/0/4 came from the six-label subset: the
numbers are quoted with their intervals rather than the point estimates alone,
since reporting the larger denominator while omitting what it costs would be
cherry-picking in the other direction.

Four tests pin this, because nothing else could catch it --- each of the four
reports is valid output for a different input, so staleness is invisible to
any check that does not compare hashes. One asserts the current report matches
the shipped truth set, one asserts the historical reports do not, one asserts
the manuscript quotes the current denominators, and one asserts that 0.917 and
0.846 never appear without *n* = 12 and *n* = 13 beside them.

**Not fixed: the third species.** v1.52 is registered and running. If those
three isolates also fall short of the pair floor, the limitation stands and
the registration forbids a fourth attempt.

### v1.52 — amendment: the calling chain, fixed before any isolate was measured

*Plan SHA-256 immediately before this line was added:* `2548c23abfd09c8b195f59b8a913dd0e8f429fd33f6ba2b5180addd97e4338e3`

v1.52 promises bars identical to v1.44's. Identical bars require an identical
estimator, and the download pipeline written for this run does not provide
one. It calls with `bcftools mpileup -a AD` and applies **no quality filter**;
v1.44's kernel called with `-a AD,DP` and then filtered on
`QUAL>=30 && FORMAT/DP>=10`.

That difference runs in the direction that would flatter this endpoint. An
unfiltered call set carries more heterozygous sites, more het sites give more
pairs within the window, and pairs are exactly what v1.44 fell short of.
Scoring the pipeline's own VCFs could therefore clear a floor that v1.44's
filtered calls could not, and the result would be a comparison between two
calling pipelines wearing the costume of a comparison between isolates.

**Calling is redone from the BAMs** with v1.44's chain, in
`examples/score_v152_third_species.py`. The alignments are comparable without
change: both use `bwa mem` with the same read-group format piped to
`samtools sort`, and the `-m 1G` sort buffer in v1.44's invocation changes
memory use rather than output. The pipeline's own VCFs are left unscored;
their only role was the pipeline's own guard against a silent empty run.

**The interval.** `calibrate` emits the per-model fits but no confidence
interval, so the asymptote is treated as a binomial proportion on the resolved
pairs and given a Wilson interval, as v1.43 and v1.51 did. The asymptote is
the flat model's `p_trans`, not `p_trans_adjacent`.

Recorded before any of the three isolates finished downloading, let alone
being called. Nothing about the measured quantity is known at this point.

**One further note on why depth was never the question.** v1.44's isolates
reached a mean depth of 277x, and still returned 20,807--28,222 het sites. The
shortfall was never coverage, so v1.52 selecting on depth does not select on
the outcome.

### v1.52 — moved to Kaggle, before any isolate was measured

*Plan SHA-256 immediately before this line was added:* `50d8716499f6b766948d3ed517e442249d9c7cf479d1763f555c7760ca5a1649`

The local run was stopped partway through the first isolate's alignment and
the endpoint moved to Kaggle, at the user's instruction. **Nothing measured
locally is carried over**: the three kernels redo download, alignment, calling
and calibration from the accessions, so no partial local state can influence
the result. The local scratch was deleted.

**Three kernels, one isolate each** (`mycoamr-v152-trans-1`, `-2`, `-3`),
rather than v1.44's one-kernel-for-three. v1.44's isolates cost about 98
minutes apiece; v1.52's carry roughly four times the bases --- 11.0 to 11.8
Gbase against a 10.8 Mb genome, about 1,100x --- and `bcftools mpileup` scales
with depth, so three in one session would risk the 12-hour cap and a session
dying on the third would waste the two before it. All three are RUNNING.

**What is unchanged, and must be.** The accessions are the three the selection
rule fixed. The floors are 100,000 read-resolved pairs per isolate and 2 of 3
for evaluability. The primary bar is v1.44's. The calling chain is v1.44's:
`mpileup -a AD,DP -q 20 -Q 20`, `call -mv`, then
`filter -i 'QUAL>=30 && FORMAT/DP>=10'`. The measurement runs through
`mycoamr.cli calibrate`. No downsampling. The kernels refuse to run unless
v1.52 is registered in the commit they clone.

**One defect fixed in moving.** v1.44's kernel downloaded the *P. kudriavzevii*
genome to a file named `ctrop.fa.gz` and built its `bwa` index under that
prefix --- a *C. tropicalis* name on a *Pichia* reference, self-consistent but
a trap for anyone reading it. The v1.52 kernels use one name throughout and
index the fasta itself. The reference is unchanged and verified: 5 contigs,
10,812,555 bases, digest `230ca1f15650b91f`, matching the fingerprint v1.44
fixed and checked locally against a fresh download before the kernels were
pushed.

**The local pipeline's own VCFs never mattered.** They were called with
`-a AD` and no quality filter, and the earlier amendment already required
re-calling from the BAMs. Discarding them costs nothing.

## v1.53 — does 0.097 hold in C. albicans isolates never used to fit it?

Registered 2026-12-30, before any read was downloaded. SHA-256 of this file
immediately before this line was added: `ed40dedd5656111a`.

**The question.** The shipped *C. albicans* `p_trans` of 0.097 was fitted on
six isolates and is the paper's headline parameter. Every test of it so far
has either reused those isolates or changed species. This endpoint asks the
narrower question that has never been asked: in *C. albicans* isolates that
played no part in the fit, does the measured value fall where the fit says?

**What is available, and the limitation that follows.** ENA holds 6,234 runs
already consumed by this project. Querying `tax_eq(5476)` for paired
Illumina WGS leaves 49 unused runs at or above 2 Gbase, and lowering the bar
to 0.7 Gbase leaves 174 — **all of them from a single study, PRJNA1378240**.
The public *C. albicans* corpus is, for this project's purposes, exhausted.

This endpoint therefore cannot distinguish "0.097 replicates" from "0.097 is
also this study's value". It is a held-out replication in isolates, not in
studies, and it is registered as such. A result inside the window supports
the parameter without establishing that it travels; a result outside it is
evidence against, and would be reported whichever way it falls.

**Isolates, fixed here.** The two deepest distinct samples among the unused
runs, one run each:

- SRR36384959, sample SAMN53831839, 3,807,886,290 bases
- SRR36384891, sample SAMN53831884, 3,530,092,194 bases

**Reference.** The same *C. albicans* SC5314 assembly every earlier
*C. albicans* endpoint used, verified by the same contig/length/digest
fingerprint guard.

**Calling chain, identical to v1.44 and v1.52.** `bcftools mpileup -a AD,DP
-q 20 -Q 20`, `call -mv`, then `filter -i 'QUAL>=30 && FORMAT/DP>=10'`.
Identical bars require an identical estimator.

**Floor.** 100,000 read-resolved heterozygous pairs per isolate, the same
floor v1.44 and v1.52 carry. *C. albicans* cleared roughly 100,000 het sites
per isolate in the original six, so unlike *P. kudriavzevii* this floor is
expected to be met; if it is not, the isolate is NOT EVALUABLE and no value
is quoted from it.

**Primary bar, fixed before measurement.** For each isolate that clears the
floor, the near-range flat-model `p_trans` with a Wilson 95% interval. The
endpoint is met if **both** isolates' point estimates fall within
**[0.080, 0.115]** — the shipped 0.097 plus or minus the width of the
published CI [0.090, 0.104] extended to cover between-isolate spread
observed in the original six (0.0950 to 0.1000) with a margin. This window
is written here before any read is downloaded.

**Failure modes, declared.** One isolate inside and one outside is a partial
result and is reported as "did not replicate in 1 of 2", not rounded to
either verdict. Both outside is a failure to replicate and would require the
manuscript to say so. Neither outcome permits re-selecting isolates: the
corpus has one study left, and this spends it.

**What will not happen.** The six-isolate fit will not be re-pooled with
these two. The headline 0.097 stays as published; this is a test of it, not
an update to it.

### v1.52 — result: NOT EVALUABLE, and the diagnosis from v1.44 is confirmed

*Plan SHA-256 immediately before this line was added:* `4dcba19ff624a075`

Scored 2026-12-31 from `data/v152/trans_prior/`, the committed Kaggle output
of three one-isolate kernels. Two produced a measurement; the third,
SRR38562927, did not — `bwa mem` hit the 10-hour subprocess timeout on an
11.5 Gbase run and the kernel recorded the failure rather than a number.

| isolate | pairs | floor | het sites | mean depth |
|---|---|---|---|---|
| SRR10839699 | 64,774 | below | 33,269 | 1017.9x |
| SRR10839695 | 64,010 | below | 33,106 | 961.4x |
| SRR38562927 | — | no measurement | — | — |

**0 of 3 isolates clear the 100,000-pair floor against a registered
requirement of 2 of 3. NOT EVALUABLE**, for the second time in this species.

**The v1.44 diagnosis is now confirmed rather than inferred.** v1.44 argued
the shortfall was heterozygosity and not depth, on isolates at 277x. These
two ran at **962x and 1018x** — roughly 3.5 times deeper, on different
isolates from different studies, with the filtered calling chain v1.52
registered — and returned **33,106 and 33,269 heterozygous sites**, against
roughly 100,000 in *C. albicans*. Tripling depth did not move the het-site
count. *Pichia kudriavzevii* does not carry enough heterozygosity for this
measurement, and no amount of sequencing will change that.

**No value is quoted.** The two below-floor isolates return flat `p_trans`
of 0.2259 and 0.2314; neither is reported as a result and they are not
pooled. v1.44 refused that move and this endpoint refuses it on the same
grounds. The registration forbids a third attempt and that stands.

### v1.53 — result: FAILED TO REPLICATE

*Plan SHA-256 immediately before this line was added:* `4dcba19ff624a075`

Scored 2026-12-31 by `examples/score_v153_out_of_sample.py` from
`data/v153/trans_prior/`. Both registered isolates produced a measurement and
both failure lists are empty. The reference guard passed with the registered
fingerprint printed back: 8 contigs, 14,282,666 bases, `504c7ff6b5592170`.

**EVALUABLE.** Both isolates clear the 100,000-pair floor, by a wide margin.

| isolate | pairs | flat `p_trans` | 95% Wilson | window [0.080, 0.115] |
|---|---|---|---|---|
| SRR36384959 | 311,185 | **0.2984** | [0.2968, 0.3000] | outside |
| SRR36384891 | 285,521 | **0.2940** | [0.2923, 0.2956] | outside |

**Both point estimates fall outside the registered window. By the failure
mode declared before any read was downloaded, this is a failure to
replicate.** The intervals are narrow — 300,000 pairs apiece — so this is not
an imprecision result. The measured value is roughly three times the
published 0.097, and the window is missed by a factor of 2.6.

**What this does and does not overturn.** It does not touch the measurement
itself: the original six isolates give 0.0902 to 0.0937 and v1.42's second
study pooled 0.1083, and all three numbers stand. What it overturns is the
*scope* those numbers were being given. Within *C. albicans* the parameter
now takes at least two clearly separated values depending on which isolates
are measured, and the published 0.097 characterises one of them, not the
species.

**This is consistent with prior art already recorded in this file.** v1.41
amendment 1 noted that `mycoamr.zygosity.calibrate` ships
`REFERENCE_P_TRANS_ADJACENT = 0.042` for eight laboratory-adjacent isolates
against `REFERENCE_P_TRANS_ADJACENT_DIVERGENT = 0.272` for one divergent
clinical isolate. These two isolates give `p_trans_adjacent` of 0.2461 and
0.2455 — close to the divergent constant, while the original six sit near the
laboratory-adjacent one. The literature already said the prior does not
transfer; this endpoint measures how far it fails to transfer within a single
species, which had not been quantified.

**The single-study limitation registered in advance now cuts the other way.**
The registration warned that a result inside the window could not distinguish
"0.097 replicates" from "0.097 is also this study's value". A result this far
outside carries the mirror-image caveat: it establishes that the value is not
constant across *C. albicans*, but two isolates from one study cannot say
where the boundary lies or which class is typical.

**The published 0.097 is not updated and the six-isolate fit is not
re-pooled**, exactly as registered. What changes is the claim attached to it.

### After v1.53 — exploratory, not registered: what the threefold spread tracks

*Plan SHA-256 immediately before this line was added:* `c1f35a4c42d38e35`

**This section is exploration and is labelled as such everywhere it is
used.** It was written on 2026-12-31 after v1.53 returned its result, to
understand that result. No threshold was fixed before the answer was known.
Nothing confirmatory rests on it, and it would need prospective registration
on isolates not used here before it could support a claim.

**What the step profile shows.** The v1.53 isolates do not differ from
v1.42's by a constant offset at long range; they differ from step 1 onward.
Trans fraction by heterozygous-site step:

| isolate | 1 | 2 | 4 | 6 | 8 |
|---|---|---|---|---|---|
| SRR27719056 (v1.42) | 0.0609 | 0.0874 | 0.1223 | 0.1534 | 0.1827 |
| SRR27719058 (v1.42) | 0.0627 | 0.0890 | 0.1232 | 0.1519 | 0.1711 |
| SRR36384891 (v1.53) | 0.2455 | 0.2771 | 0.3117 | 0.3306 | 0.3400 |
| SRR36384959 (v1.53) | 0.2461 | 0.2796 | 0.3144 | 0.3354 | 0.3408 |

The curves have the same shape and differ in level, and the level is already
set at adjacent sites. The two v1.53 isolates agree with each other to three
decimal places, so this is a reproducible property of the material rather
than noise. Heterozygous-site counts (87,005 and 87,510 against v1.42's
61,209 to 80,844) and resolved fractions (0.775-0.788 against 0.789-0.797)
are close enough that neither explains a threefold difference.

**The adjacent fraction predicts the near-range value across everything
measured here.** Pooling all 38 isolates this project has measured with both
quantities, across three species and six registered endpoints:

- pooled OLS `flat = 0.0468 + 0.8868 x adjacent`, Pearson r = 0.977
- within *C. tropicalis* alone, n = 24 spanning adjacent 0.092-0.207,
  r = 0.926 — so this is not an artefact of between-species clustering
- within *C. albicans*, n = 9, r = 0.999; within *P. kudriavzevii*, n = 5,
  r = 0.993

**Held out, it predicts what the published constant misses.** Fitting on the
36 isolates excluding v1.53 and predicting v1.53's two gives a mean absolute
error of 0.0370. On those same two isolates the published 0.097 is wrong by
0.1992 and the conventional 0.5 by 0.2038. The cheap statistic is about 5.4
times closer than the constant the paper publishes, on exactly the isolates
where that constant fails. Holding out all *C. albicans* gives 0.0148, all
*P. kudriavzevii* 0.0115.

**Why this matters practically.** `mycoamr calibrate` already emits
`p_trans_adjacent`, and adjacent pairs are the cheapest pairs to resolve —
they need the shortest reads and the least depth. So a user who cannot
assume 0.097 is not stuck: the quantity that tells them which regime they
are in is one they can measure on their own genome without a long-read
assembly.

**What this is not.** It is not a validated predictor. It is a line through
38 points chosen after seeing the result that prompted it, the error on the
one genuine out-of-sample test is 0.037 rather than zero, and the predictor
and the target are both derived from the same pairs in the same BAM, so they
are not independent measurements. Reported as exploration.

Artefact: `data/validation/adjacent_predicts_flat.json`, produced by
`examples/explore_adjacent_predicts_flat.py`.

### v1.54 — exploratory: why four MIC arms were unestimable, and what the one estimable stratum shows

*Plan SHA-256 immediately before this line was added:* `37f446aaa7185ffa`

**Exploratory. It does not revise v1.38 and v1.38's registered null stands
as published.** Run 2026-12-31, after the fact, and labelled as such
wherever it is used.

**Part A — the four null arms failed for two different reasons, and neither
is "no effect".** *C. albicans* n=25 fails by **collinearity**: only 2 of 25
isolates carry a buffered call and 23 have unbuffered fraction >= 0.9
(VIF 8.8 binary, 36.3 af_sum). *C. tropicalis* n=50 fails by **absence**: 2
carriers in total, and 59.9% of bootstrap designs are rank-deficient --- a
figure independent code reproduces against the 59.8% already in this plan.
*C. tropicalis* n=80 is estimable (10 carriers, 7 buffered) but its
mutations are unmatched. A carrier-only reanalysis cannot rescue any of
them: *C. albicans* rho = 0.03, *P* = 0.88; *C. tropicalis* slope -1.72
(-4.46, +1.19), with buffered carriers carrying the highest MICs, confounded
by mutation severity. The variation needed is not in these cohorts.

**Part B — the target was mis-sized.** Allele-replacement increments for
hom versus het are {2, 3, 1, 1, 1} doublings across the *MRR1*, *UPC2* and
*ERG11* series, median 1 doubling and assay-dependent. The registered arms
were built to detect 4.5 to 25.5 doublings. They were powered for an effect
nobody claims.

**Part C — a design that could detect it.** Carrier-only,
mutation-stratified, balanced het/hom within stratum, fixed assay, Tobit
primary for ceiling-censored MICs. Under the registered three-condition
rule, N = 40 gives 0.84 power at delta = 1 / sigma = 1, against 0.000 for
the old design; N = 160 gives 0.88 even at sigma = 2. Censoring bias is
-0.12 doublings under OLS against -0.006 under Tobit.

**Part D --- run on the one existing stratum that meets the floor.** A newly
sampled cohort is not runnable here. The floor was fixed in
`carrier_stratified_tobit_protocol.md` before the model was written:
a stratum is analysed only with **>= 8 buffered and >= 8 unbuffered**
carriers. Of four candidates, exactly one passes --- \citet{fan2023}
*ERG11* `Y132F, S154F` at copy number 2, 16 buffered against 14
unbuffered. The others (`G464S`, `Y132F` alone, the triple, `Y257H`,
and the Keighley *C. tropicalis* inputs) fall below it and were not fitted.

| analysis | n | beta (doublings) | 95% CI | verdict |
|---|---|---|---|---|
| **primary**, Tobit, CN=2 stratum | 30 | **+1.698** | +0.780, +2.673 | positive |
| S1, same stratum, all copy numbers | 57 | +0.700 | -0.288, +1.708 | null |
| S2, continuous dosage (v1.38's model) | 119 | -0.034 | -0.778, +0.863 | null |

OLS agrees with the primary (+1.625, Freedman-Lane *P* = 0.0028,
delta-AIC -8.46). **S2's OLS reproduces v1.38 exactly** --- beta
+0.3787327272463 against v1.38's committed +0.3787327272463, delta-AIC
0.7863442725723928 against 0.7863442725723928, the permutation *P* differing
only in its draw. That is the join: this is the same data and the same
pipeline, and the primary is a genuine subgroup of v1.38's own cohort.

**How this sits with the registered bound, which it does not overturn.**
v1.38 bounds the effect below 1.125 doublings; the primary here is +1.698,
which is above that. These are different estimands on different subsets.
v1.38 pools copy numbers 2 to 16, where zygosity and amplification are
confounded and 47 of 104 carriers have no well-defined buffered state at
all; the primary restricts to the diploid stratum where the two separate.
The bound is a statement about the pooled frame and remains correct there.
What the stratum adds is that the pooled frame was the wrong place to look.

**What would make a reviewer right to discount it.** n = 30, one
substitution pair, one cohort, and a stratum whose eligibility floor was
chosen with the data already in hand --- the state-by-copy-number
cross-tabulation was inspected before the protocol was written, which the
protocol itself records. Against that: the floor admitted exactly one
stratum, so there was no menu of *P*-values to pick from, and +1.698 lands
inside the 1 to 3 doublings the allele-replacement experiments give
independently. Confirmation still needs the prospective cohort in Part C,
which has not been run.

Artefacts: `examples/null_arms_solution.py`,
`examples/carrier_stratified_tobit_run.py`,
`data/validation/null_arms_solution.{json,md}`,
`data/validation/carrier_stratified_tobit{.json,_protocol.md,_result.md}`,
`data/validation/allele_replacement_synthesis.tsv`.

### v1.55 — a new carrier cohort: east-China *C. tropicalis* (Lancet Microbe 2026)

*Plan SHA-256 immediately before this line was added:* `d3e5792d4bcb7b26`

*Registered 2027-01-01 before any read in this cohort was fetched or
called. This section is the registration; calling batches are generated
from the Keighley template by `kaggle/make_lancet2026_kernels.py`.*

**Why this cohort.** The 2027-01-01 sweep
(`data/validation/new_cohort_sweep_2027-01-01.md`) enumerated ENA WGS
studies for both species and traced their papers. Every previously
unexamined candidate failed on availability (no MICs), on variance
(Scott: FLC MIC50 0.5 in 98/101), on design (population sequencing in the
MBE evolution study; engineered strains elsewhere), or on access
(paywalled supplements). One candidate has all three ingredients at
stratum-plausible size: the multicentre east-China *C. tropicalis*
collection of *Lancet Microbe* 2026 (doi `10.1016/j.lanmic.2026.101509`,
CC BY): 1,184 clinical isolates, 356 azole-resistant, with a published
per-isolate supplement (MMC2 sheet p1) giving SRA accession and numeric
fluconazole MIC for every isolate, and DNA WGS reads public under
`PRJNA1221074`.

**Cohort (fixed here, applied without reference to MIC or genotype).**
The 245 isolates in `data/lancet2026/tropicalis_cohort.tsv`: supplement
rows with a DNA (non-RNA) SRA accession. Membership is defined by
accession availability alone. The remaining 939 isolates were not
sequenced (or RNA-only) and are out of scope; that restriction is a
property of the deposit, recorded here, and any MIC×zygosity signal must
be read with the unsequenced majority in mind.

**What was known when this was registered. Stated, not hidden.** From the
supplement enumeration: the MIC distribution (84 isolates at the 256
µg/mL ceiling, 69 at 2, 33 at 1, 19 at 4, 18 at 128, handfuls below/at
8–64), the paper's group labels, and the abstract's lineage findings
(DST225 azole-resistant ancestors retaining *ERG11* Y132F+S154F; DST849
multidrug-resistant expansion largely from urinary isolates). **No
zygosity call for any isolate exists yet:** no read has been fetched for
this endpoint, no BAM built, no allele depth inspected, no copy number
computed. The predictor is entirely unobserved. The paper's own
*ICL1* Y43T LOH observation concerns a different locus and is not a
predictor here.

**Calling (fixed here).** The Keighley *C. tropicalis* pipeline unchanged
(bwa → bcftools mpileup/call → csq, MYA-3404 `ctropicalis-mya3404-
reference` dataset, uniform read-pair subsample as in the template),
in batches of 12. Outputs: per-isolate csq VCF + coverage BED + depths
row, exactly as the Keighley batches. One isolate per patient is *not*
asserted: the supplement gives no patient key, so independence is
addressed by the clonality sensitivity below, not assumed.

**State and copy number (fixed here).** Zygosity state at each *ERG11*
missense substitution from the package posterior on read depths
(`p_no_wt` per substitution, v1.38's path): buffered `p_no_wt < 0.05`,
unbuffered `p_no_wt > 0.95`, intermediate excluded and counted.
*ERG11* copy number from per-contig depth in the call outputs
(median ERG11-contig depth / genome-wide median depth × 2, rounded);
CN=2 eligibility window [1.5, 2.5]. Fan's or the paper's heterozygosity
columns are never predictors.

**Primary analysis (fixed here).** The v1.54 design instantiated on this
cohort: within the CN=2 stratum of the dominant *ERG11* substitution
pair (the stratum is whichever complete *ERG11* substitution set passes
the floor below; if more than one passes, all are fitted and reported —
no selecting the favourable one), Tobit `log2MIC ~ 1 + unbuffered` with
MIC = 256 µg/mL treated as censored at the ceiling (log2 = 8; Sensititre
YeastOne top well, Appendix 1), 95% CI by within-state bootstrap, plus
the OLS triptych (Freedman–Lane, bootstrap CI, ΔAIC) for comparability.
A stratum is fitted only with **≥8 buffered and ≥8 unbuffered** carriers
(v1.54 floor, unchanged). A pooled Tobit with stratum fixed effects
across all both-state strata is reported as a labelled sensitivity,
with the v1.55 pooled protocol's caveats, whatever it shows.

**Clonality sensitivity (fixed here).** Pairwise SNP distances from the
csq VCFs; clusters at ≤10 core SNP differences are treated as one
epidemiological unit (one isolate per cluster, chosen by accession
order) and the primary fit is repeated. If the effect exists only with
clonal duplicates included, that is the result.

**Decision rule (fixed here).** Positive requires all three registered
conditions in the positive direction: Tobit CI excluding 0 with β > 0,
Freedman–Lane p < 0.05, ΔAIC ≤ −2. A backwards effect meeting all three
is reported as contradicting buffering, per v1.38's rule. Fewer than 30
carriers called, or no stratum at floor, is NOT EVALUABLE with the
reason named — as with v1.24, the floor does not move afterwards.

**Declared failure modes.** (i) Saturation: resistant isolates already
homozygous (the CHIF-NET outcome) — expect few buffered carriers.
(ii) Clonality: one expanding lineage contributes most carriers, so
effective n collapses under the sensitivity above. (iii) Copy number:
tandem *ERG11* amplification puts most carriers outside CN=2 (the Fan
AZR outcome), leaving the primary stratum empty. Each is a reportable
result, registered in advance so none can be redescribed post hoc.

### Standing registration — the MIC test, locked in advance, for any cohort that later qualifies

*Plan SHA-256 immediately before this line was added:* `d3e5792d4bcb7b26`

*Registered 2027-01-01. This section binds every future application of the
carrier-stratified MIC test to a cohort that does not exist in this project
today. It exists so that when a qualifying cohort appears, the analysis is
read off this section rather than chosen after seeing the data. v1.55
registers the one cohort already in hand; this section governs the next one,
whatever it is.*

**Why a standing registration and not another per-cohort one.** The screens
(`new_cohort_screen.md`, `new_cohort_sweep_2027-01-01.md`,
`popp2019_evolution_screen.md`) have now closed every public route: the
species set is closed on heterozygosity grounds, clinical collections
under-sample the buffered state by construction, and the best-designed
evolution cohort in the literature (Popp et al. 2019) predates deposited
reads. The remaining candidates are cohorts that have not been released or
not been run. Registering the analysis per cohort, as each appears, lets the
design be shaped by what the cohort turns out to contain. Registering it once,
now, does not.

**A cohort qualifies only if all five hold, checked in this order and
recorded before any zygosity call is made.**

1. **Species.** *C. albicans* or *C. tropicalis*. The v1.13 heterozygosity
   criterion (2–6 het variants/kb in *C. tropicalis*, 3.2–9.9 in
   *C. albicans*, 0.16–0.95 in *C. parapsilosis*) excludes the rest; it is
   not revisited to admit a cohort.
2. **Reads.** Per-isolate or per-colony short or long reads, publicly
   deposited, sufficient for allele depth at the resistance locus.
   **Population-pooled sequencing does not qualify**, because a subclonal
   allele fraction is not a zygosity. This is what disqualified the MBE 2023
   evolution cohort and it is not relaxed.
3. **Zygosity instrument.** Zygosity must be derivable from read depths by
   the package posterior. **Sanger, Southern blot, or any presence/absence
   genotype does not qualify** — the disqualifier recorded for Popp et al.
   2019 and the Mycopathologia 2026 cohort.
4. **Phenotype.** A numeric per-isolate or per-lineage MIC, on a stated
   scale, with a stated ceiling. **MIC variance is required, not merely MIC
   presence:** at least three distinct MIC levels among carriers, with no
   single level holding more than 80% of them. This is what the Scott 2026
   cohort failed (MIC50 0.5 µg/mL in 98 of 101) and the reason
   "MICs are unavailable" was the wrong diagnosis.
5. **Stratum size.** After calling, at least one complete substitution set
   within a single copy-number stratum carrying **≥8 buffered and ≥8
   unbuffered** carriers. This is v1.54's floor, unchanged, and it does not
   move after the counts are seen.

A cohort failing any of the five is NOT EVALUABLE, with the failing
criterion named. Pooling two cohorts to reach criterion 5 is curating to a
threshold and is not done; cross-cohort pooling is reportable only as a
labelled sensitivity with stratum fixed effects, never as the primary.

**The analysis, fixed here.** Within the copy-number stratum of each
qualifying substitution set: Tobit `log2MIC ~ 1 + unbuffered`, MIC at the
assay ceiling treated as right-censored at that ceiling's log2, 95% CI by
within-state bootstrap, reported beside the OLS triptych (Freedman–Lane
permutation *P*, bootstrap CI, ΔAIC). Buffered is `p_no_wt < 0.05`,
unbuffered `p_no_wt > 0.95`; intermediate carriers are excluded and counted,
never reassigned. Copy number from per-contig depth against the genome-wide
median, eligibility window [1.5, 2.5] for CN=2. **Where more than one
substitution set passes the floor, all are fitted and all are reported.**
Selecting the favourable one is the failure this section exists to prevent.

**The decision rule, fixed here.** Positive requires all three in the
positive direction: Tobit CI excluding 0 with β > 0, Freedman–Lane
*P* < 0.05, and ΔAIC ≤ −2. An effect meeting all three in the **negative**
direction is reported as contradicting buffering, per v1.38's rule. Anything
else is a null, stated as a null.

**What is not known today, and must stay not known until the cohort is
called.** No zygosity call, allele depth, copy number or carrier count
exists for any cohort this section will govern. Where a candidate's paper
reports zygosity itself — as the *Nature Communications* 2023 *C. tropicalis*
paper does for five isolates — that reported zygosity is never a predictor
here; only the read posterior is. The published MIC distribution of a
candidate may be known before calling, and where it is, it is recorded in
the cohort's own registration, as v1.55 records it.

**Evolution cohorts.** A cohort of evolved lineages qualifies under exactly
the same five criteria. The additional constraint is criterion 2: colonies
must be sequenced individually, not as a passaged population. Where per-
lineage MICs and single-colony reads both exist, the registered contrast is
the same one — buffered against unbuffered carriers within a copy-number
stratum — and the parent lineage is not a comparator, because the parent's
MIC carries no resistance substitution to stratify on.

**Triggers, checked by `examples/check_cohort_triggers.py`.** The named
candidates are `PRJNA1452242` (CHIF-NET 2022–23, 604 *C. tropicalis* with
azole MICs, 0 runs as of 2027-01-01) and `PRJNA1427196` (12 lab-evolved
*C. albicans*, 0 runs, and below criterion 5 regardless). Release of either
triggers criteria 1–4; neither release nor any result changes the floors
above. The script reports release state only. **It never scores.**

### v1.55 amendment — the registered copy-number definition cannot be computed, and would be the wrong one

*Plan SHA-256 immediately before this line was added:* `4406bc9252cab692`

*Registered 2027-01-01 while batches 1-5 were RUNNING and before any VCF
was retrieved or any call inspected. No calling output for this cohort
existed on disk when this was written; the predictor is still entirely
unobserved, which is the only window in which this change is legitimate.*

**What v1.55 registered.** "*ERG11* copy number from per-contig depth in
the call outputs (median ERG11-contig depth / genome-wide median depth
× 2, rounded); CN=2 eligibility window [1.5, 2.5]."

**It cannot be computed from what the batches emit.** The Keighley-template
pipeline pipes `samtools depth -a` through one awk pass that keeps only
(i) 10 kb windows with at least 80% of bases at >=10x, written as a BED,
and (ii) a single genome-wide `MEANDEPTH` to stderr, recorded in the
depths row. Per-base depth is discarded by design — the notebook says so,
to avoid saving a ~14-million-line file — and no per-contig figure is
written at any point. There is no contig depth in the outputs to divide.

**It would also be the wrong granularity.** The amplification mechanism at
issue in this species is *tandem ERG11 duplication* (Nature Communications
2023, already cited here), which is a gene-level event on a multi-megabase
contig. A contig-mean dilutes a few extra copies of one gene to nothing, so
even with per-contig depth retained the registered statistic could not see
the thing the CN stratum exists to control for. This is a defect in the
definition, not only in the plumbing.

**Replacement, fixed here.** *ERG11* copy number is

    CN = 2 x (median FORMAT/DP over ERG11 called sites in <run>.csq.vcf.gz)
             / (genome-wide MEANDEPTH for <run> from its depths row)

rounded for reporting, with the CN=2 eligibility window **[1.5, 2.5]
unchanged**. `bcftools mpileup` is run with `-a AD,DP`, so DP is present at
every call.

**Known biases in the replacement, stated now rather than found later.**
(i) DP is read from post-filter records (`QUAL>=30 && FORMAT/DP>=10`), so
depth at surviving sites is floored at 10 and CN is biased upward in
shallow isolates; an isolate whose genome-wide MEANDEPTH is below roughly
20x therefore cannot produce a trustworthy CN and is excluded from the
CN-stratified primary, counted as excluded. (ii) CN is defined only for
isolates with at least one *ERG11* call; isolates with none are non-carriers
and fall outside the carrier analysis regardless, so this adds no selection
beyond carrier status itself. (iii) The median over called sites is taken,
not the mean, so one miscalled high-depth position cannot move a stratum.

**Everything else is unchanged.** The eligibility window, the >=8 buffered
and >=8 unbuffered stratum floor, the fit-all-passing-strata rule, the
Tobit design with ceiling censoring, the OLS triptych, the three-condition
decision rule, the >=30-carrier NOT EVALUABLE threshold, and the clonality
sensitivity all stand exactly as v1.55 and the standing registration fix
them. This amendment changes one measurement definition and nothing else,
and it does not move a floor in either direction.

## ONT het calling: the aggregation rule for extending phase to ONT-only isolates, v1.56 — POST HOC

*Plan SHA-256 immediately before this line was added:* `7b680783fbe0b53e`

**This rule is post hoc and is labelled so. It was written on 2027-01-02,
after the eight benchmark results were on screen.** What was visible when it
was written: six of eight samples clear F1 >= 0.90 (0.9304, 0.9296, 0.9253,
0.9253, 0.9192, 0.9156) and two do not (0.8904, 0.8634); precision across all
eight runs between 0.913 and 0.953; both failures are recall failures. A
reader should discount this section accordingly, and the discount is the
reason the section says what it says rather than picking the bar that passes.

### Why an F1 bar cannot be the rule, whatever number it is set to

`UNLOCK_F1 = 0.90` (`kaggle/make_ont_het_calling_benchmark_kernel.py:65`) is a
per-sample verdict and was never an aggregation rule. Setting one now by
choosing between "all eight must pass" (fails) and "a majority must pass"
(passes) would be choosing the answer.

There is a stronger objection, and it is the paper's own. The benchmark scores
ONT het calls **against Illumina het calls**, so it measures ONT on the
population Illumina can already call. The extension applies ONT to the pairs
**short reads cannot resolve** — by `docs/LONGREAD_VALIDATION_PLAN.md`,
"exactly the population the 0.5 asymptote and the step-model extrapolation
serve". Validating on the resolvable population and applying to the
unresolvable one is precisely the error this paper already documented and
reported as a failed registered endpoint: trans is 0.2959 on resolved pairs
and 0.3808 on the pairs the reads cannot link, a +0.0813 gap reproduced at
+0.0785 and +0.0810 on two further genomes. Any F1 number, however high, is
measured on the wrong population to license this extension by itself.

### The rule

The extension of the phase measurement to the 40 ONT-only isolates is
permitted only if **all three** conditions hold. They are in increasing order
of what is currently unknown.

1. **Per-isolate screening gate, unchanged.** An isolate's ONT calls may enter
   only if its benchmark F1 >= 0.90. This remains what it always was: a filter
   on which isolates are usable, not the decision to extend. On present
   results this admits six of eight and excludes SAMN17317142 and
   SAMN53807988.

2. **Precision floor on every benchmarked sample: min precision >= 0.90.**
   Not symmetric with recall, and the asymmetry is the point. A false-positive
   het site is phased and contributes a spurious pair, which biases the trans
   fraction. A false negative removes a pair, which costs power and widens the
   interval but does not move the estimate, provided the loss is independent
   of phase. Bias is not recoverable downstream; variance is, and is reported.
   This condition is met at present (minimum 0.913) and that was visible when
   it was written, which is why it is not sufficient on its own.

3. **Population-transfer check. This is the condition that decides it, and its
   outcome is not known.** Stratify the benchmark sites by how well short
   reads link them — the same linkage strata the trans measurement already
   uses, directly resolved / transitively resolved / unresolved. Compute ONT
   F1 within each stratum. The extension is refused if ONT F1 in the
   **short-read-unresolved stratum** falls more than 0.05 below its overall
   F1 on the same sample, in more than one of the admitted isolates. 0.05 is
   half the margin between the 0.90 gate and a perfect call, fixed here before
   the stratified numbers exist.

   This has not been computed. It requires re-running the benchmark with
   per-site linkage strata carried through, and it may fail. If ONT degrades
   on exactly the pairs the extension targets, the extension is worthless and
   the honest outcome is to say so.

### What the extension may claim if all three hold

The trans fraction on short-read-unresolved pairs, **with the ONT error rate
carried explicitly into the interval**, never as a point estimate treated as
exact. It does not license changing `DEFAULT_P_TRANS_UNRESOLVED`, which stays
0.5 for the directional reason already recorded: understating trans understates
P(no wild-type copy) and so misses resistance, the worse clinical error.

### What would falsify the extension

Condition 3 failing in more than one admitted isolate. Or the ONT-derived
trans fraction on unresolved pairs disagreeing with the assembly-derived
0.3808 by more than the two intervals' overlap allows, on the isolates where
both can be computed — in which case the two orthogonal measurements of the
same population disagree and neither should be trusted until that is resolved.

## Excess homozygosity at resistance loci: selection on zygosity, v1.57

*Plan SHA-256 immediately before this line was added:* `111e21610d191836`

**Registered 2027-01-02, before any control locus was extracted, before any
matched set was built, and before any statistic was computed.** The only
numbers seen at the time of writing are those already in the repository: the
42/48 saturation of `gong_allele_dosage.md` and the SN95 genome-wide LOH
burden near 0.357. Neither is an input to this test. Rationale and the
feasibility argument are in `data/validation/zygosity_selection_test_proposal.md`.

### Question

If a heterozygous resistance mutation is buffered by its wild-type homologue,
there is selection under drug pressure to lose that homologue. Resistance loci
should then be homozygous **in excess of what each isolate's own local LOH
background predicts**. If buffering carries no consequence, a resistance locus
should go homozygous at its neighbourhood's background rate.

This tests selection on zygosity. It does **not** test whether P(no wild-type
copy) predicts MIC; that question needs the `null_arms_solution.md` §D cohort
and remains unanswered.

### Cohort

CHIF-NET `PRJNA689765`, the 48 carrier isolates already called under v1.24.
No new sequencing. Control loci are obtained by re-processing the same reads.

### Estimand

Per isolate *i*: `y_i` = 1 if the resistance locus is homozygous, else 0;
`p_i` = the proportion of that isolate's matched control loci that are
homozygous. The estimand is **mean(`y_i`) − mean(`p_i`)**, the excess
homozygosity at resistance loci over the isolate's own matched background.

### Definitions fixed here

- **Resistance locus.** The variant at `call_used` in
  `gong_allele_dosage.json`, already defined per isolate by v1.24. One
  observation per isolate; no new choice is made about multi-carriers.
- **Homozygous.** Allele fraction >= **0.95**, matching the project's existing
  P(no wild-type copy) convention. **Sensitivity at 0.98**, both pre-stated.
- **Control loci.** Sites polymorphic in the species, so they are capable of
  being heterozygous in this isolate — a monomorphic position is not a
  control. Panel loci are excluded from the control universe.
- **Matching.** On the four covariates the atlas protocol already uses: GC
  content, unique-20-mer mappability fraction, repeat overlap, distance to
  nearest repeat; plus local depth, since depth drives calling. Tolerances:
  GC within 0.05, mappability within 0.05, repeat overlap exact on the
  zero/non-zero split, repeat distance within the same tercile as the atlas
  protocol (edges 16,234 and 54,039 bp), depth within 0.5x to 2x of the
  resistance locus depth.
- **Primary control universe: same chromosome as the resistance locus.** This
  is the conservative choice and is deliberate. Chromosome identity is the
  largest confounder available, and if LOH on that chromosome is itself under
  selection because it carries the resistance gene, same-chromosome controls
  absorb part of the signal and bias the test **toward the null**.
  **Sensitivity: genome-wide matched controls.** If the two disagree, the
  chromosome-level effect is itself the finding and is reported as such,
  not resolved by choosing the more favourable one.
- **Aneuploidy.** Isolates with `chr5_cn` != 2 are **excluded from the
  primary**, because at three copies an allele fraction of 1/3 or 2/3 makes
  "homozygous" ambiguous. They are analysed as a registered sensitivity.
  `chr5_cn` is already recorded per isolate.
- **Clonality.** Single-linkage clustering at a 10-SNP distance, the same rule
  and implementation as `examples/score_v155_lancet2026.py`. The primary uses
  **one isolate per cluster**, the one with the highest mean depth. All
  isolates together are a registered sensitivity.

### Floors, all required, else NOT EVALUABLE

- >= **20** declustered carrier isolates with `chr5_cn` == 2;
- >= **30** matched control loci per isolate;
- resistance locus and control loci each at >= **20x** depth.

A cohort failing any floor returns NOT EVALUABLE and no estimate is reported,
as in v1.24. The floors are not moved afterwards.

### Inference

Permutation, 10,000 draws, seed 20270102. Under the null the resistance locus
behaves like one of its matched controls, so each draw replaces each isolate's
resistance locus with one of that isolate's matched control loci chosen at
random and recomputes the statistic. Clusters, not isolates, are the
resampling unit. The 95% interval is a cluster bootstrap at 10,000 resamples.

### Decision rule — all three required

1. Two-sided permutation *P* < 0.05. **Two-sided, although the hypothesis is
   directional**, because the directional version is the weaker test and this
   result would carry the paper's central claim.
2. Cluster-bootstrap 95% CI on mean(`y_i`) − mean(`p_i`) excluding zero.
3. Point difference >= **+0.10**. A smaller excess is not worth the claim even
   if it is detectable.

### What falsifies it

A difference at or below zero, or a CI containing zero, or an excess below
+0.10. Any of these is reported as the registered null branch: resistance loci
go homozygous at their background rate, which is evidence against selection for
loss of the wild-type copy, and it is a **substantive** null rather than the
uninformative kind v1.18 and v1.24 returned, because the design is powered by
construction — every isolate supplies its own matched background, so there is
no stratum that resampling can empty.

### What a positive result would and would not license

It would license: the wild-type copy is lost faster than chance at resistance
loci, so the buffered state is selected against and is transient, which is why
clinical collections under-sample it.

It would **not** license: any claim that P(no wild-type copy) predicts MIC, nor
any change to `DEFAULT_P_TRANS_UNRESOLVED`.

### v1.57 amendment — a closely related test already exists and it is null

*Plan SHA-256 immediately before this line was added:* `76e61d6db7fd9ce7`

Registered the same day as v1.57 and before any v1.57 computation, on finding
prior work that v1.57 as written did not acknowledge. A registration that
ignores a near-neighbour null would misrepresent the prior, so it is recorded
here rather than left for a referee to find.

`atlas_negative_controls_A10k_stratified_gc_matched_v2.json`, section
`panel_enrichment`, already asked whether the 14-gene resistance panel is
enriched for LOH against covariate-matched non-panel windows, over 130 runs,
19 panel windows and 10,000 permutations:

| quantity | value |
|---|---:|
| panel LOH rate | 0.1244 |
| non-panel LOH rate | 0.1060 |
| observed rate delta | +0.0183 |
| null mean rate delta | +0.0217 |
| *P* | **0.5396** (Holm 1.0) |

**Flatly null, and the observed delta sits below the null mean.**

### Why v1.57 is still a different question, and why the prior is now lower

The atlas test is **unconditional**: it asks whether panel windows are in LOH
more often across all runs, most of which carry no resistance mutation at all.
The buffering hypothesis predicts selection only **where a resistance mutation
is present** — there is nothing to buffer, and so nothing to select on, at a
wild-type ERG11. v1.57 conditions on carriage, which is the comparison the
hypothesis actually makes. The two are not the same test and the null above
does not settle v1.57.

That said, the dilution argument cuts both ways and the honest arithmetic is
unfavourable. If carriers are a tenth of the atlas runs and carriers were
homozygous at the panel locus 87.5% of the time against a 10.6% background,
the unconditional panel rate would be near 0.18 against 0.106, a delta of
roughly +0.077 — four times the +0.018 observed. The quantities are not
identical, since the atlas scores a 10 kb window as in LOH or not while v1.57
scores one variant site as homozygous or not, and the carrier fraction of the
atlas is not known. But the comparison is not reassuring and it is recorded
because it is not reassuring.

**No threshold, floor or decision rule in v1.57 is changed by this
amendment.** What changes is the stated expectation: v1.57 is now registered
as a test whose most likely outcome, on this evidence, is its registered null
branch. It is still worth running, because the conditional comparison has
never been made and a substantive null is worth more here than no answer. It
is no longer reasonable to describe it as probably positive, and the earlier
feasibility note in
`data/validation/zygosity_selection_test_proposal.md` §4, which cited a
2.4-fold gap, must be read together with this section.

## LOH at ERG11 by carriage class, v1.58 — supersedes v1.57's primary

*Plan SHA-256 immediately before this line was added:* `a92310756b338f5c`

**Registered 2027-01-02, before any LOH value at ERG11 was computed for any
CHIF-NET isolate in any arm.** v1.57 is withdrawn as the primary design and
survives only as the covariate-matched sensitivity described at its §5. The
reason for replacing it is in the v1.57 amendment: comparing a resistance
locus against *other loci* requires covariate matching to carry the whole
argument, and the atlas already returned a flat null on that comparison.

### The design change

Compare the **same genomic position across isolates that differ in carriage**,
rather than different positions within an isolate. At one position, GC
content, mappability, repeat content, recombination rate and gene density are
identical by construction. Nothing has to be matched because nothing differs.

Gong's Table S1 reports the *ERG11* genotype of all 370 CHIF-NET isolates and
`data/gong2023/gong2023_manifest.tsv` carries a run accession for every one,
so three arms are available:

| arm | *n* | buffering predicts |
|---|---:|---|
| A. functional *ERG11* substitution | 48 | selection to lose the wild-type copy |
| B. substitution without functional support | 218 | **nothing** — carriage but no resistance |
| C. *ERG11* wild-type | 104 | nothing |

**Arm B is the point of this design.** It carries a variant at the same gene
and is not resistant, so it separates "selection because the variant confers
resistance" from "anything whatever about carrying a substitution at *ERG11*".
v1.57 had no such control and could not have made that distinction.

### Predictions, stated before the data

- Buffering true: LOH at *ERG11* in **A > B ≈ C**.
- All three equal: the registered null. No selection for loss of the
  wild-type copy.
- **A ≈ B > C**: not support. Something about substitution-bearing lineages,
  not about resistance, and it is reported that way.

### Cohort and arms actually called

All 48 of arm A (already called under v1.24), all 104 of arm C, and a seeded
random **96** of arm B (seed 20270102, drawn before any call). 248 isolates.
Arm B is sampled rather than taken whole only because of compute; the sample
is fixed in advance and is not re-drawn.

### Outcome

Whether the 10 kb window containing *ERG11* is in LOH, by the atlas criterion
and the atlas pipeline's own parameters (`kaggle/loh_atlas_a/loh_atlas.ipynb`:
window 10,000 bp, MIN_DEPTH 10, MIN_FRACTION 0.8, MIN_QUAL 30, MIN_VAR_DP 10,
MIN_RUN_COVERAGE 0.90), so the numbers are commensurable with the 130-run
atlas already built. The outcome is measured from surrounding heterozygous
sites and does **not** use the resistance variant's own allele fraction, so it
is defined identically in all three arms.

### Primary estimand and rule

P(*ERG11* window in LOH | arm A) − P(*ERG11* window in LOH | arm C).

All three required:

1. Two-sided permutation *P* < 0.05, arm labels permuted, 10,000 draws,
   seed 20270102, clusters as the resampling unit.
2. Cluster-bootstrap 95% CI on the difference excluding zero.
3. Difference >= **+0.10**.

And, because arm B exists and is the reason this design is worth running, a
fourth condition for the result to be called support for buffering:

4. A − B is itself positive with a 95% CI excluding zero. If A − C passes but
   A − B does not, the finding is reported as **carriage-associated, not
   resistance-associated**, which is not support for the hypothesis.

### Secondary, registered now: the shape

LOH probability in 10 kb bins by distance from *ERG11*, to 500 kb either side,
per arm. Selection centred on the variant should raise arm A near zero
distance and decay to the others within roughly the measured LOH tract length
of 100 kb. A uniform elevation flat across 500 kb is a chromosome-scale
difference, not local selection, and is reported as such rather than as
support.

### Held fixed from v1.57

Aneuploidy: `chr5_cn` != 2 excluded from the primary, *ERG11* being on
chromosome 5 in *C. albicans*, with those isolates as a sensitivity.
Clonality: single-linkage at 10 SNPs, one isolate per cluster in the primary.
Floors: >= 20 declustered diploid isolates in each of arms A and C, else NOT
EVALUABLE.

### What was known at registration. Stated, not hidden.

- The atlas `panel_enrichment` null, *P* = 0.5396.
- The 42/48 saturation of allele fractions at the resistance locus.
- All 370 fluconazole MICs and all *ERG11* genotypes, from Table S1; the arm
  sizes above were counted from the manifest before writing this section.
- A follow-up CHIF-NET *C. tropicalis* paper reporting 104/104 heterozygous
  isolates without LOH against 6/7 homozygous isolates with it. A different
  species and a cohort whose reads are embargoed, but it is prior expectation
  in the direction of arm A and is disclosed for that reason.

**Not known, and this is what makes the section registrable: no LOH call at
the *ERG11* window exists for any isolate in any arm.** The outcome is wholly
unobserved. MICs are fully seen, as in v1.24, and play no part in this test.

### v1.58 amendment — three verification findings, and the design changes they force

*Plan SHA-256 immediately before this line was added:* `6368225a7f1090ec`

Registered before any CHIF-NET isolate outside the 48 was called. All three
findings below come from the **existing 130-run atlas and the published
genotype table**, never from an arm's outcome, which remains unobserved.

#### 1. The binary LOH outcome is too rare. Replaced.

At the *ERG11* window — `NC_032093.1:140000-150000`, the gene at 148,115 to
149,701, and `NC_032093.1` confirmed as **chromosome 5** from the GFF's own
`chromosome=5` attribute — the window is called in LOH in **6 of 130 atlas
runs, 4.6%**. A 4.6% baseline cannot support the registered +0.10 difference
at any *n* this cohort can supply.

**The outcome becomes continuous:** for isolate *i*,

  `d_i` = (homozygous fraction at the *ERG11* window) − (that isolate's mean
  homozygous fraction over all its assessed windows)

counting only windows with >= 10 polymorphic sites. Across 128 atlas runs the
raw window fraction has SD 0.3757; `d` has **SD 0.2914**, cutting variance to
60%. The within-isolate subtraction also removes each isolate's own LOH
burden, which is the main thing clade drives.

Recorded because it is a prior, not an outcome of this test: mean `d` over the
atlas is **+0.1054**, so the *ERG11* neighbourhood is already more homozygous
than the genome average in runs that are mostly non-carriers. The arms share
that baseline, which is why the test is a **between-arm comparison of `d`**
and never `d` against zero.

Condition 3 of v1.58 becomes **a difference in mean `d` of >= 0.15** between
arms A and C. Power at SD 0.2914: MDE 0.258 at n=20 per arm, 0.231 at n=25.

#### 2. Carriage is nearly collinear with clade. Disclosed, not fixed.

| | arm A | arm B | arm C |
|---|---:|---:|---:|
| Clade 1-R + 1-R-α + 1-R-β | **39 (81%)** | 1 | 4 |
| all other clades | 9 | 217 | 100 |

**81% of arm A is one expanded resistant lineage.** Clades holding both A and
C isolates contain only A=28 and C=23 between them, across six strata, and
Clade 1-R alone is 21 against 4.

This cannot be fully repaired in this cohort and the registration says so
rather than implying otherwise. Consequences, all fixed now:

- The **unstratified A − C contrast stays the primary** and is well powered
  (48 against 104), but it is **confounded with lineage** and is reported with
  that word attached.
- The **within-clade stratified contrast is a registered co-report, expected
  to be underpowered.** If unstratified passes and within-clade does not, the
  registered reading is **"lineage and carriage cannot be separated in this
  cohort"** — not support. That reading is fixed here, before the numbers.
- Arm B does not rescue this, since arm B is also almost absent from Clade
  1-R. Its job remains separating resistance from mere carriage, not
  separating carriage from lineage.

#### 3. The shape test is promoted to co-primary, because it is the only part
that lineage cannot easily explain

A lineage-wide difference in LOH is broad. Selection to lose a wild-type copy
at one gene is **centred on that gene** and decays over roughly the measured
100 kb tract length. So the distance profile discriminates where the level
comparison cannot.

Co-primary, with A − C in 10 kb bins to 500 kb either side of *ERG11*:
support requires the A − C gap to be **largest in the bin containing *ERG11***
and to fall to at most half its peak by 250 kb. A profile that is flat across
500 kb is a chromosome-scale or lineage difference and is registered **now**
as not support, whatever the level contrast does.

#### What does not change

Arms and their definitions, the 248 isolates called, the seed, the clonality
rule, the `chr5_cn` != 2 exclusion, the four-condition structure, and
condition 4 on A − B. Floors are unchanged for the unstratified primary; the
within-clade co-report is exempt from the 20-isolate floor because it is
registered in advance as probably underpowered and is reported as such.

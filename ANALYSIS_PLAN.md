# Pre-registered analysis plan — does loss of heterozygosity predict azole MIC?

**Status:** pre-registration. This file is committed *before* the cohort
calling finishes. The analysis report records its SHA-256 so a reader can
verify the plan was not edited after results were seen. Any departure from
this plan is listed under "Deviations", with its reason and the date.

**Version:** 1.0, 2026-12-10.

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

## Deviations

- **2026-12-10, before results.** The first draft said BH would be applied
  across the 10 series. That is not computable: each series contributes one
  baseline-endpoint pair and has no within-series p-value. BH is applied
  across the four secondary endpoints instead; the primary is reported with
  its permutation p and bootstrap CI. This was corrected before any cohort
  VCF existed.

Any further change to thresholds, exclusions or endpoints is recorded here
with its date and reason.

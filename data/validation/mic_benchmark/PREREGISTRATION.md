# RETRACTED -- this test was already registered and already run
#
# Written 2026-12-24 and retracted the same day, unrun. ANALYSIS_PLAN.md v1.18
# (the section ending "**Freeze.**", around line 1340) had already registered
# this exact hypothesis, frozen before execution with its SHA-256 recorded in
# the output, and `examples/p_no_wt_predicts_mic.py` had already run it.
#
# **The registered test returned a null.** In
# `data/validation/p_no_wt_predicts_mic.json`, cohort
# `albicans_matched_substitution`, n = 25: Freedman-Lane p = 0.419 against a
# rule requiring p < 0.05, delta-AIC +1.24 against a rule requiring < -2, and
# leave-one-isolate-out RMSE slightly WORSE with `p_no_wt` added (2.1430 ->
# 2.1447). The secondary comparison against summed allele fraction was weaker
# still, p = 0.976.
#
# v1.18 registered that null branch in advance and called it publishable:
# ploidy-awareness at this depth and panel size is not worth its complexity
# for MIC prediction, whatever its calibration virtues. That conclusion stands
# and is not reopened by this file.
#
# The Ford cohort was also already in use: ANALYSIS_PLAN.md:1341 records
# rho = 0.418 for the hard unbuffered count against log2 endpoint MIC on it.
#
# Two live registrations of one hypothesis would let whichever ran better be
# reported as the test, which is the failure this project's own method exists
# to prevent. This file is therefore retracted rather than merged, and the
# cohort table it assembled is kept only as data.
#
# **What is actually still open** is the other half of v1.18: cohort 1, the
# *C. tropicalis* 52-isolate national-survey frame, which v1.18 names as the
# PRIMARY and which never ran -- `p_no_wt_predicts_mic.json` carries only the
# albicans cohort. v1.18 says it "waits rather than substituting another
# cohort after the fact", so that is where this question continues, not here.
#
# The text below is the retracted registration, kept verbatim for the record.
#
# ---
#
# Pre-registration: does zygosity-aware annotation predict fluconazole MIC
# better than presence/absence?

Written 2026-12-24, **before any sequence data from this cohort was processed**.
No variant has been called, no zygosity computed, no genotype inspected. The
cohort table (`ford2015_isolates.json`) was assembled from the publication's
own MIC table and ENA run metadata only.

## Why this test

The library's claim is that a resistance variant's zygosity changes how it
should be read: a heterozygous mutation retains a wild-type homologue that
buffers it, so presence/absence annotation should over-call resistance on
heterozygous carriers. That claim has never been tested against measured
phenotype, by us or anyone. The literature establishes the biology
qualitatively -- homozygous ERG11 mutations carry higher MICs, LOH accompanies
acquired resistance (Ford et al. 2015) -- but no study quantifies what
presence/absence costs in prediction terms.

## Cohort

Ford et al. 2015, eLife 4:e00662 (PRJNA257929). 37 isolates with both deposited
Illumina WGS and a published E-test fluconazole MIC, from 10 patients.
MIC range 0.125-256 ug/mL. By the CLSI breakpoint for *C. albicans*
(MIC >= 4 ug/mL non-susceptible), 24 are resistant and 13 susceptible.

Serial isolates within a patient are NOT independent. Every inferential test
below is therefore either within-patient or uses patient as a grouping factor;
no test treats the 37 as independent draws.

## Hypotheses, fixed now

**H1 (primary).** Among isolates carrying at least one non-synonymous variant
in a curated azole-resistance gene, those whose variants are predominantly
homozygous have higher fluconazole MIC than those whose variants are
predominantly heterozygous.

**H0.** Zygosity carries no information about MIC beyond variant presence.

**H2 (the usable claim).** `P(no wild-type copy)` ranks isolates by MIC better
than a presence/absence indicator does.

## Primary endpoint, fixed now

Spearman correlation between `P(no wild-type copy)`, aggregated per isolate as
the maximum over that isolate's resistance-gene variants, and log2 MIC.

Compared against the same correlation for a presence/absence indicator
(1 if any non-synonymous resistance-gene variant is present, else 0).

**Pre-committed success criterion: the zygosity-aware Spearman rho exceeds the
presence/absence rho by at least 0.15, with the zygosity-aware rho's 95%
bootstrap CI (clustered by patient, 10,000 resamples) excluding zero.**

A difference below 0.15, or a CI including zero, is reported as a failure of
H2. The 0.15 margin is set now, before any data, and will not move.

## Secondary endpoints, fixed now

1. **The false-positive count.** Isolates that presence/absence calls
   resistant (variant present) but which measured susceptible (MIC < 4), and
   how many of those carry only heterozygous variants. This is the clinically
   legible number and is reported whatever H2 does.
2. **Classification.** AUC for predicting MIC >= 4, zygosity-aware versus
   presence/absence, against the published sequence-feature machine-learning
   baseline of 0.74-0.75 accuracy. Reported as a comparison, not a target.
3. **Within-patient.** For patients whose series spans the breakpoint, whether
   P(no wild-type copy) rises with MIC along the series.

## Stopping and reporting rules

- Every isolate that yields a callable genome enters the analysis. No isolate
  is dropped after its genotype is seen. The one pre-specified exclusion is
  alignment rate below 50%, which excludes nothing in the current table (the
  only such sample, strain 4380 at 9.26%, has no deposited run and no MIC).
- Coverage below 20x at a variant site makes that site's zygosity unresolved,
  counted and reported, never imputed.
- If H2 fails, it is reported as a null result in the manuscript. The
  buffering model's value would then rest on calibration and interpretability
  rather than on phenotype prediction, and the paper must say so plainly.
- The gene panel is the library's existing curated *C. albicans* panel, fixed
  before this analysis and not tuned to this cohort. No gene is added or
  removed after seeing results.
- The aggregation rule (maximum over variants) is fixed here. No alternative
  aggregation is tried after seeing the primary endpoint.

## What would falsify the library's premise

If heterozygous and homozygous carriers show indistinguishable MIC
distributions in this cohort, the buffering correction is not doing clinical
work, whatever its internal calibration. That outcome is reportable and will
be reported.

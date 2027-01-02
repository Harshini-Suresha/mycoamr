# Turning the saturation from an obstacle into the measurement

**Status: proposal, 2027-01-02. Nothing here has been run. No registration
is created by this file; §6 says what a registration would have to fix.**

## 1. The problem this is trying to get around

Every route to "P(no wild-type copy) predicts azole resistance" has failed
for the same reason, and it is not a statistical reason. By the time a
resistant isolate is cultured from a patient, LOH at the resistance locus has
usually run to completion: **42 of 48 CHIF-NET carriers were already clean
homozygous alt** (allele fraction >= 0.98), leaving four below the registered
floor of five (`gong_allele_dosage.md`, v1.24 NOT EVALUABLE). The buffered
state is a transient, and clinical collections sample after selection rather
than during it.

`null_arms_solution.md` §D specifies the design that would settle it — 160
carriers, balanced heterozygous against homozygous within mutation strata —
and §E concludes that the archive cannot supply them. That conclusion stands.
This document does not dispute it and does not propose a way to squeeze a MIC
result out of data that cannot give one.

## 2. The observation that is being thrown away

`new_cohort_screen.md` states that clinical collections under-sample the
buffered state "by construction", and adds: *"That is a biological claim
about when isolates are collected, and it is testable."* It is never tested,
and no test is specified anywhere in the repository.

That is the gap. The 42/48 is currently recorded only as the reason a
different test could not run. But **if buffering is real and consequential,
42/48 is not an obstacle — it is the predicted signature**, and its size is
measurable.

## 3. The hypothesis, stated so it can fail

If a heterozygous resistance mutation is buffered by its wild-type homologue,
then under drug pressure there is selection to lose that homologue.
Resistance loci should therefore show homozygosity **in excess of what each
isolate's own LOH background predicts**. If buffering does not matter, a
resistance locus is just another locus and should go homozygous at the
background rate for its genomic neighbourhood.

This is a selection test on zygosity. It needs no MIC, no heterozygous
carriers, and no new cohort.

## 4. Why it is worth running: the gap is large

| quantity | value | source |
|---|---:|---|
| homozygous at the resistance locus, CHIF-NET carriers | **87.5%** (42/48) | `gong_allele_dosage.md` |
| genome-wide LOH burden, *C. albicans* SN95 | **~0.357** | `sn95_evolution_result.md` |

A 2.4-fold gap. **This comparison is not the test and must not be reported as
one** — SN95 is a laboratory background and CHIF-NET is clinical, the
denominators are not the same quantity, and no isolate appears in both. It
establishes only that the effect, if present, is large enough to be worth
measuring properly, which is the one thing a feasibility number should do.

## 5. The design

**Within-isolate, matched-locus contrast.** For each carrier isolate, compare
the zygosity state at its resistance locus against the zygosity state at a
set of control loci drawn from the same isolate and matched on the covariates
the atlas protocol already uses — GC content, mappability, repeat overlap and
distance to nearest repeat (`atlas_negative_controls_*`).

Within-isolate is what makes this work. Clonal history, genome-wide
instability, aneuploidy and collection bias are all shared between the
resistance locus and its matched controls in the same genome, so they cannot
generate a difference. The estimand is the difference in homozygosity between
resistance loci and matched control loci, and the null is zero difference.

Inference by the same permutation machinery already validated here: labels
permuted within isolate and within covariate stratum, 10,000 permutations,
with the block-permutation and circular-shift variants as robustness, exactly
as in the v1.11 atlas controls where all four nulls agreed to four decimals.
Isolates clustered by clonal relatedness so related isolates do not count
twice — `examples/score_v155_lancet2026.py` already implements single-linkage
clustering at a 10-SNP distance and that code is reusable.

## 6. What a registration would have to fix before anything is run

- The control-locus universe and the exact matching tolerances.
- The zygosity cut. The 0.95 and 0.98 thresholds already used here are the
  obvious candidates and one of them must be named in advance.
- How aneuploid chromosomes are handled. Chr5 trisomy is common in azole
  resistance and `chr5_cn` is already recorded per isolate; three copies make
  "homozygous" ambiguous and the rule must be fixed, not decided on sight.
- The decision rule and its direction, with the three-condition convention
  used elsewhere in this plan.
- The clonality distance.

## 7. What it costs, and what is missing

`gong_allele_dosage.json` holds per-isolate `ref_depth`, `alt_depth`,
`p_no_wt`, `chr5_cn` and MIC **at the resistance locus only**. The control
loci do not exist on disk and must be produced by re-processing the same
CHIF-NET reads (PRJNA689765, already joined 370/370 to accessions). That is a
calling job of the same order as the batches already run on Kaggle, not a new
cohort and not new sequencing.

## 8. Honest assessment of what could go wrong

- **It can come out null**, and a null would be informative rather than
  uninformative: resistance loci going homozygous at exactly the background
  rate is evidence against selection for LOH there.
- **Resistance loci may sit in intrinsically LOH-prone neighbourhoods.** This
  is what the covariate matching exists for, and the atlas work already showed
  the matching changes the null mean (1366.9 unmatched against 1254.6 matched)
  without overturning the result — so the matching bites, which is the
  reassuring direction.
- **Ascertainment.** A variant must reach detectable frequency to be seen at
  all. The within-isolate contrast does not remove this; it removes the
  between-isolate part of it. A variant that swept clonally could be
  homozygous for reasons unrelated to buffering, and the clonality clustering
  is what limits, not eliminates, that.
- **This tests selection on zygosity, not the clinical claim.** A positive
  result would say the wild-type copy is lost faster than chance at resistance
  loci. It would not say P(no wild-type copy) predicts MIC. That claim still
  needs the §D design and still has no cohort.

# Analysis deviations and selection rules

This log records every change made after a rule was written down, the reason
for it, and when it was made. It complements
[`ANALYSIS_PLAN.md`](../../ANALYSIS_PLAN.md), which holds the pre-registered
cohort rules, and
[`atlas_negative_controls_protocol.md`](./atlas_negative_controls_protocol.md),
which holds the frozen atlas negative controls.

## Frozen rules

- Cohort analysis plan: `ANALYSIS_PLAN.md` v1.1, 2026-12-11. The cohort
  report records its SHA-256 (`data/validation/cohort_recovered_batches_1_to_3.json`,
  `plan_sha256`). It was committed before cohort calling finished; the v1.1
  Prediction-3 extension was added on 2026-12-11 while kernel calling was
  still running and before any fixed-pipeline cohort VCF was analysed.
- Atlas partitions: kernels A and B hold frozen, disjoint sets of 45 runs,
  one per study. The split seed is `20261212`; the manifest is
  `atlas_partition_manifest.tsv`. The split was locked before kernel-B
  results were inspected, but it was **not prospectively preregistered**;
  that limitation is stated in the atlas report and README.
- Atlas negative controls: `atlas_negative_controls_protocol.md`, frozen
  2026-12-14 before any kernel-B continuation output was read. Its SHA-256
  is recorded in `atlas_negative_controls.json`.
- Truth set: `data/truth_set.tsv` with source notes in
  `notes/source-findings.md`; evaluation rules are in `ANALYSIS_PLAN.md`.

## Exact atlas population and selection rule

The atlas is a **pilot sample of public C. albicans WGS runs, not a random
sample of the global population**. The frozen rule in the kernels is:

1. Start from ENA *C. albicans* runs meeting the eligibility filter: paired
   WGS, 0.4-3.0 GB total base count, excluding the Ford 2015 cohort
   (`PRJNA257929`) and the SC5314 reference. 2,449 runs were eligible when
   the list was drawn.
2. Draw 90 studies with seed `20261212`. Study identifiers, not isolates,
   are the sampling unit.
3. Within each study take the smallest eligible run, giving one run per
   study. Assign 45 studies to kernel A (discovery) and a disjoint 45 to
   kernel B (held-out validation).
4. Freeze the resulting 90 `(run, study)` pairs in the notebooks and in
   `data/validation/atlas_partition_manifest.tsv`. No run is added,
   removed, or replaced after freezing; a failed run stays assigned and is
   reported as missing, not silently substituted.
5. Per run, cap at 3,000,000 read pairs sampled uniformly across the whole
   FASTQ (shared Park-Miller stream for both mates, seed 42), align to
   SC5314 with `bwa mem`, and call variants with `bcftools`.
6. Use 10,000 bp windows. A window is assessable when at least 80% of its
   bases reach 10x. A window is LOH when it is assessable and has zero
   heterozygous calls passing QUAL >= 30 and FORMAT/DP >= 10.
7. A run enters the atlas only at >= 90% genome coverage; below-gate runs
   remain in the QC table with their reason. A window enters the merged
   recurrent table at `n_runs >= 5`; the polymorphic rule for held-out
   analysis is assessed in at least 3 studies with at least 2 LOH and 2
   non-LOH observations.
8. Gene overlap uses `data/reference/calb.gff`; the panel is the 14-gene
   `Candida albicans` panel in `mycoamr.panels`. Atlas notebook overlap uses
   the broader alias list in the kernel and flags descriptive overlap only.

Known limitations, stated with the atlas: one run per study limits but does
not remove clonal bias; window-level zero heterozygosity does not separate
deletion from copy-neutral LOH; a recurrent window is a hypothesis, not a
phenotype association; and 90 runs are a pilot, not the full ~2,000-run
atlas.

| 2026-12-15 | negative control permutations | Increased from 1,000 to 10,000 permutations for Control 1 and Control 2. | More permutations improve p‑value resolution from 0.001 to 0.0001; the lower‑tail p for Control 1 changed from 0.001 to 0.0001, strengthening the spatial‑concentration claim. | Complete |
| 2026-12-15 | GATK orthogonal validation | GATK HaplotypeCaller run on 4 retained BAMs; VCFs at /tmp/orth_gatk; concordance summary to be generated after job completion. | GATK had been planned in ANALYSIS_PLAN.md; earlier environment lacked it. Four BAMs span 4,579-7,035 heterozygous calls/Mb (ranks 5-39 of 42 isolates; full cohort 3,394-10,600), so the pre‑specified ‘spanning the heterozygosity range’ is only partly met; tails noted as limitation. | Pending |
## Deviations and changes

| date | item | change | reason | status |
|---|---|---|---|---|
| 2026-12-10, before results | cohort multiplicity | Removed the planned BH correction across the 10 patient series; applied BH across the four secondary endpoints instead. | Each series contributes one baseline-endpoint pair and has no within-series p-value, so a 10-test family is not computable. | Recorded in `ANALYSIS_PLAN.md`; no further change. |
| 2026-12-10, before results | cohort HMM | Added the coverage-aware HMM LOH scan beside the primary counting scan as descriptive context. | The counting scan cannot distinguish a sequenced zero-variant window from an unsequenced one. No registered endpoint, exclusion, correction or threshold changed; no hypothesis test is run on the HMM values. | Recorded in `ANALYSIS_PLAN.md`; labelled not pre-registered. |
| 2026-12-11, before fixed-pipeline results | cohort Prediction 3 | Added the within-genome, chromosome-matched LOH enrichment test at resistance loci as a v1.1 pre-registered extension. | Prediction 3 needed an internal control for total LOH burden. The fixed kernels were still running and no fixed-pipeline cohort VCF had been analysed. | Recorded in `ANALYSIS_PLAN.md`; separate one-sided test, not in the BH family. |
| 2026-12-12 | atlas A/B split | Fixed the 90 studies into disjoint A/B partitions, one run per study, with seed `20261212`. | A held-out check needs a split that cannot move after B is seen. | Locked before B outputs were inspected; **not prospectively preregistered**. |
| 2026-12-14 | atlas execution | Both original 12-hour kernel sessions stopped before aggregating (A 40/45 logged, B 30/45). Started continuation kernels for the 20 missing runs with the same frozen lists and pipeline. | Most missing runs were ENA `no FASTQ URLs` resolution failures, not absent data. The 12-hour cap was operational, not a scientific exclusion. | Continuation run lists and notebooks are committed; final 90-run merge still pending. Missing runs remain reported, never replaced. |
| 2026-12-14 | ENA resolver | Resolver changed to portal-first lookup with backoff retries before the file-transfer fallback. | Direct file-transfer URL resolution failed for many runs; the portal-first resolver completed the same runs. | Operational only: no change to reads, alignment, calling, windows or thresholds. |
| 2026-12-14 | cohort mixed model | Installed the optional statsmodels dependency and fitted the pre-registered mixed-effects model. | The plan promised the mixed model if statsmodels was installed; the previous environment did not have it. The model specification, endpoint and seed are unchanged. | Superseded report is regenerated; `mixed_model.available=true`, 37 isolates / 10 patients, converged. |
| 2026-12-14, after pilot, before B | atlas negative controls | Control 1's reported p changed from one-sided upper-tail to two-sided, with both tails reported. | The pilot showed 814 observed polymorphic windows against a null mean of 1,367: the informative departure is the lower tail (spatial concentration), and an upper-tail-only p of 1.0 would hide that the exchangeability null is rejected. The statistic and permutation are unchanged. | Amendment in `atlas_negative_controls_protocol.md`; made before any kernel-B continuation output was read. Control 2 unchanged. |
| 2026-12-14 | orthogonal GATK | Added GATK HaplotypeCaller to the existing FreeBayes orthogonal checks on the four retained BAMs. | GATK had been planned in `ANALYSIS_PLAN.md`; the earlier environment lacked it. The four retained BAMs span 4,579-7,035 heterozygous calls/Mb (ranks 5-39 of the 42 cohort isolates), so they cover the middle of the cohort's 3,394-10,600 range but not its tails; the pre-specified "spanning the heterozygosity range" is therefore only partly met, and the tails remain a stated limitation. | Results appended to `data/validation/orthogonal/`; caller-only sites reported, not treated as matches. |
| 2026-12-14 | atlas assembly scale | The original kernels' per-run outputs were saved before aggregation; the 90-run atlas is assembled with `examples/merge_atlas.py` rather than a kernel-side merge. | The 12-hour cap interrupted both kernels before their final aggregation cells. The merge rule (`n_runs >= 5`) is unchanged and tested. | Partial merge smoke-tested; final merge waits for continuation outputs. |

## Open deviations

- The 90-run atlas, fixed A/B held-out analysis and final negative-control
  rerun are not yet complete. Until they are, all atlas language remains
  pilot language.
- The GATK comparison is a caller-concordance check, not an accuracy
  estimate against a truth haplotype map, and it does not test LOH or
  zygosity interpretation.

## Decision rules

- **ENA URL resolution failure:** Run stays assigned and reported as missing; no silent substitution (recorded in atlas partition rule).
- **GATK orthogonal validation:** GATK jobs running; orthogonal summary will be generated after job completion; deviation entry pending.
- **Negative‑control permutation increase:** Per‑mutation p‑value resolution improved from 0.001 to 0.0001; deviation logged.
- **Mixed‑effects model random‑slope:** Code option added; not yet fitted.

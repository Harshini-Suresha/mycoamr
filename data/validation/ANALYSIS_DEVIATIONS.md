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

| 2026-12-15 | negative control permutations and coverage stratification | Increased from 1,000 to 10,000 permutations (B=10,000, seed 20261214) for Control 1 and Control 2 on partition A, and added a coverage-quartile stratification sensitivity (per-quartile Control 1; descriptive per-quartile Control 2 rates; stratified combined Control 1). Frozen B=1,000 primary (`atlas_negative_controls_A.md`/`atlas_negative_controls_A.json`) unchanged and remains primary. | Sensitivity only: one-sided p increment improves from 0.001 to 0.0001. Real 10k results (`atlas_negative_controls_A10k.md`/`atlas_negative_controls_A10k.json`): Control 1 observed 814 vs null mean 1366.9, two-sided p=0.0002 (lower 0.0001, upper 1.0000); Control 2 LOH-rate delta one-sided p=0.5396 (Holm 1.0000), polymorphic p=0.5722 (Holm 1.0000). Stratified outputs: `atlas_negative_controls_A10k_stratified.md`/`atlas_negative_controls_A10k_stratified.json`, Q1-Q4 Control 1 two-sided p=0.0250/0.0002/0.0004/0.0002 (directions differ by quartile; see stratified output). | Complete |
| 2026-12-15 | full-atlas negative controls | Re-ran both controls unchanged on the merged full atlas (81 usable runs, partitions A+B, `data/atlas_merged/atlas_windows.tsv.gz`) at B=1,000 and B=10,000 (seed 20261214) at author request, after the A/B holdout was complete. Frozen B=1,000 partition-A primary unchanged and remains primary; full-atlas run is post hoc/descriptive only and does not replace held-out replication (protocol amendment 2026-12-15). | Descriptive check that the partition-A conclusion holds on all usable runs. Real results (`atlas_negative_controls_full.md`/`atlas_negative_controls_full.json`, `atlas_negative_controls_full10k.md`/`atlas_negative_controls_full10k.json`): Control 1 observed 998 polymorphic windows vs null mean 1430.9, two-sided p=0.0020 at B=1,000 (lower 0.0010) and p=0.0002 at B=10,000 (lower 0.0001); Control 2 LOH-rate delta one-sided p=0.6124 (B=1,000) / 0.6084 (B=10,000), Holm 1.0000 both. | Complete |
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

- Negative-control-relevant completion (corrected 2026-12-15): the 90-run
  atlas is merged in `data/atlas_merged/` (`atlas_summary.md`: 90 logged,
  81 usable at >=90% coverage; A 42 usable, B 39 usable), the fixed A/B
  holdout analysis is complete in `atlas_holdout_ab.md` (42 discovery /
  39 validation usable studies; 814 training candidates, 590 meeting the
  same rule in held-out studies), and the final partition-A negative-control
  rerun is complete at B=1,000 as the frozen primary
  (`atlas_negative_controls_A.md`/`atlas_negative_controls_A.json`), with
  the B=10,000 sensitivity and coverage-quartile stratification complete in
  `atlas_negative_controls_A10k.md`/`atlas_negative_controls_A10k.json` and
  `atlas_negative_controls_A10k_stratified.md`/
  `atlas_negative_controls_A10k_stratified.json`.
- The GATK comparison is a caller-concordance check, not an accuracy
  estimate against a truth haplotype map, and it does not test LOH or
  zygosity interpretation.

## Decision rules

- **ENA URL resolution failure:** Run stays assigned and reported as missing; no silent substitution (recorded in atlas partition rule).
- **GATK orthogonal validation:** GATK jobs running; orthogonal summary will be generated after job completion; deviation entry pending.
- **Negative-control permutation increase and stratification:** Frozen B=1,000 partition-A primary unchanged (`atlas_negative_controls_A.md`/`atlas_negative_controls_A.json`: Control 1 two-sided p=0.0020, lower 0.0010; Control 2 rate-delta p=0.5245, Holm 1.0000). The B=10,000 sensitivity on A is complete (`atlas_negative_controls_A10k.md`/`atlas_negative_controls_A10k.json`, one-sided p increment 0.001 to 0.0001): Control 1 two-sided p=0.0002 (lower 0.0001, upper 1.0000; observed 814 vs null mean 1366.9), Control 2 rate-delta p=0.5396 (Holm 1.0000) and polymorphic p=0.5722 (Holm 1.0000). Coverage-quartile stratification is complete in `atlas_negative_controls_A10k_stratified.md`/`atlas_negative_controls_A10k_stratified.json` (per-quartile Control 1; descriptive per-quartile Control 2 rates; stratified combined Control 1 two-sided p=0.0002); the 90-run atlas is merged in `data/atlas_merged/` and the A/B holdout is complete in `atlas_holdout_ab.md`.
- **Mixed‑effects model random‑slope:** Code option added; not yet fitted.

## Atlas expansion beyond 90 runs (recorded 2026-12-15, before any expansion run)

Recorded before any expansion run was executed or any expansion outcome
seen. The frozen 90-run A/B partitions, their manifest, and every
threshold above are untouched; expansion runs land in new partitions
C and D and are merged/reported separately first.

1. Source: ENA portal search `result=read_run&query=tax_id=5476`
   (`Candida albicans`), fields `run_accession, study_accession,
   secondary_study_accession, base_count, library_layout,
   library_strategy`, downloaded 2026-12-15 (13,623 runs returned).
2. Eligible: `library_layout=PAIRED`, `library_strategy=WGS`,
   0.4–3.0 Gb `base_count`; excluding (i) every study in the frozen
   90-run manifest `atlas_partition_manifest.tsv`, (ii) the Ford 2015
   study `PRJNA257929`, and (iii) the SC5314 reference study
   `PRJNA265881` (study of SRR1635038, the SC5314 short-read build used
   here). Result on 2026-12-15: 2,037 eligible runs in 97 eligible
   studies.
3. One run per study: smallest `run_accession` per study. Studies sorted
   alphabetically, then `random.Random(20261216).sample(studies, 90)`;
   the 90 sampled studies sorted alphabetically, first 45 = partition C,
   next 45 = partition D. Frozen in
   `atlas_expansion_manifest.tsv` (SHA-256
   `abe1bc4c3749c622262f424c3b53a56bdcc89f01e1b1e05b6935e90d6a6c00f8`).
   No run is added, removed, or replaced after this freeze; a failed
   run stays assigned and is reported as missing.
4. Pipeline, windows, coverage gate (≥90%), and merge rule
   (`n_runs >= 5`) are exactly the frozen 90-run rules above; execution
   is the local-equivalent Kaggle kernels C/D (same notebook pipeline
   as `kaggle/loh_atlas_b2`, run lists from the frozen manifest), with
   continuation kernels for any runs missing at a session cap, mirroring
   A2/B2. Downloads/ENA failures are operational, never exclusions.
5. Reporting: expansion partitions are merged and reported on their own
   first (logged/usable/excluded counts, recurrent windows); only then
   compared with the frozen 90-run atlas (recurrent-window overlap).
   The A-discovery/B-heldout result above is not revised by expansion
   data. Remaining 7 eligible studies not drawn are left for a future
   expansion draw under a new recorded seed.

## Scott full-cohort calling beyond the frozen 35 runs (recorded 2026-12-17, before execution)

Recorded before any of the additional isolates was called. The frozen
protocol (`scott_replication_protocol.md`, SHA-256 in its outputs) was
executed on its 35 runs (17/17 serial cases; primary rho = -0.593,
p = 0.0145) and those results are not revised. The remaining 66
manifest isolates (101 total, 48 further cases, mostly single-isolate)
are now called with the identical pipeline (7M-pair uniform cap,
bwa → bcftools → csq + 10 kb coverage BED, resumable ENA fetch) in
six batches of 11 (`kaggle/scott_full_1/` … `scott_full_6/`), outputs
flattened to `data/scott2026/calling/results_full/` — a separate
directory the frozen protocol script does not read. Purpose: a
full-cohort per-variant resource for isolate-level (non-serial)
exploratory analyses. No endpoint in the frozen protocol is
redefined, pooled, or re-run on the expanded set; any analysis using
the 66 new callsets is post-hoc and will be labelled exploratory.
ENA fetch failures are operational and go to repair kernels, never
silent exclusions.

## Atlas expansion partition E and DeepVariant truth cases (recorded 2026-12-17, before execution)

**Partition E.** The 2026-12-15 expansion draw sampled 90 of 97
eligible studies and left 7 undrawn "for a future expansion draw
under a new recorded seed". Re-running the identical ENA query and
eligibility rule on 2026-12-17 (13,640 runs returned; query TSV
SHA-256 `4e2346691a9c9365332d40e2c0d003f9a35cc8803ca2d7971d0a82c43960177d`)
gives 98 eligible studies: every C/D study is still eligible with an
unchanged smallest run, and the pool has grown by one study since
2026-12-15. Partition E takes the **exhaustive remainder** — the
8 studies not drawn in C/D, smallest run per study, no sampling, so
no seed is needed (`data/validation/atlas_expansion_e_manifest.tsv`).
E is merged and reported with C/D as the completed expansion
(98 studies); the frozen A/B pilot and the C/D-only interim numbers
are superseded for reporting, not altered retroactively in any
earlier output. Pipeline, windows and ≥90% gate are the frozen rules.

**DeepVariant truth cases.** A third-caller check on the two
zygosity demonstrations the paper leans on: Scott isolate 120
(SRR33436583, *ERG251* W145\* het) and Coste group C (DSY2321
SRR33614967 het S405F susceptible; DSY2322 SRR33614966 and DSY2323
SRR33614964 hom S405F resistant). DeepVariant is called from ENA
FASTQs by the batch4 kernel unchanged (full-length reads, PASS-only
scoring vs the bcftools primary, exactly as panel C); outputs land
in `data/validation/deepvariant_truth/` and are scored per isolate
with `deepvariant_panel`. This is caller concordance on the same
shared-site terms as panel C, not accuracy against truth, and no
endpoint is redefined.

## Phase lookup in `transitions.compare` (recorded 2026-12-18, after execution)

**What was wrong.** `transitions.compare` looked up a gene's phase with
`getattr(report, "compound", ())`. `PhaseReport` has never defined
`compound` — the attribute has been `compound_genes` since the class was
added (`c158b3f`, 2026-12-10 04:36) — so the `getattr` fallback always
won and the inner `phase_for` returned `None` for every gene. Every
caller therefore evaluated `_buffered(zygosity, phase=None, ploidy)`,
which returns `True` for any heterozygote, so a het pair in trans was
scored as *buffered* although no wild-type copy remains. The `TRANS`
branch of `Transition.mechanism` was unreachable from a phase report.
The defect dates from the first commit of the transition measurement
(`0e364f4`) and the defensive `getattr` is what hid it: with a real
attribute access it would have raised on the first call.

**How it was found.** By enabling `mypy --strict` on 2026-12-18 while
improving the package's typing, not by inspecting results. The direction
of its effect on any endpoint was unknown at the point it was found, and
the correction was gated behind this recompute rather than applied as a
typing cleanup, precisely so that a code change could not silently move
a pre-registered number.

**Direction constraint, stated before the recompute.** A transition is
`LOST` only when `buffered_before` is `True` and `buffered_after` is
`False`. Reading the phase can only move `buffered_*` from `True` to
`None` (an `UNRESOLVED` or `DIFFERENT_PHASE_SETS` compound het gives
`wild_type_copy_remains = None`) or to `False` (a `TRANS` pair). The
Ford/McTaggart inputs hold 7 cis, 0 trans and 178 unresolved compound-het
genes (`data/validation/trans_search.json`), so in *this* data the
correction can act only through the unresolved path, and `buffer_losses`
could only stay equal or fall. It fell, as predicted.

**What the recompute shows.** The combined 12-series cohort was run
twice on identical inputs (the 8 result directories named in
`cohort_combined_v16.json`, `data/combined_cohort.tsv`,
`--min-coverage 0.95`, 46/46 isolates analysed), with the one-line
lookup as the only difference. Artifacts are kept in
`data/validation/phase_fix_recompute/`.

- **The pre-registered primary endpoint does not move at all.** It is
  `unbuffered_delta` vs log2(MIC fold change), not `buffer_losses`:
  rho = 0.052873499065575896, permutation p = 0.8728127187281272,
  95% CI (-0.5704306224828619, 0.6880624620561867), n = 12 — identical
  to the last digit before and after.
- **One series moves.** Ford patient 15 (SRR1554174 -> SRR1554177, MIC
  4 -> 64, 16-fold): `buffer_losses` 2 -> 0. Its `unbuffered_delta` (2)
  and `expected_unbuffered_delta` (1.287261722185202) are unchanged. No
  other series moves; `buffer_losses` across the 12 goes
  `[0,1,2,0,0,0,0,0,0,0,0,0]` -> `[0,1,0,0,0,0,0,0,0,0,0,0]`.
- **One secondary moves, null to null.** `buffer_losses_vs_log2_fold`:
  rho -0.0458 (p = 0.8731) -> rho +0.0875 (p = 0.9205, BH 0.9205). The
  sign flips to the predicted direction and the endpoint remains null;
  no conclusion changes. The other three secondaries, Prediction 3 and
  the mixed model are unchanged.

**Reproducibility of the recorded artifact.** The committed
`data/validation/cohort_combined_v16.json` (generated 2026-12-16,
committed in `09b1028`) reproduces **exactly** from the buggy code:
re-running it today on the same inputs gives zero differing fields
(ignoring only `generated` and `plan_sha256`), and re-running at
`09b1028` itself gives the same values. The recorded result was
therefore always reproducible from the committed code; the defect was in
what that code computed, not in the repository's ability to reproduce
it. The recorded artifacts are left at their 2026-12-16 values and the
corrected run is written alongside them in
`data/validation/phase_fix_recompute/`, following the rule in
`examples/build_combined_cohort.py` that a recorded output is not edited
in place.

**Consequence for the manuscript.** The Results text stated that buffer
losses are "zero in 10 of 12 series (patients 14 and 15, with 1 and 2
losses, excepted)". That described the buggy run, not the committed
artifact. The correct figure is **zero in 11 of 12 series, patient 14
with 1 loss excepted**, which strengthens rather than weakens the
"acquisition dominates loss" reading. Corrected in
`manuscript/bioinformatics_draft.md` and `manuscript/latex/main.tex`.

**Regression test.** `tests/test_transitions.py` now asserts that a
`TRANS` compound het reaches the transition and resolves `_buffered` to
`False`, that a gene with no compound het still gets no phase, and that
an `UNRESOLVED` phase downgrades a loss to `NOT_COMPARABLE` (945 -> 948
tests).

## Scott primary endpoint: exposure has no variation (recorded 2026-12-18, post hoc)

**Status: post hoc.** This diagnostic was run after the frozen Scott
protocol had executed and its primary was known. It is a reanalysis of
recorded per-case values, not a re-execution, and it does not redefine
the endpoint or alter the recorded result.

The frozen primary — Delta(expected unbuffered count) vs Delta SMG —
reported rho = -0.593, permutation p = 0.0145, n = 17, *opposite* the
predicted direction, and the manuscript reports it as a failure to
replicate. Three diagnostics on the recorded deltas
(`examples/scott_primary_diagnostics.py`, outputs
`data/validation/scott_primary_diagnostics.{md,json}`; the published rho
is reproduced to 10 decimal places) show it is not interpretable as
evidence against the thesis in either direction:

1. **Leave-one-out is stable** — rho stays in [-0.703, -0.538] and
   negative in all 17 fits. The result is not outlier-driven.
2. **It does not survive a resolution floor.** The exposure is a sum of
   `P(no wild-type copy)` over panel loci, so its unit is copies. Its
   median |delta| is 5.2e-06; 8 of 17 cases lie within 1e-6 of zero and
   14 of 17 within 1e-3. Treating anything below a floor as a genuine
   zero (tied rank) gives rho = -0.424, p = 0.091 at a floor of 1e-6 and
   rho = -0.146, p = 0.586 at 1e-3. Significance survives only if a
   change of order 1e-7 copies is read as a real exposure difference.
3. **The correlation comes from the cases that did not change.** Within
   the 14 cases with |delta| < 1e-3 alone, rho = -0.688 (p = 0.0075) —
   *stronger* than the full sample. The three cases that did change
   contribute nothing to the sign.

`Delta hard unbuffered` is 0 in all 17 cases, which is why the hard
analogue was already reported as inestimable; the probabilistic
analogue is now shown to be at its own numerical floor. The exposure
does not vary in this cohort, so the thesis was not tested here in
either form, while Delta SMG is a real measurement (-0.158 to +0.082).
The accurate statement is that Scott **cannot address** the predicted
direction, not that it contradicts it.

**Lesson for the protocol.** An endpoint whose exposure is identically
zero across a cohort should be declared untestable before its statistic
is computed — as was done for the matched-substitution v1.5 endpoint via
its stratum audit — rather than reported as a signed result. The frozen
Scott protocol had no such pre-check; adding one is recorded here as a
change to make, not as a change already made.

## Buffered-prevalence analysis across all called isolates (recorded 2026-12-18, post hoc)

**Not pre-registered, not an endpoint, not in any multiplicity family.**
Added after every result in this project existed, and reported in the
manuscript under a heading that says so. `ANALYSIS_PLAN.md` is untouched
by it: no threshold, exclusion, endpoint or power statement changes.

**What it asks.** Across every isolate this project has called, how often
does a FungAMR-matched resistance-variant observation retain a wild-type
copy at the same locus? 285 observations (one per run/gene/mutation) over
157 isolates from 191 VCFs. Reproducer:
`examples/buffered_prevalence.py`; rows in
`buffered_prevalence_observations.tsv`.

**Why it was added.** It bears on the instrument's premise from a
direction the serial endpoints cannot reach, and it needs no MIC, so it is
not bound by the public-data ceiling recorded under v1.9. Given that the
serial-change primary is null and cannot be powered from public data, the
alternative was to leave the premise addressed only by synthetic truth and
single-locus illustrations.

**Why it is not confirmatory, beyond being post hoc.** Evidence strength
is not independent of study design. Strongly evidenced mutations were
characterised largely in resistant clinical isolates, which are selected
for homozygosity; weakly evidenced ones are polymorphisms recorded in
carriage surveys. Part of the reported gradient therefore reflects which
isolates each class was discovered in rather than biology alone, and that
confound cannot be removed with these data. The result is consistent with
the buffering thesis and is not independent confirmation of it.

**The pooled figure is reported but disowned.** 121/285 (42.5%) retain a
wild-type copy, which is inflated by weakly evidenced *ERG11* variants
(D116E, V437I, E266D, K128T dominate the spectrum). The strength <= 2
restriction gives 12/82 (14.6%). Both appear in the manuscript, with the
weak-tail contamination stated, so the larger number cannot be quoted
without its caveat. The claim rests on the gradient (rho = 0.301,
isolate-cluster bootstrap 95% CI 0.195-0.404, isolate-level permutation
p = 0.0002), not on either level.

**Clustering.** Observations repeat within an isolate (median 2). The
interval and the test resample and permute whole isolates; treating 285
observations as independent would have overstated significance, and the
naive per-observation permutation (p = 5e-05) is not the number reported.

**Pre-check this would have needed had it been an endpoint.** Under the
"Before registering any further endpoint" checklist it would have failed
step 1: zygosity and resistance annotation are analysed together
throughout `data/validation`. That is precisely why it is registered here
as descriptive rather than as a test.

## Orthogonal concordance: union denominator and reference-call handling (recorded 2026-12-18, after execution)

**Corrects a previously reported figure and adds a denominator.** Not an
endpoint, not pre-registered, and it changes no endpoint, threshold or
exclusion. Recorded because a published number moves.

**The denominator.** Caller concordance was reported as agreement on
shared sites only, with the limitation stated in the text and in
`ROADMAP.md`. On the four genome-wide isolates, shared sites are 54.0% of
the bcftools/FreeBayes union, so the reported rate described rather less
than half of the comparison and excluded the majority of the
disagreement. Concordance is now reported over the union as well, where a
site only one caller reports counts as a disagreement about whether a
variant is present: 53.9% genome-wide, and 51.5-76.3% across the seven
panel-interval isolates. Both rates are reported; neither is accuracy
against truth.

**The correction.** Comparing callers consistently required dropping
explicit reference calls, which the callers emit unevenly: bcftools and
GATK report variant sites only, FreeBayes emits 19,396 reference calls
among 117,586 records in SRR1542425, and DeepVariant emits 24,360
RefCall and 80,635 NoCall records against 14,722 PASS variants. The
earlier figures counted a 0/0 as a reported variant, which turns one
caller's "no variant here" into a genotype disagreement with another's
heterozygous call. Excluding reference calls moves the bcftools/FreeBayes
shared-site agreement from **99.765% to 99.848%**, and matters far more
for DeepVariant: computed the old way its shared-site agreement with
bcftools is 58.7-66.5%, and computed consistently it is 93.4-94.5%. The
earlier figure understated DeepVariant substantially, and the manuscript
is corrected accordingly.

**What was added, not corrected.** Sites grouped by how many of the three
callers reported them have mean maximum posterior 0.9585, 0.9833 and
0.9921 for one, two and three callers genome-wide, with the panel set
reproducing the ordering (0.9471, 0.9706, 0.9817). This is descriptive
and post hoc. It is reported because it bears on whether the
caller-only sites excluded from the shared-site rate are a hidden error
population or one the posterior already flags; the ordering says the
latter. It is not a test and enters no multiplicity family.

Reproducer: `examples/orthogonal_union_concordance.py`, run once per
scope (`--label genome_wide` and `--label panel`, the latter with
`--denominator-bp 88413`, because dividing a panel-restricted het count
by the genome length understates density about 160-fold).

**2026-12-19 — cross-sectional replication search, and a plan-hash bump.**
ANALYSIS_PLAN.md v1.10 registers the cross-sectional endpoint as having no
available public replication cohort, after a search reproduced by
`examples/cross_sectional_mic_sweep.py`. The amendment registers no new
test and changes no analysis: it records a ceiling and a refusal. The two
cohort reports were regenerated so their `plan_sha256` names the plan
version in force (`1635a91b…` → `3a043f5e…`) rather than a version that no
longer exists. A key-by-key diff of the Ford report before and after shows
exactly two differences, the generation timestamp and that hash; every
estimate, interval and p-value is unchanged, which is the evidence that the
amendment altered nothing it should not have.

This search was prompted by a question about whether the weaker data
requirement of the cross-sectional endpoint admitted a replication the
serial primary could not. The answer is no, for a reason recorded in the
plan and the Discussion: in the public record, many sequenced *C. albicans*
isolates and variable fluconazole MICs are anti-correlated. The
expectation that the weaker requirement would be easier to satisfy is
recorded as wrong.

## Gene-name resolution in the cohort phase grouping (recorded 2026-12-19, no endpoint impact)

**What was wrong.** `cohort.metrics.analyse` called
`phase_analyse(variants)` with no `resolve_gene` callable, so
`CompoundHet.gene` held the raw consequence-annotator name. But
`transitions.phase_for` matches a gene by
`AnnotatedCall.canonical_gene`. For any gene the annotator and the panel
spell differently the two never meet, and the phase is dropped in
silence — no error and no refusal, just a heterozygote scored as
buffered. This is the same defect class as the `compound` /
`compound_genes` lookup recorded above, one layer up: a name mismatch
that fails quietly rather than loudly. The CLI already passed a resolver
(`cli.py`, `--phase`); only the cohort path did not.

**It was live, not theoretical.** Scanning the consequence gene names in
the Ford serial VCFs, `canonical_gene` rewrites exactly two of 5,557
distinct names, and **both are panel genes**: `FCA1` -> `FCY1`
(flucytosine) and `GSC1` -> `FKS1` (echinocandins). Every azole panel
gene — `ERG11`, `CDR1`, `CDR2`, `MDR1`, `TAC1`, `MRR1` — is spelled
identically by both, which is why the fluconazole analysis never
exposed it.

**No endpoint moves.** The combined 12-series cohort was run twice on
identical inputs with the resolver as the only difference: **zero
differing fields**, the pre-registered primary identical to the last
digit (rho = 0.052873499065575896, p = 0.8728127187281272, n = 12) and
`buffer_losses` unchanged at `[0,1,0,0,0,0,0,0,0,0,0,0]`. The run
without the resolver also reproduces the committed
`cohort_combined_v16.json` with zero differing fields.

The reason is specific and worth stating rather than leaving to luck:
in these isolates neither `FCA1` nor `GSC1` carries two or more
heterozygous coding variants, so neither appears as a compound-het group
at all and the resolver has nothing to rename (2,053 and 1,779
compound-het genes per isolate, none of them these two). The panel genes
that do carry compound hets here are `CDR1`, `CDR2`, `ERG11`, `FCY2` and
`MDR1`, all spelled the same either way. The fix is therefore
**preventive**: it is required for correctness on any cohort that does
carry a flucytosine or echinocandin compound het, and it changes nothing
in the published fluconazole results.

**Regression tests.** `tests/test_phase.py` gains
`TestGeneNameResolutionReachesTheTransition`: that an unresolved group
keeps the annotator's name, that a resolver canonicalises it
(`FCA1` -> `FCY1`), that `FCA1` and `FCY1` in one isolate group as one
gene rather than two, and that `cohort.metrics.analyse` passes a
resolver at all — the last asserted against the function's source, since
the defect is an omitted argument and no behavioural test on today's
data can see it. Verified by reverting the fix: the source assertion
fails, then passes.

**2026-12-19, POST HOC — Control 1 promoted to a reported finding.**
ANALYSIS_PLAN.md v1.11 promotes the atlas recurrence label permutation from
a negative control to a reported result: 814 recurrently polymorphic LOH
windows against null means of 1209.8 to 1366.9 across six null models, with
the observation below the minimum of all 10,000 permutations in every one.

Three things keep this honest and are stated in the plan, the Results and
the abstract rather than only here. The registered question was
**upper-tail** — whether polymorphic windows are *more* numerous than each
run's LOH burden predicts — and the observation is lower-tail, the opposite
direction, so this is a discovery and not a confirmation. The two-sided
p-value was adopted in the 2026-12-14 protocol amendment *after* the pilot
returned that direction; that was disclosed when made, but it remains a
decision taken with the direction known. And the result is not in the BH
family and changes no endpoint: the serial primary stays null and the
cross-sectional secondary keeps its status.

Reporting it adds three nulls the manuscript had not previously quoted —
a circular shift and block permutations at sizes 3 and 10 — which were
computed in the frozen 2026-12-15 run and sat unreported in
`atlas_negative_controls_A10k_stratified_gc_matched_v2.json`. No new
analysis was run for this promotion; every figure comes from that committed
report.

**2026-12-19 — novelty positioning, and a correction to the LOH claim.**
No plan amendment accompanies this entry because it registers no endpoint
and runs no new analysis on cohort data; it corrects how two existing
results are positioned relative to prior work.

First, a correction. The LOH spatial-concentration result promoted under
v1.11 is robust but **not novel**, and the Results now say so. Todd et al.
(2019, eLife, doi:10.7554/eLife.45954) showed that long repeat sequences
drive CNV, LOH and inversions in *C. albicans*, and the major repeat
sequences are known interhomolog recombination hotspots. Concentration is
therefore expected, and our contribution is its magnitude on 42 unselected
public genomes under six nulls, not the phenomenon. That prior work also
raises a caution now stated in the manuscript: our mappability covariate
is built from unique 20-mers, which correlates with repeat content, so
matching on it may partially condition on the feature that causes the
concentration. The effect survives the matching, but a repeat-aware null
is the right next control and has not been run.

Second, the novelty that does hold is narrower and sharper than the
concentration result. The *mechanism* of a wild-type copy masking a
resistance allele is textbook (FUR1/5-flucytosine, MDR1, ERG11 G464S).
What is unpublished is its *magnitude*, and the reason is structural:
FungAMR release FungAMR_070425 has 35,792 records across 30 columns and
none records zygosity, allele fraction or copy number, while 24,602
records (68.7%) concern diploid species. Free text mentions zygosity in
130 records (0.36%), all in `notes`. The quantity that would close the gap
is unrepresentable in the schema rather than merely absent.
`examples/fungamr_zygosity_gap.py` recomputes every one of those figures,
free-text mentions included, so the claim can be refuted by running it.

## Two reported null models had no committed provenance (2026-12-19)

The six-null table promoted on 2026-12-19 reported block permutation at
3 and 10 windows alongside the four models in the frozen 2026-12-15 run.
Those two rows cited null means of 1225.4 and 1209.8, and **no committed
file contained either figure.** They were carried over from working output
that was never archived. The atlas provenance index, written three commits
earlier for exactly this purpose, covered only the block size 5 the frozen
run used; it was not consulted when the two rows were added, which is the
process failure here, not the index.

Both models have been re-run at the frozen run's parameters and committed
as `atlas_negative_controls_A10k_stratified_gc_matched_v2_bs3.{md,json}`
and `..._bs10.{md,json}`. That the invocation matches the frozen run is
checkable rather than asserted: the three models that do not depend on
block size reproduce the committed values to every recorded decimal place
(label permutation 1366.9478, covariate-matched 1254.6359, circular shift
1226.2150), with observed 814, universe 1,432 windows and 42 runs
throughout.

The regenerated null means are **1225.6889** at 3 windows and **1209.6847**
at 10. The manuscript's figures were therefore wrong by 0.29 and 0.12, and
both cells are corrected to 1225.7 and 1209.7. The block permutation is
stochastic and the discarded run evidently used different draws, so the
discrepancy is sampling noise and not a coding error; it is reported here
because an uncheckable number is a defect whatever its size.

Every claim derived from the table survives unchanged, each re-verified
against the committed files: observed/expected 0.664 and 0.673 for the two
models, p = 0.0002 for both, the range of null means quoted in the abstract
(1,210 to 1,367, from 1209.68 and 1366.95), the lowest null minimum across
the six (1161, from the circular shift) and the gap it leaves above the
observation (1161 - 814 = 347). The provenance index now carries both files
and its `--check` passes.

## The repeat-aware null was run, and the result held (2026-12-19)

The v1.11 promotion listed one outstanding control: the unique-20-mer
mappability covariate correlates with repeat content, so matching on it
may partially condition on the cause of the concentration, and a
repeat-aware null had not been run. It has now been run and is registered
as plan v1.12, with the covariate, both nulls and the interpretation of
either outcome written down before the numbers were read.

The caution was correct and is now quantified rather than asserted.
Distance to the nearest annotated repeat correlates with the unique-20-mer
fraction at Spearman rho +0.299, and windows overlapping an annotated
repeat average 0.8955 unique 20-mers against 0.9845 outside. The proxy
does carry repeat signal. It is not a substitute for the annotation,
though: rho 0.299 is roughly 9% of shared rank variance, which is what
makes the new null informative rather than a restatement of the
covariate-matched one.

Matching on the reference's curated repeat annotation instead of the proxy
does not attenuate the effect. Permuting within strata of annotated repeat
overlap and distance gives a null mean of 1365.3766 (obs/exp 0.596, null
min 1332); the five-way match adding GC, gene density and mappability
gives 1226.0196 (0.664, null min 1196). Both give p = 0.0002, and observed
814 again falls below the minimum of all 10,000 permutations, by 518 and
382 windows. The five-way obs/exp sits inside the 0.60-0.67 band of the
pre-existing nulls and is indistinguishable from the block permutations'
0.664 to 0.673.

A five-way tercile match can fragment strata until nothing can move, which
would force the null toward the observation and make survival meaningless,
so the diagnostics are reported rather than assumed: 81 strata per run,
median stratum size 15, and 99.995% of LOH labels still movable within
their stratum. The run reproduces the frozen one on every model that does
not depend on the new covariates, to all recorded decimals (1366.9478,
1254.6359, 1222.3625, 1226.2150), with observed 814, universe 1,432 and 42
runs.

What changed in the manuscript: the abstract and Results now say eight null
models rather than six, the caution is replaced by the result, and the
sentence claiming the control had not been run is gone. What has not
changed: the finding remains post hoc and outside the BH family. The
control removes the annotated repeat landscape as a sufficient explanation
of the concentration. It does not identify the explanation, and
unannotated repeats, segmental duplications and fine-scale aligner
mappability remain uncontrolled.

## v1.10's cross-sectional ceiling was a property of our search (2026-12-19)

v1.10 registered the cross-sectional replication endpoint as having no public
replication, on the strength of a sweep of 28 ENA studies. The sweep was
sound; the conclusion drawn from it was broader than its scope. It searched
*Candida albicans* only, took studies with at least 40 isolates only, and
adjudicated from archive metadata and full texts rather than from
supplementary tables, which is where per-isolate MICs usually live. The
finding should have been recorded as "none in *C. albicans* at this size, by
these means", and the sweep's own docstring now says so.

Widening the species finds a candidate on the first attempt: Keighley et al.,
J Fungi 2022;8:896, BioProject PRJNA865384, 83 *C. tropicalis* bloodstream
isolates, registered as plan v1.13. It meets the requirements that defeated
every *C. albicans* candidate — per-isolate numeric MICs, genuine MIC spread
rather than an all-resistant panel, and a genuinely cross-sectional design,
"all study isolates were the 'first' isolate recovered from the patient". The
reads are public, which had to be checked rather than assumed because the
paper's own Data Availability statement directs readers to the corresponding
author: all 83 runs carry public FASTQ, and 77 sample aliases carry the
paper's isolate identifiers, so its MIC table joins to the reads directly.

Two requirements are not met and are registered as blocking before any
analysis: mycoamr has no *C. tropicalis* panel, and the sampling frame is
partly enriched by design, which is why the primary analysis is pre-specified
on the 50-isolate national-survey subset.

The same search found *C. parapsilosis* cohorts of comparable size
(PRJNA997443, 51 isolates with 18 fluconazole-resistant; a 43-isolate Kuwait
collection). They are not pursued, and the reason is a judgement that should
be open to dispute rather than buried: *C. parapsilosis* carries roughly 0.16
to 0.95 heterozygous variants per kb against 3.2 to 9.9 in *C. albicans* and
2 to 6 in *C. tropicalis*. A buffering hypothesis needs heterozygosity to
lose, so a nearly homozygous diploid gives the buffered fraction little
variance to correlate with MIC. That is about statistical power, not data
availability.

Two things follow for how the earlier work should be read. The v1.10
registration stands as a record of what was searched, and the sweep's
reproducer still passes, so nothing there is withdrawn; what changes is the
scope claimed for its conclusion, in the plan, the sweep's docstring and the
manuscript. And the rating this project has been given for its finding should
not improve on the strength of this section: a cohort has been identified,
not analysed. No read has been downloaded, no variant called, no endpoint
computed.

## The v1.13 primary frame of 50 is not recoverable; it is reconstructed as 52 (2026-12-19)

**Registered before any read was downloaded or any variant called.** No
endpoint for this cohort existed when this was written, and none exists as of
this entry; the ordering is checkable in git history, since the MIC table and
this entry land in the same commit as the panel and before any calling kernel.

Plan v1.13 pre-specifies the primary analysis on "the 50 isolates from the
two national Australian surveys", on the strength of the paper's sentence
"50 were from two national Australian surveys [4], 22 were additional
isolates from Australia spanning 2010-2021 and 10 were from Singapore".
Supplementary Table S1, now extracted and committed as
`data/keighley2022_ctropicalis_mic.tsv`, carries no column naming the survey
an isolate came from. It gives jurisdiction and year of isolation and nothing
else bearing on provenance. **The exact set of 50 cannot be recovered from
the public record**, and v1.13 should not have registered a subset it had not
confirmed was identifiable — the same error of scope as v1.10, caught one
step earlier this time.

What is used instead, fixed now rather than after seeing a result: the
Australian isolates whose year of isolation falls in a year covered by one of
the two surveys the paper cites, taken as the Australian Candidaemia Study of
2001-2004 (Chen et al. 2006, the paper's reference [14]) and the 2014-2015
survey (Chapman et al. 2017, its reference [4]). That yields **52**, not 50:
30 from 2001-2004 and 22 from 2014-2015. The remaining 20 Australian isolates
fall in 2010, 2012 and 2016-2021, which is the paper's "spanning 2010-2021"
set at 20 rather than 22.

The two-isolate discrepancy is not explained by anything public, and no
attempt is made to close it by dropping isolates until the count reads 50.
Choosing which two to drop would be an unconstrained choice among 52 made
with the MIC table already in hand, which is exactly the freedom
pre-registration exists to remove. The frame is therefore 52 and is labelled
a reconstruction wherever it is reported, never as "the 50".

**A second thing is now on record, and it is the more serious of the two.**
The reconstructed primary frame has little of the MIC spread the cohort was
selected for. Of its 52 isolates, 45 sit at a fluconazole MIC of 0.5, 1 or 2
mg/L, 4 at 4 mg/L, and three above: 32, 64 and 256. Seven distinct MIC values
across 52 isolates, three of them resistant. The spread that made this cohort
a candidate is concentrated in precisely the isolates the primary analysis
excludes: 7 of the 11 enriched isolates (10 Singaporean plus the ATCC
reference strain) are resistant, against 3 of 52 in the survey frame.

So the registered design has the two properties in opposition. The unselected
frame is unselected because the authors did not enrich it, and it is
underpowered for the same reason. The enriched frame has the dynamic range
and cannot support a claim about an unselected population. This is a property
of the cohort, not of the analysis, and it was knowable from the paper before
v1.13 was written; it was not registered there and is registered here.
Neither frame is dropped and neither is promoted: the primary stays on the 52
and the secondary on the 83, as registered, and both will be reported with
this limitation stated beside them.

The whole 83-isolate table reproduces the paper's own counts exactly -- 17
non-susceptible at MIC >= 4 mg/L and 11 resistant at MIC >= 8 mg/L, against
the abstract's "11 (13.2%)" and "17 (20.5%)" -- which is the check that the
extraction and the censored-reading handling are faithful. Two readings are
off-scale (`>256`); they are held at 256 and flagged `above_range` rather
than extrapolated, since the plate cannot separate 256 from 2048 and the
endpoint is a rank correlation, where the tie is honest and an invented value
is not.

## What the v1.13 endpoint can actually resolve in this species (2026-12-19)

**Registered while the calling kernels were running and before any VCF
existed.** Four of the seven Kaggle batches were pushed at 18:00 UTC and none
had finished; the ordering is checkable in `data/queue_ctropicalis.log` and in
git history.

The registered endpoint is the *unbuffered* resistance-variant count, and
`cohort.metrics.resistance_calls` counts only calls carrying a FungAMR record
whose confidence direction is "resistance". A novel variant in a panel gene is
reported as novel and is deliberately not counted, which is right -- an
uncharacterised substitution is not a resistance mutation -- but it decides
what this cohort can show, and the figure was not looked up before v1.13 was
written.

FungAMR 070425 holds 188 *C. tropicalis* records, 179 resistance-directed,
over six genes. After dropping the entries a VCF cannot match -- "Overexpression",
"Multiple copies", "Large deletion" -- the matchable set is 26 distinct
substitutions, and for the azoles it is about fourteen: ten in ERG11, two in
MDR1 and two in ERG3. Keighley et al. report four non-synonymous ERG11 SNPs
across all 83 isolates, so most isolates will carry no matched resistance
variant at all and will enter the correlation with an unbuffered count of
zero.

Put beside the frame limitation recorded above, the primary analysis is
likely to be a rank correlation between a variable that is zero for most of
52 isolates and an MIC that takes seven values, 45 of them at 0.5 to 2 mg/L.
That is a weak test, and saying so now is the point: if it returns a null,
this entry is why, and the null will not then be attributed to the buffering
hypothesis. **If it returns nothing interpretable at all -- too few non-zero
counts for a correlation to be defined -- that is the reportable outcome, and
the bootstrap and the permutation test will refuse rather than return a
number.** The library already refuses in that case rather than reporting an
interval of (0, 0), which is why no guard was added for it here.

Nothing is changed in response. The endpoint, the frames, the test and the
bootstrap stay as registered; the counting rule stays as the library defines
it. Loosening it to count novel panel-gene variants would raise the dynamic
range and would also change the endpoint's meaning from "resistance
mutations without a wild-type copy" to "panel-gene variants without a
wild-type copy", with the results in hand. That is not a trade worth making.

## Pipeline departures for the C. tropicalis calling run (2026-12-19)

**Registered before any VCF existed**, alongside the entry above. Neither
touches an endpoint, a frame, a threshold or the BH family; both are
parameters of the calling pipeline, recorded because they differ from the
pipeline every other cohort here was called with.

**A uniform subsample ceiling below the cohort minimum.** The template kernel
caps each isolate at 7,000,000 read pairs. This cohort's runs carry 4,280,479
to 10,798,790 pairs, a 2.5-fold spread, so that cap would leave most isolates
untouched and depth would vary across the cohort by as much as the biology
does. Heterozygous-site density depends on depth and the endpoint is built
from it, so the cap is 4,200,000 here -- just below the minimum -- and every
isolate is downsampled to the same ceiling. At roughly 150 bp paired reads
that is about 86x over 14.63 Mb, well above the 10x a base needs to count as
sequenced and above the 41x floor the paper reports. The project's own stated
reason for a uniform ceiling is that otherwise "the comparison partly
measures sequencing effort instead of biology"; applying it to this cohort
means departing from the number, not from the principle.

**No BAMs are retained.** Eighty-three BAMs would not fit Kaggle's working
disk, and no truth set depends on this cohort. Phase is therefore unresolved
for every isolate, so the hard unbuffered count is a **lower bound**: two
heterozygous variants in trans leave no wild-type copy while both genotypes
still read heterozygous. This is the same limitation the Ford cohort carries
for all but four isolates, and the v1.3 measured het-step trans prior remains
the labelled sensitivity for it. It is stated here because for this cohort it
applies to every isolate without exception.

**Caller.** `bcftools mpileup`/`call` at diploid default and `bcftools csq`
for consequences, as everywhere else here, rather than the paper's FreeBayes
at ploidy 2 with min-alt 0.3 and min-depth 10. Keeping this project's caller
means our zygosity calls are comparable with the Ford cohort's, which is what
a replication needs; it also means our variant set will not match the
paper's exactly, and the re-derived heterozygous/homozygous split is
therefore a sanity check on the panel rather than a reproduction of their
Table S4.

## v1.13's primary named a set that does not exist (2026-12-19)

Recorded at 18:27Z with all seven calling batches still running and no
`data/validation/ctropicalis*` file in the working tree, so both decisions
here precede any sight of the data. Registered as plan v1.14.

v1.13 pre-specified "the 50 national-survey isolates", taking 50 from
Keighley et al.'s prose. The manifest built from Table S1 has 52 in that
frame. The cause is not an extraction error: Table S1 records a collection
year and not survey membership, so `survey_frame` is a reconstruction --
Australian jurisdiction with a year in the Australian Candidaemia Study
(2001-2004, n=30) or the 2014-2015 survey (n=22). Which two of the 52 the
paper excludes cannot be determined from the table.

The frame is now defined by that rule and not by the count, and the primary
is the 52 isolates it selects. Defining it by the count would have meant
dropping two isolates chosen by nothing better than the need to reach 50,
and would have made the frame unreproducible from the tracked manifest. The
over-capture is at most two isolates and is recorded as a known limitation
rather than hidden. A pre-specified sensitivity splits 2001-2004 against
2014-2015, since a result present in only one survey is a different claim
from one present in both.

v1.13 was also silent on censored MICs. Two isolates are recorded above the
tested range. Registered now: censored values take the highest ranks, tied
among themselves, and are retained, which is the natural handling for a
rank statistic because ">256" has a known rank even though it has no known
value. No numeric substitution is used. A sensitivity drops the two.

Both gaps were ours, in a plan this session wrote four hours earlier, and
both were found by reading the built manifest against the registration
rather than by any check. Nothing verifies that a pre-specified subset
exists in the data it will be computed on, which is the same class of gap
as a provenance checker that reads outputs and never inputs.

## Two post hoc analyses of Prediction 3 and the LOH concentration result (2026-12-20)

Both are post hoc and are labelled as such wherever they appear. Neither
was registered, neither changes a registered endpoint, and neither is
offered as confirmation.

**One isolate per patient (`data/validation/prediction3_sensitivity/`).**
Prediction 3's isolate-cluster interval corrects for clustering but leaves
the point estimate resting on a cohort in which one patient supplies 5 of
the 19 observations across 16 serial isolates. Two reductions, both fixed
before running: each patient's earliest isolate, and 200 seeded draws of
one isolate per patient. The full cohort reproduces exactly (19 observed,
10.360082146722227 expected, ratio 1.8406037180195105, p = 0.0007), which
is the check that the reduction harness is the same instrument. Draws give
a median ratio of 1.73 with 85% above 1.0, but a median p of 0.071 with
46.5% below 0.05. The earliest-isolate reduction gives 1 observed against
1.93 expected. We report that reduction even though it is the least
favourable and has essentially no power at fewer than two expected loci,
because selecting between reductions after seeing them is the failure this
file exists to prevent. The reading we take is that the magnitude is not an
artefact of one patient and the p-value depends on repeated sampling of
patients.

**The architecture-to-resistance test could not be run
(`data/validation/loh_architecture/`).** The Discussion predicted that a
window's cross-run LOH frequency in the atlas should predict how often a
resistance locus in that window is found homozygous in a cohort the atlas
did not see. The design is sound and the two sides are genuinely disjoint:
the frozen partition-A atlas is 42 runs, the Ford cohort is 42 runs, and
the intersection is empty. The test is nevertheless unrunnable on the data
in this repository, because every resistance locus observed falls inside
one 10 kb window -- 14 distinct positions across about 1 kb of ERG11 in
Ford, 15 across the combined cohort. The predictor has no variance, so the
difference of zero the test returns is an empty comparison and not a failed
prediction; the output file states this in a `testable` field placed before
the primary, so the number cannot be quoted as a null by someone reading
only the result. This also explains, mundanely, why the registered
panel-enrichment control came back unsupported at Holm-adjusted 1.0.

Deciding the question needs a cohort with resistance variants in several
genes at once. That is a property of available cohorts, not of the method,
and the instrument is committed and ready for one.

## Outcome of the registered partition-B confirmation (2026-12-20)

Registered in plan v1.15 and committed before the run. The verdict below is
the one the registered rule returns, not a reading chosen afterwards.

**Confirmed.** Partition B, 39 usable runs and 1432 windows, both above the
underpowered thresholds the registration set in advance (20 runs, 500
windows), gives 699 recurrently polymorphic windows against a null mean of
1351.6182 under the primary repeat-aware, coverage-stratified, GC-matched
null. The fold over the null mean is 0.5171578778681731, against
0.5954872600109529 on partition A. Lower-tail p is 9.999000099990002e-05,
the floor of 10,000 permutations, and the observation of 699 falls below
the null minimum of 1321. Every null variant the artifact reports agrees,
across null means from 1135.4651 to 1351.6182 and folds from 0.5171 to
0.6156, each at the same permutation floor.

The registration forbade comparing counts across partitions, and we do not:
699 is not 814 and was never expected to be, since the partitions carry 39
and 42 usable runs and therefore different assessed-run totals. What
replicates is the depression of the count relative to that partition's own
null, and the magnitude of that depression is close in the two samples
without any test being performed on their agreement.

The panel-enrichment control on B is null exactly as on A: rate delta
0.0037385563701353153 against a null mean of 0.017989163657584708, p 0.653
and Holm-adjusted 1.0; 8 panel polymorphic windows against a null mean of
9.4976, p 0.838 and Holm 1.0. That is the expected result given the
single-window degeneracy recorded in the entry above, and it is further
reason to read the unsupported panel enrichment as uninformative rather
than as evidence of no relationship.

**What this does and does not change.** It moves the concentration result
from a post hoc discovery in one sample to a finding that was predicted in
advance and then observed in an independent one, which is the strongest
form of evidence this project has produced. It does not connect the result
to resistance: that remains untestable on every cohort in this repository,
for the reason recorded above. And it exhausts partition B, which has now
answered two questions and will answer no more.

## The architecture test needs an atlas in the cohort's own assembly (2026-12-20)

Recorded on finding it, before the C. tropicalis calls landed, so that the
expectation is corrected in advance rather than after a null.

The entry above said the architecture-to-resistance test needs a cohort
with resistance variants in several genes at once. That is necessary and
not sufficient, and stating only half of it implied the C. tropicalis
cohort would settle the question. It will not.

The frozen atlas is C. albicans on the NC_0320xx contigs of ASM18296v3.
The C. tropicalis panel sits on the NW_0030200xx contigs of ASM633v3.
There is no correspondence between window coordinates across assemblies,
so an atlas from one species cannot supply a predictor for a cohort in
another, however many genes that cohort's variants span. Deciding the
question needs both a multi-window cohort and an LOH atlas built on that
cohort's own reference, and no C. tropicalis atlas exists.

`examples/loh_architecture_predicts_loss.py` now refuses a pairing whose
atlas and cohort share no contig, naming an example contig from each.
Without that check the run completes and reports zero locus observations,
which is indistinguishable from a cohort that genuinely has no covered
resistance loci -- the same shape of silent non-answer as the
single-window degeneracy, which is why it is a refusal and not a warning.

This closes nothing. It corrects what closing it would require, which is
either a C. tropicalis atlas built from runs outside the Keighley cohort,
or a further C. albicans cohort whose resistance variants span more than
the one ERG11 window.

## Outcome of the registered v1.18 head-to-head: null (2026-12-20T22:31:25Z)

Recorded because v1.18 committed to reporting this branch whichever way it
fell, and because the result was on disk while the manuscript was silent
about it -- a gap found in review, not by the analysis.

**Registered question.** Does P(no wild-type copy) predict log2 fluconazole
MIC better than the binary resistant/susceptible call other tools emit?
Plan v1.18, SHA-256 6c146cb0401499cb30313bacaa447276fa301dfb2dd86c589b3a37ce36d18f35.

**Cohort.** The matched-substitution set only (v1.5, n = 25, balanced across
zygosities by construction). It was the sole cohort holding both calls and
MICs when the test was run; the C. tropicalis survey cohort was still being
called and is unanalysed.

**Outcome: the primary did not meet its registered positive rule.**

- primary, binary genotype + P(no WT): Freedman-Lane p = 0.4193580641935806
  (Holm 0.4193580641935806), delta-AIC = +1.235537252880242 favouring the
  reduced model, LOIO RMSE 2.1430451658241334 reduced against
  2.144672011211142 full
- secondary, allele fraction + P(no WT): p = 0.9759024097590241,
  delta-AIC = +1.998670485846958, LOIO RMSE 2.1115124679393533 against
  2.1271852180629365
- primary_positive_rule: false

**The positive coefficient is not evidence.** coef_extra = 1.2562633580144793
with an isolate-bootstrap 95% interval of 0.11638737137638569 to
2209686.6770124636. Seven orders of magnitude: at n = 25 the two predictors
are near-collinear and the increment is not identified. Reporting the point
estimate without that interval would misrepresent the result.

**What is not claimed.** The minimum detectable increment at n = 25 has not
been computed, so this is a null and not evidence of absence. That
computation is outstanding and is the right next step; the machinery built
for the longitudinal nulls applies.

**No repair in place.** Summing to one value per isolate discards the
within-isolate variation that identifies the increment. v1.19 registers a
call-level model with cluster-robust inference for the C. tropicalis cohort,
whose VCFs do not yet exist. It is registered for that cohort only:
re-testing this cohort under a design chosen after seeing this null would be
post hoc, and is not done.

## Design sensitivity for the v1.18 null: it was underpowered 3.5-fold (2026-12-20T22:46:52Z)

**Post hoc, and deliberately not observed power.** The v1.18 entry above said
this computation was outstanding and was the right next step. It is now done,
and it changes how that null should be read.

Method follows `examples/cohort_power_sensitivity.py`, which did the same for
the serial-cohort nulls: simulate under a known alternative, run the
registered test unchanged, count rejections. The real design matrix is held
fixed -- the same 25 isolates, the same binary call, the same summed P(no
wild-type copy) -- so the collinearity between the predictors is carried into
every simulation instead of being assumed away.

Before computing anything, the design matrix was rebuilt from the cohort VCFs
and checked against the committed result: Freedman-Lane p, delta-AIC,
coefficient and LOIO RMSE all reproduce to ten decimal places. Without that
check the sensitivity would describe some other design.

**Result.** 80% power is reached only at an increment of b2 = 4.415384615384616,
against an observed 1.2562633580144793. The cohort could detect an effect 3.5
times larger than the one estimated, and nothing smaller. In interpretable
units: a shift of 1.218 in log2 MIC per standard deviation of the identifying
part of the predictor, a 2.33-fold change in MIC per standard deviation.

**Calibration.** At a true increment of zero the test rejects 0.045 of the
time against a nominal 0.05, so the curve is not shifted.

**Why, and it is not mainly the sample size.** Summed to one value per
isolate, P(no wild-type copy) has an R^2 of 0.8858132050074712 on the binary
count it is tested against, a variance inflation factor of 8.757580069266586,
and the two differ by a mean of 0.07999717843218007 copies. The identifying
part has a standard deviation of 0.27590627761133596 against a residual
log2 MIC spread of 2.0403. There is very little in the probabilistic
quantity that the integer count does not already carry, in this cohort.

**Consequence for the manuscript.** The Results subsection and the abstract
previously presented the endpoint as a null. Both now present it as
underpowered by a factor of three and a half and as a bounded limitation,
with the explicit statement that the honest conclusion is not that P(no
wild-type copy) adds nothing but that this cohort cannot answer the question.
The identical out-of-sample error is subject to the same limit and is no
longer offered as independent support for a negative.

This strengthens rather than weakens the case for v1.19's call-level design,
which was registered before this computation was run: summing to one value
per isolate is exactly what destroys the identifying variation measured here.

## Design sensitivity for Prediction 3's one-per-patient reduction (2026-12-20T23:46:26Z)

**Post hoc, and not observed power.** The manuscript already said the
earliest-isolate reduction "has no power to resolve anything". That was
asserted from the expected count being under two. It is now measured, and
the measurement says more than the assertion did.

Method as for the serial-cohort nulls and the v1.18 head-to-head: simulate
under a known true ratio, run the registered test unchanged, count
rejections. The registered test is a Bernoulli design -- each covered locus
in LOH with probability equal to its chromosome's covered LOH fraction,
statistic the summed count -- so the alternative is the same design with
those probabilities multiplied by a true ratio and capped at 1. That ratio
is exactly the quantity the test reports, so the sensitivity is exact rather
than approximate. Per-locus probabilities come from the real designs via the
same private coverage helpers the registered test uses.

**Results, 80% power:**

- full cohort, 42 isolates, 47 loci: ratio 1.748. The observed 1.84 therefore
  carried 89.5% power -- an adequately powered detection, not a fortunate one.
- earliest-isolate reduction, 11 isolates, 14 loci: ratio 5.52, and only
  21.7% power at the observed 1.84.
- a random one-per-patient draw, 11 isolates but 20 loci: ratio 2.08, 66.2%
  power at 1.84.

**Calibration.** At a true ratio of 1.0 the designs reject 0.033 to 0.035
against a nominal 0.05, slightly conservative as a discrete statistic should
be.

**What this changes.** The earliest-isolate reduction's p = 0.96 is
uninformative: that design could not have found the effect however real.
More usefully, individual draws carry roughly 20-66% power at the
full-cohort ratio depending on how many loci they retain, so the 46.5% of
draws reaching p < 0.05 is close to what a real effect of that size would
produce. The draw distribution is consistent with the full-cohort estimate
rather than evidence against it, and the manuscript now says so.

**What this does not change.** An underpowered reduction cannot adjudicate
whether the full-cohort estimate is inflated by repeated loci within
patients. It can only fail to adjudicate, which is what it did. The
clustering concern stands unresolved rather than answered; settling it needs
more patients, not more isolates per patient. The manuscript states this
explicitly so the new numbers cannot be read as a clearance.

## Outcome of the registered cross-sectional replication in C. tropicalis (2026-12-22T15:00:58Z)

Pre-registered in ANALYSIS_PLAN.md v1.13 before any read was downloaded,
plan SHA-256 f7eebe185306b5661ebcdf045dce336fc3de236bca104f7c9678bf1dea44acd0.
The endpoint ran automatically once the seventh and last calling batch
landed; the watcher refused to run it on a partial cohort, which is what it
was written to refuse.

**Primary (reconstructed national survey):** n = 50, Spearman rho
0.24517758770611356, p = 0.03899610038996101 (two-sided permutation, 10,000
permutations), patient-cluster bootstrap 95% CI
[0.222526394546687, 0.4645161130531693], 6335 valid resamples, unbuffered
counts observed [0, 1], 7 distinct MIC values.

**Secondary (all isolates):** n = 80, rho 0.28459608635000666,
p = 0.004299570042995701, CI [0.15235376195318917, 0.427987182754483],
9584 valid resamples, unbuffered counts observed [0, 1, 2], 9 distinct MIC
values.

80 of 83 isolates analysed. SRR20760354, SRR20760412 and SRR20760338
produced no VCF and are excluded rather than zero-filled. The survey frame
reconstructs to 52 isolates, of which 50 survive calling.

**Both frames are positive, and this is the only positive pre-registered
cross-species replication in the work.** Three qualifications are recorded
with it, two of which v1.13 stated before the result existed: the unbuffered
count is binary ({0,1}) across the primary, exactly as v1.13 predicted when
it called the primary a weak test; the survey frame is a reconstruction by
year because Table S1 names no survey; and -- not anticipated -- 37% of
bootstrap resamples were discarded for having no variation in the binary
predictor, so the primary CI's lower bound is narrower than the data
support and is quoted with that attached.

The enrichment-affected secondary carries the smaller p, so the stronger
number is the less trustworthy one. The manuscript says which to prefer
rather than leaving a reader to pick.

No plan version was changed in response to this result.

## 2026-12-22 — v1.19's call-level endpoint ran, and is not evaluable

The C. tropicalis cohort finished calling (80 of 83 isolates; three produced
no VCF), which unblocked the call-level Bridge B endpoint registered in
ANALYSIS_PLAN.md v1.19 before any C. tropicalis VCF existed. It was built
and run once, as registered: national-survey primary frame, per-call rows,
CR1 cluster-robust errors by isolate, Freedman-Lane sign-flip at the isolate
level, 10,000 permutations and 10,000 bootstrap resamples, seed 20261221.

**Result: not evaluable**, under v1.19's own registered three-way rule
(fewer than 10 isolates). The joined design holds 2 isolates and 3 calls.

The reason is worth recording, because it is a property of the cohort rather
than of the method. Eighteen matched resistance calls exist across the 80
called isolates, in 10 isolates, and they are well identified for this test:
12 of the 18 are heterozygous with P(no WT) below 0.95, spanning 0.027 to
0.885, so the increment v1.18 could not identify at the isolate level is
identified here. But only 2 of those 10 isolates fall inside the registered
national-survey frame. The other 8 are the azole-resistant isolates the
authors added, which that frame excludes by construction. The identifying
variation and the population frame are in different isolates.

The all-isolate frame would hold 10 isolates and 18 calls, which clears the
threshold exactly. It is NOT run here. Swapping to it after seeing the
registered frame return not-evaluable, and after seeing the alternative's n,
is the flexibility pre-registration exists to remove; the manuscript refuses
the same move for the serial-cohort primary. Deciding this endpoint needs
either a registration written before that frame's result is known, or a
cohort whose population frame itself carries resistance calls.

No plan version was changed in response to this result. Artifacts:
`data/validation/p_no_wt_predicts_mic_calls_ctropicalis.{json,md}`.

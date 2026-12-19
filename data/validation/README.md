# Validation artifacts

Outputs from running the library and its example scripts on real and
simulated data. The scripts live in `examples/` and `kaggle/`; this README
says what each directory contains and what it does **not** show.

These outputs use the input files named by the commands below. The phasing
and original read-backed checks use the four retained BAMs under
`data/batch4/`; those BAMs and the reference are alignment-stage
intermediates, not inputs to the library. The FUNGAR expansion additionally
used public SRA reads, which were deleted after summaries and hashes were
written and are not retained.

## `truth_report_complete.md`, `truth_report_complete.json`

`examples/evaluate_truth_set.py` was run with `data/batch4/vcf` and
`data/validation/sc5314/align` as results directories. The evaluator accepts
multiple directories, so this run includes the SC5314 susceptible reference as
well as the cohort VCFs. The earlier `truth_report.md` and `.json` are retained
as historical outputs from the single-directory run. The complete JSON records
the truth-set SHA-256 and source VCFs.

Result (historical run on the then-current 14-row truth file): all 14
labels evaluated, none skipped; variant TP/FP/FN/TN are 2/0/0/4.
Precision and recall are both 1.00, with Wilson 95% CIs of 0.34-1.00.
This was a small truth set (six variant labels), not a precise
performance estimate. Eight resistance matches were caveated rather than
asserted, reflecting conflicting or incomplete evidence. The current
expanded run superseding these variant counts is
`truth_report_expanded` below (14 evaluable variant labels, 7/0/1/6);
this section's ablation paragraph describes the historical six-label
comparison and is retained for provenance.

The evaluator now also reports an internal database-match ablation: it
matches the same variant and drug but ignores mycoamr's conflicting-evidence
handling. On these six labels, the ablation has 2 TP, 2 FP, 0 FN and 2 TN;
mycoamr has 2 TP, 0 FP, 0 FN and 4 TN. Both susceptible SC5314 bait calls
become false positives under the ablation. This small, paired result supports
the value of conflict handling only; it is not an external-tool benchmark and
does not establish general performance.

## `orthogonal/`

`examples/orthogonal_validation.py` re-called each retained BAM with
FreeBayes and reported genotype concordance against the bcftools call. One
caller is not evidence; two partly independent callers disagreeing is a
finding. These runs are FreeBayes-only because GATK is not installed here;
the script supports GATK through `--callers`. Requires `freebayes` and
`bcftools`.

`examples/summarize_orthogonal.py` aggregates the four existing comparisons:
272,093 shared sites, 99.765% weighted exact-genotype agreement on shared
sites, and mean per-isolate allele-fraction Spearman rho 0.945. There are also
134,053 bcftools-only and 177,076 FreeBayes-only sites. This is caller
concordance, not a direct comparison of mycoamr's resistance or LOH
interpretation; the broader method/baseline comparison remains open.

The script also accepts a `deepvariant` caller (`--callers deepvariant`,
merging into the existing per-run `concordance.json`). It could not be run
for this validation set on the author's machine (macOS arm64, 2026-12-15):
there is no pip wheel for that platform, no Docker, and the bioconda
osx-arm64 builds (1.9.0 and 1.10.0 both checked) are incomplete — the
`dv_*` wrappers carry a build-machine placeholder shebang and the
call-variants binaries/models are absent from the package. Run DeepVariant
on Linux x86_64 (native, Docker, or a Kaggle kernel) and re-run the script
per isolate to add `primary_vs_deepvariant` to the summary.

GATK 4.6.2.0 HaplotypeCaller was run locally (JDK 17, panel intervals
only: `data/validation/panel_intervals.bed`, 14 panel genes ±2 kb) on the
four retained BAMs plus SC5314, alongside FreeBayes in the same
intervals; see `orthogonal_panel/summary.md`. Pooled exact-genotype
agreement on shared sites: primary-vs-GATK 0.9997 (2,920 shared sites),
primary-vs-FreeBayes 0.9995, FreeBayes-vs-GATK 0.9995; AF Spearman
0.88–0.99 across isolates, whose panel-region primary heterozygous
counts span 303–822. Whole-genome GATK and DeepVariant remain the
outstanding orthogonal checks; the panel scope is the clinically
relevant region set and is stated wherever these numbers are cited.

## `fungar/`

`examples/compare_fungar.py` compares saved FUNGAR v2.0.3 output with mycoamr
on the four retained isolates. FUNGAR was run on paired FASTQs extracted from
the BAMs with `samtools collate | samtools fastq`, using genetic code 12,
`--min-support 3`, the committed database and the effective settings recorded
in `fungar/provenance.json`. Raw FUNGAR summaries are under
`fungar/summaries/`; `fungar/comparison.md` and `.json` hold the comparison.

Both tools call ERG11 K143R and F126L in the resistant isolate SRR1544621 and
neither calls them in the susceptible progenitor SRR1542425: on the four
evaluable variant labels at the time of that comparison, each tool scores
2 TP, 0 FP, 0 FN and 2 TN. The two other resistant isolates (SRR1544598,
SRR1544616, patient 42) are concordant at both ERG11 loci; since the
2026-12-15 truth expansion (`examples/build_variant_truth_expansion.py`)
they carry expected=1 variant labels for K143R/F126L in
`data/truth_set.tsv`, scored in `truth_report_expanded` below — the
FUNGAR comparison itself still scores only its original four labels.
FUNGAR also reports CAP1 M140I,
MRR2 V451A and the MRR1 Q350L, E1020Q, L248V and V341E substitutions;
mycoamr reports the same, plus zygosity, allele fraction and database caveats
that FUNGAR does not produce. The MRR1 position 171 call differs in the
reference amino acid (FUNGAR S171P, mycoamr L171P), which is a
database/reference discrepancy at the same codon rather than two variants.

This is a four-isolate, locus-level concordance check, not an estimate of
precision or recall, and it cannot test zygosity, phase or LOH. The code-1
sensitivity run recovered the same FUNGAR loci. See the report's Limits
section before citing these numbers.

## `fungar_expansion/`

This extends the FUNGAR comparison to eight isolates from four patients by
adding two pre-specified serial pairs: patient 1 (SRR1548194 MIC 0.25 vs
SRR1554083 MIC 96) and patient 14 (SRR1554184 MIC 1.5 vs SRR1554289 MIC 96).
The added paired FASTQs were downloaded from SRA one isolate at a time and run
with the same FUNGAR v2.0.3 settings as the original comparison. See
`fungar_expansion/README.md`, `comparison.md`, `comparison.json` and
`provenance.json`.

The comparison is descriptive. It adds ERG11 R467K (patient 1) and V437I
(patient 14) to the shared-locus set and shows the same zygosity/LOH pattern
in mycoamr: R467K is acquired as a homozygous call in an acquired LOH tract;
V437I is heterozygous in the susceptible isolate and homozygous in the
resistant isolate. FUNGAR reports the same substitutions but not their
zygosity, allele fraction or LOH state. The ERG11 loci in the added pairs
(R467K in patient 1, V437I in patient 14) now carry variant labels in
`data/truth_set.tsv` (2026-12-15 expansion) and are scored in
`truth_report_expanded`; all other loci in this comparison remain
unlabelled, so this FUNGAR comparison itself estimates no accuracy.

## `capability_cases.md`, `capability_cases.json`

`examples/capability_cases.py` documents the states that a single-isolate
mutation list, FUNGAR or an assembly-based caller cannot express: allele
fraction and retained wild-type copy, LOH exposure, cis/trans phase, and
acquired versus shared background. It uses patient 9 (1002→3795, MIC
0.125→128) and patient 42 (3731→3733, MIC 256→256) plus a constructed
cis→trans control. The patient cases are illustrative, not accuracy
estimates; no natural trans pair was resolved in the four BAMs.

## External-tool comparisons

FUNGAR (short-read input) and ChroQueTas (genome/proteome input) are relevant
but solve different tasks from mycoamr's downstream VCF interpretation.
Compare mutation detection only on matched samples, shared supported loci and
the same FungAMR release where possible. Keep genotype/phase/LOH evaluation
separate and score it against independent truth; do not claim those tools
fail to provide an output they were not designed to produce.

The FUNGAR mutation-detection comparison is now eight isolates from four
patients (`fungar/` plus `fungar_expansion/`). ChroQueTas is still not run:
it requires an assembled genome, proteome or annotation and cannot consume
these reads. Its absence is an input incompatibility, not a failed or
negative result; the scope decision and upstream limitations are recorded in
`notes/chroqueta-scope.md`. The comparison still does not support a general
performance claim.

## `synthetic-reads/`, `synthetic-loh/`

`examples/synthetic_calibration.py` plants reads at known allele fractions
and depths, and a known LOH tract, so the detection limits are measured
rather than assumed. These are simulations, not evidence about any isolate.

## `phased/`

`examples/readbacked_phase.py` phases heterozygous pairs from the reads
(`samtools mpileup --output-QNAME`), then `examples/phase_recovery.py`
scores what changed. Per isolate:

- `<run>.phased.vcf` — the rewrite, only for pairs the reads resolved
- `<run>.log` — every pair, its distance, cis/trans support, and the
  fragment reach
- `<run>.recovery.md` — compound genes before/after and genotypes phased
- `<run>.report.txt`, `<run>.phased.report.txt` — end-to-end CLI reports
  (`--loh --coverage --phase`) showing the `COMPOUND HETEROZYGOSITY` and
  `LOH EXPOSURE` sections on unphased versus phased input

Result: 18, 14, 14 and 10 genotypes phased in 1002, 3731, 3733 and 3795. All
resolved pairs were cis; no gene resolved to trans. Genes with a pair beyond
the ~300 bp fragment reach stay unresolved. See `notes/source-findings.md`
§12.6.

## `compare_patient9*.log`, `compare_patient42_phased.log`

`examples/compare_isolate_pair.py` on the 1002→3795 (1024-fold MIC rise) and
3731→3733 (no MIC change) pairs. The phased rerun reproduces the earlier
zygosity and LOH conclusions: patient 9 gains a chr3R tract and an unbuffered
MRR1 mutation; patient 42's tract is shared background and no resistance
call is gained.

## `cohort_recovered_batches_1_to_3.md`, `.json`

VCF/BED outputs were downloaded from the private batch-1, batch-2, batch-3 and
repair kernels to `kaggle_batch1/`, `kaggle_batch2/`, `kaggle_batch3/`,
`kaggle_repair1/`, and `kaggle_repair2/`. Batch 3 completed all 12 runs;
batch 1 supplied 12/13 VCFs and batch 2 supplied 11 VCFs before cancellation.
Repair 2 supplied `SRR1544076`; a later repair supplied `SRR1554082` and
`SRR1554304`, completing the 42-isolate manifest.

Combined with the four local batch-4 VCFs, the latest report analyzes 42/42
isolates. Ten patient series have complete endpoints. The primary association
is rho=0.464, p=0.180, 95% CI -0.168 to 0.887; this remains a pilot estimate.
The earlier `cohort_smoke*.{md,json}` and
`cohort_recovered_batch1.{md,json}` reports are retained as intermediate
outputs.

The report was regenerated in the rebuilt Python 3.13 environment after
installing the optional stats models, so the pre-registered mixed-effects
model is now fitted instead of recorded as unavailable: 37 isolates from 10
patients, converged, random-intercept variance 0.127. The log2 MIC coefficient
is 0.120 per doubling (95% CI 0.063 to 0.178, p=4.3e-5); the timepoint
coefficient is 0.019 (95% CI -0.030 to 0.068, p=0.449). The model is secondary
and does not change the primary test. Regenerate with `python -m mycoamr.cohort`
and the six result directories listed above.

## Variant-burden confounder (post hoc)

The pre-registered secondary endpoint correlates the endpoint unbuffered
count with the endpoint MIC (rho = 0.587, BH-adjusted p = 0.0012). Unbuffered
variants are a strict subset of the matched resistance variants, so that
endpoint on its own cannot distinguish "zygosity predicts the MIC" from
"isolates carrying more resistance variants have higher MICs".

Holding the matched count fixed, the partial correlation is **rho = 0.474,
Freedman-Lane permutation p = 0.0043 (n = 37)**, with the matched count
itself at rho = 0.394 and the two counts correlated at rho = 0.652. So the
unbuffered count carries MIC information beyond the number of resistance
variants carried.

Freedman-Lane rather than a naive shuffle: permuting log2 MIC outright would
break its relationship with the confounder as well as with the predictor,
giving a reference distribution for a world without the confounding and
crediting zygosity with association that is really variant burden's. Only
the residual of log2 MIC on the matched count is permuted.

Caveats: the counts are small integers (matched 0-3, unbuffered 0-2) with
heavy ties, so the partial correlation is approximate. This was added on
2026-12-15, **after** the cohort results existed -- unlike the earlier
deviations, which preceded them -- and is recorded in ANALYSIS_PLAN.md under
Deviations. It is a sensitivity, not part of the BH family, and it does not
change the null primary endpoint.

## Cohort primary-endpoint design sensitivity

The post hoc [design-sensitivity report](./cohort_power_sensitivity.md) estimates
an 80%-power effect around mean sample Spearman rho=0.753 for the ten complete
series, compared with observed rho=0.464. This conditional estimate uses a
Gaussian copula, fixed empirical endpoint margins (preserving their ties), and
a two-sided permutation test at alpha=0.05. It is not observed power, does not
change the pre-registered endpoint or test, and should not be generalized beyond
these modeling assumptions. The result indicates that this small cohort has
limited sensitivity to more moderate associations; the null primary test does
not rule them out. Reproduce it with
[`cohort_power_sensitivity.py`](../../examples/cohort_power_sensitivity.py);
the machine-readable output is
[`cohort_power_sensitivity.json`](./cohort_power_sensitivity.json).

## LOH atlas completeness

The repository-root `windows/` directory contains the original 45-run pilot;
42 of those runs meet the pre-specified 90% genome-coverage threshold. The
fixed A/B kernels' saved sessions are under `data/atlas_a/` (40 QC runs, 37
usable) and `data/atlas_b/` (30 QC runs, 27 usable). Both sessions stopped at
the 12-hour cap before aggregating; most missing runs failed ENA URL
resolution. The continuation kernels for the 20 remaining assigned runs
completed on 2026-12-14, and their outputs are downloaded: `data/atlas_a2/`
(5 runs, exactly the kernel-A manifest gap) and `data/atlas_b2/` (15 runs,
exactly the kernel-B manifest gap), so both partitions are complete at
45/45 runs. The merged 90-run atlas under `data/atlas_merged/` has 90 logged
runs, 81 usable at >= 90% genome coverage (A: 42 usable, 3 excluded; B: 39
usable, 6 excluded), 115,103 window rows and 1,432 recurrent windows at
n_runs >= 5. The earlier interim merge under `data/atlas_merged_partial/`
(70 logged, 64 usable) is superseded by `data/atlas_merged/`; the held-out
script correctly refuses the partial merge (expects 45 QC runs per
partition).

`examples/heldout_atlas_validation.py` applied a deterministic, post hoc
study-level split to the 42 available studies: 598 discovery candidates, of
which 453 met the pilot's stricter five-assessed-study rule in the 13 held-out
studies (75.8%). The atlas notebook's recurrence rule has a three-study floor
plus at least two LOH and two heterozygous observations. This pilot is
exploratory, not preregistered or external validation.

## Atlas negative controls

The window-level controls for the atlas claims were frozen before any kernel-B
continuation output was read; the rule is in
[`atlas_negative_controls_protocol.md`](./atlas_negative_controls_protocol.md)
and its SHA-256 is recorded in the result JSON. They are independent of the
cohort locus test below.

1. **Recurrence label permutation.** Within each run, LOH labels are permuted
   among that run's assessed windows, fixing every run's LOH count. On the
   42-run pilot, 814 windows met the polymorphic rule, against a null mean of
   1,367. The two-sided permutation p is 0.002 (lower tail 0.001): LOH labels
   are more spatially concentrated than random placement, not more diffuse.
2. **Resistance-panel window enrichment.** Recurrent panel windows are
   compared with chromosome- and `n_runs`-matched non-panel windows. On the
   pilot, 19 recurrent windows overlapped the 14-gene panel. Their weighted
   LOH rate was 12.4% versus 10.6% for matched windows (matched-null p = 0.52,
   Holm 1.0), and 12 were polymorphic versus a null mean of 11.7 (p = 0.56,
   Holm 1.0). The atlas therefore reports panel-window overlap descriptively
   and makes **no window-level enrichment claim**. The cohort-level
   matched-position test for resistance-direction variant calls is separate
   and positive (Prediction 3: 19/47 loci in LOH, ratio 1.84, p = 0.0007).

The pilot result is in
[`atlas_negative_controls.md`](./atlas_negative_controls.md) and
[`atlas_negative_controls.json`](./atlas_negative_controls.json). Re-run the
same script unchanged on the frozen discovery partition once the 90-run atlas
is merged:

```bash
python examples/atlas_negative_controls.py \
    --atlas data/atlas_merged/atlas_A.windows.tsv.gz \
    --gff data/reference/calb.gff \
    --out data/validation/atlas_negative_controls_A.md \
    --json data/validation/atlas_negative_controls_A.json
```

Partition B is not used by either frozen primary control. A post hoc
descriptive re-run on the full merged atlas (81 usable runs, A+B) is
recorded separately (`atlas_negative_controls_full.md` /
`atlas_negative_controls_full10k.md`; Control 1: 998 polymorphic windows
vs null mean 1430.9, two-sided p = 0.002 at B=1,000 and p = 0.0002 at
B=10,000; Control 2 panel enrichment Holm 1.0 at both counts); it does
not replace the partition-A primary or the held-out replication (see
protocol amendment 2026-12-15).

## Locked A/B atlas replication

The two notebooks contain frozen, disjoint sets of 45 runs, one per study,
selected from the eligible ENA runs with seed `20261212`. Kernel A is the
discovery set; kernel B is the held-out validation set. This split was chosen
before examining B outputs. The protocol is now fixed in
`examples/heldout_atlas_validation.py`; it was not prospectively preregistered.

Both kernels have finished and both QC manifests contain all 45 assigned
runs, and the frozen analysis has been run (see below). The script checks that each atlas contains
exactly the runs at or above the 90% genome-coverage gate in its QC manifest,
that both QC manifests match the frozen, notebook-derived run/study manifest
in `atlas_partition_manifest.tsv`, that each partition has one run per study,
and that A and B have no overlap. It then selects candidates from A only and
applies the same rule to B:
windows must be assessable in at least 80% of bases, with at least three
assessed studies and at least two LOH and two heterozygous observations. The
two-observation requirements mean a qualifying window has at least four
assessed studies in practice. B will not be used to adjust thresholds or
select candidates.

After downloading the original and continuation sessions into
`data/atlas_a`, `data/atlas_a2`, `data/atlas_b` and `data/atlas_b2`, build
the per-partition atlas tables with the documented merge rule:

```bash
python examples/merge_atlas.py \
    --partition A=data/atlas_a --partition A=data/atlas_a2 \
    --partition B=data/atlas_b --partition B=data/atlas_b2 \
    --gff data/reference/calb.gff --out-dir data/atlas_merged
```

Then run the fixed split against those outputs:

```bash
python examples/heldout_atlas_validation.py \
    --atlas data/atlas_merged/atlas_A.windows.tsv.gz \
    --discovery-qc data/atlas_merged/run_qc_A.tsv \
    --validation-atlas data/atlas_merged/atlas_B.windows.tsv.gz \
    --validation-qc data/atlas_merged/run_qc_B.tsv \
    --partition-manifest data/validation/atlas_partition_manifest.tsv \
    --out data/validation/atlas_holdout_ab.md \
    --json data/validation/atlas_holdout_ab.json
```

The report records hashes for both atlas tables and QC manifests, excluded
runs, study sets, and descriptive replication fraction. Windows are spatially
correlated, so that fraction will not be presented with a naive binomial
confidence interval. This is held-out replication within this sampled cohort,
not independent population-level validation.

Result on the complete 90-run atlas (`atlas_holdout_ab.md`): 814 polymorphic
candidates selected in discovery partition A (42 usable studies), of which
590 (72.5%) meet the same rule in held-out partition B (39 usable studies).
The frozen A-partition negative controls were also re-run unchanged on the
merged A atlas (`atlas_negative_controls_A.md`): same 814 polymorphic windows
as the pilot, permutation p = 0.002 (lower tail), and no resistance-panel
enrichment (matched-null p = 0.52, Holm 1.0).

## `sc5314/`

The real-data build of *C. albicans* SC5314 (`SRR1635038`) described in the
main README. `sc5314-build.log` records the run: 25.8x mean depth, 85,217 raw
variant calls, 79,677 PASS, and 37,756 records carrying a consequence.

## `truth_report_expanded.md`, `truth_report_expanded.json`

Same evaluator as `truth_report_complete`, with the expanded
`data/truth_set.tsv` (63 rows: the original 14, 34 Ford LOH-map
chromosome-presence labels, one Scott *ERG251* label, 8 evaluable Ford
variant labels for patients 42/1/14, and 6 pending Coste et al. 2007
*ERG11* labels) run over all 42 cohort VCF directories plus SC5314.
Result: 56 evaluated, 7 skipped (Scott SRR33436583 and the six Coste
runs, which have no VCF in the repository yet; pending labels
contribute nothing to any interval). Variant labels now evaluate
14 combinations (TP/FP/FN/TN 7/0/1/6; precision 1.00, Wilson 95% CI
0.65–1.00 on n=7; recall 0.875, CI 0.53–0.98 on n=8; F1 0.933),
up from six labels at 2/0/0/4 (CIs 0.34–1.00). The FN is ERG11 V437I
in resistant SRR1554289, where FungAMR's fluconazole records
conflict and the drug-scoped rule abstains; the conflicts-ignored
ablation scores 8/3/0/3. Denominators remain single-digit, so the
report carries a small-n caution and orthogonal concordance is
never reported as accuracy. LOH labels remain isolate-level, not
variant labels. All 34 Ford-positive `loh_chr3`/`loh_chr5` labels
are exact. Only positives are labelled for LOH, by design: Ford's
map lists LOH *events* relative to each series progenitor, so an
unlisted chromosome does not assert an absent tract (under an
earlier both-polarity version, every one of the 36 disagreements was
expected=0/actual=1 — shared background tracts correctly called by the
absolute scan). See `examples/build_ford_loh_truth.py` and
`examples/build_variant_truth_expansion.py`.

## Scott et al. 2026 replication (`scott_bulk_replication.*`)

`examples/build_scott2026_manifest.py` builds `data/scott2026_cohort.tsv`
(101 isolates, 55 cases) from Supplementary Table S1;
`data/validation/scott_replication_protocol.md` pre-registers the per-variant
buffering-vs-SMG analysis before any mycoamr run on a Scott isolate
(calling pending; the manifest and protocol are the completed parts).
`examples/scott_bulk_replication.py` recomputes Scott et al.'s bulk
heterozygosity-vs-SMG correlations from their published values: Chr1
Pearson r = -0.251 (published -0.25), genome-wide rho = -0.077,
p = 0.48 (n = 87 excluding isolate 120). Fluconazole MIC50 is 0.5 mg/L
for 100/101 isolates, so no MIC endpoint exists in this cohort; SMG
(tolerance) is the replication phenotype, kept separate from MIC.

## `fungar_benchmark.md`, `fungar_benchmark.json`

`examples/fungar_benchmark_report.py` aggregates the saved eight-isolate
FUNGAR comparison under `fungar_benchmark_protocol.md` (SHA-256 recorded
in the report). Pooled concordance: 39 of 43 FUNGAR loci shared, 4
FUNGAR-only, 8 mycoamr-only in FUNGAR-reported genes. Accuracy is
reported only on the four labelled locus-isolate combinations (both
tools TP2/TN2), with no general performance claim for either tool.

## `trans_search.md`, `trans_search.json`

`examples/search_trans_cases.py` scanned 43 unique local isolates
(42 Ford cohort + SC5314, phased rewrites preferred): 7 compound-
heterozygous panel genes resolved cis, 178 unresolved, **0 trans**.
Prediction 2 therefore remains untested rather than refuted; closing it
needs long-read-phased data, on which this script can be re-run as-is.

## Plan hash mismatch after 2026-12-15 (expected, not tampering)

`cohort_buffering.md` records plan SHA-256 `ad8eb5fe…`, which was the plan as
it stood when that report was generated. `ANALYSIS_PLAN.md` on disk now
hashes to `8703d143…`, because v1.5 and v1.6 were appended on 2026-12-15:
the matched-substitution zygosity endpoint and the two verified McTaggart
series. **A reader verifying the recorded hash against the current plan will
see a mismatch, and should.** The mechanism is working as intended — it
detects any divergence, including a legitimate one.

What the mismatch does *not* mean is that the reported results were produced
under a different plan than the one they claim. Both additions were committed
*before* the isolates they govern were downloaded, which git shows and which
was verified by absence at the time:

- v1.5 governs 26 isolates from PRJNA689765, PRJNA664290 and PRJNA613282,
  none of which had been called.
- v1.6 governs the 4 McTaggart runs, likewise uncalled, and deliberately does
  **not** touch `data/ford2015_cohort.tsv`, so the Ford-only primary endpoint
  stays reproducible from its original manifest.

Neither addition changes any analysis in the existing report. Reports will be
regenerated against the v1.6 plan once the new VCFs exist, at which point the
recorded hash becomes `8703d143…` and matches again.

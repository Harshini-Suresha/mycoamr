# Atlas negative-control protocol (frozen 2026-12-14)

This protocol was written after the 42-run pilot and the 64-run partial merge
of kernel A and kernel B, and **before** any kernel-B continuation output was
read. The same two controls are re-run unchanged on the frozen discovery
partition A once it is complete. Partition B is never used to choose a
threshold, a match, or a statistic.

## Inputs

- Per-run window table from the atlas (`run`, `study`, `contig`, `start`,
  `end`, `covered_bp`, `het`, `hom`, `loh`). Pilot file:
  `atlas_windows.tsv.gz`.
- Reference annotation `data/reference/calb.gff`, gene features only.
- Resistance panel: the 14 genes of
  `mycoamr.panels.CANDIDA_ALBICANS` (`ERG11`, `ERG3`, `ERG251`, `ERG6`,
  `TAC1`, `MRR1`, `UPC2`, `CDR1`, `CDR2`, `MDR1`, `FKS1`, `FUR1`, `FCY1`,
  `FCY2`). GFF gene names are canonicalised with
  `mycoamr.panels.canonical_gene` so that, for example, `GSC1` resolves to
  `FKS1`.
- Windows are one per run in the per-run table; a missing window for a run
  is treated as unassessed, never as LOH or as a non-LOH observation.

## Control 1 — recurrence label permutation

Question: is the number of recurrently polymorphic LOH windows larger than
expected from each run's overall LOH burden alone?

- A window is **polymorphic** when it is assessed in at least 3 runs, has
  LOH in at least 2 runs, and is non-LOH in at least 2 runs (the held-out
  rule already fixed in `examples/heldout_atlas_validation.py`).
- Statistic: the count of polymorphic windows across the union of windows.
- Null: within each run independently, permute the LOH labels among that
  run's assessed windows. This fixes each run's assessed window set and its
  number of LOH windows, so per-run LOH burden is unchanged; only the
  positions of the labels move.
- `B = 1000` permutations, `seed = 20261214`, one-sided
  `p = (1 + #{K* >= K}) / (1 + B)`.

## Control 2 — resistance-panel window enrichment

Question: do recurrent windows overlapping resistance-panel genes have a
higher LOH rate than windows elsewhere in the genome with the same coverage
and chromosome?

- Analysis set: recurrent windows, defined as `n_runs >= 5` (the atlas merge
  rule). Panel windows are those overlapping at least one panel-gene GFF
  interval by >= 1 bp; windows overlapping no panel gene are eligible
  donors.
- Statistic A: weighted LOH rate difference
  `rate(panel) - rate(all non-panel recurrent windows)`, where rate is
  `sum(n_loh) / sum(n_runs)`.
- Statistic B: number of polymorphic panel windows under the Control 1 rule.
- Null: for each panel window, draw one donor with replacement from
  non-panel recurrent windows on the **same chromosome** with the **exact
  same `n_runs`**. If a stratum is empty, widen to same chromosome with
  `|n_runs difference| <= 1`, then to same chromosome; if still empty, skip
  the stratum and report it. Each draw defines a surrogate panel set of the
  same size; its weighted LOH rate and polymorphic count are compared with
  the observed panel set.
- `B = 1000` matched draws, `seed = 20261214`, one-sided
  `p = (1 + #{null >= observed}) / (1 + B)` for each statistic. The two
  p-values are Holm-adjusted as a family of two.

The cohort-level locus test (`Prediction 3` in
`data/validation/cohort_recovered_batches_1_to_3.md`, within-chromosome
matched positions at resistance-direction variant calls) is reported
separately and is not replaced by these window-level controls.

## Amendment 2026-12-14 (after pilot run, before B continuation outputs read)

The pilot run of Control 1 gave 814 observed polymorphic windows against a
null mean of 1367. The mismatch is in the lower tail, not the upper tail: a
one-sided upper-tail p of 1.0 would hide that the exchangeability null is
strongly rejected. The statistic and the permutation are unchanged; the
reported p for Control 1 is now two-sided,
`p = min(1, 2 * min(p_upper, p_lower))`, with `p_upper` and `p_lower`
reported beside it. Direction is read as: lower tail = LOH labels are more
spatially concentrated than random placement; upper tail = recurrence is
more diffuse than random placement. This amendment was made before any
kernel-B continuation output was read. Control 2 is unchanged.

## Amendment 2026-12-15 (sensitivity analyses after the frozen B=1000 A-rerun)

The frozen primary analysis is unchanged: `B = 1000`, `seed = 20261214`, the
two-sided Control 1 p-value of the 2026-12-14 amendment above, and Control 2
with Holm adjustment across its two statistics. Its partition-A rerun
(`atlas_negative_controls_A.md` / `atlas_negative_controls_A.json`: Control 1
two-sided p = 0.0020, lower-tail p = 0.0010; Control 2 panel LOH-rate
one-sided p = 0.5245, Holm 1.0000) remains the primary record and is not
replaced by anything below. This amendment was added on 2026-12-15, after
that B=1000 A-rerun was complete; it changes no statistic, threshold, match,
or interpretation rule, and partition B is not used.

- **Permutation count (sensitivity).** Both controls are re-run on partition
  A with `B = 10,000` at the same `seed = 20261214`, everything else
  unchanged. This improves the one-sided p-value increment from
  `1/(1000+1)` to `1/(10000+1)` (approximately 0.001 to 0.0001; the
  two-sided Control 1 minimum is correspondingly 0.002 to 0.0002). Outputs:
  `atlas_negative_controls_A10k.md` / `atlas_negative_controls_A10k.json`.
- **Coverage-quartile stratification (sensitivity).** Added 2026-12-15,
  after the frozen B=1000 A-rerun. Run `--qc data/atlas_merged/run_qc_A.tsv
  --stratify-coverage-quartiles`. Usable runs are those in the atlas windows
  file with `genome_coverage >= 0.90` in the QC table (on A: 42 of the 45
  logged runs; the QC table lists all logged runs, the windows file only
  usable runs, and the two agree on the usable set). Runs are sorted by
  `(genome_coverage, run)` — run id is the deterministic tie-breaker — and
  split into four contiguous rank quartiles whose sizes differ by at most
  one, remainder to earlier quartiles (on A: Q1–Q4 = 11/11/10/10 runs).
  - Control 1 is also computed within each quartile subset: the polymorphic
    statistic is recomputed on that subset's runs and window union, and LOH
    labels are permuted within runs of the subset only
    (`B = 10,000`, seeds `seed+101`..`seed+104` for Q1..Q4), reporting
    per-quartile observed, null mean, and two-sided/lower/upper p.
  - A stratified combined Control 1 is also reported: the full-set statistic
    with LOH labels permuted within each run, runs iterated in Q1..Q4 block
    order (`B = 10,000`, `seed+200`). Labels never cross a run or quartile
    boundary. Because the primary permuter is already within-run, this null
    has the same distribution in principle as the primary; it differs only
    in RNG stream/order and is an explicit per-quartile-preserving check,
    not a new statistic.
  - Control 2 per quartile is descriptive only: panel/non-panel window
    classification is fixed from the full recurrent set
    (`n_runs >= 5` on A, GFF panel overlap), only the run subset changes,
    and the per-quartile weighted LOH rates
    `sum(n_loh)/sum(n_runs)` are reported with no new test.
  Outputs: `atlas_negative_controls_A10k_stratified.md` /
  `atlas_negative_controls_A10k_stratified.json`, which also contain the
  unstratified 10,000-permutation primary-controls-at-10k results.

## Amendment 2026-12-15 (GC/gene-density/mappability-matched sensitivity)

Added 2026-12-15, after the frozen B=1000 primary and the B=10,000
coverage-quartile sensitivity above, in response to the stated limit that
the primary matched null does not control GC, gene density or fine-scale
mappability and that windows are not independent. Nothing above changes:
the primary controls, their seeds, and their outputs remain the primary
record. Run with `--gc-matched --fasta data/reference/calb.fa` (optionally
together with `--qc data/atlas_merged/run_qc_A.tsv
--stratify-coverage-quartiles`). Outputs:
`atlas_negative_controls_A10k_stratified_gc_matched.md` /
`.json` at the same `B = 10,000`, `seed = 20261214`.

- **Window features.** For every atlas window: GC fraction over A/C/G/T
  bases of `data/reference/calb.fa`; gene density as the count of GFF
  `gene` features overlapping the window in `data/reference/calb.gff`
  (gene-bp fraction also reported); and a sequence-derived mappability
  proxy, the fraction of valid 20-mer starts in the window whose 20-mer
  occurs exactly once in the reference (a proxy, not aligner/GEM
  mappability). Mean `covered_bp`/length across assessed runs is reported
  descriptively only and is never a matching covariate. Bins are value
  quantiles over the relevant window set with duplicate edges removed
  (heavily tied covariates such as gene count may give fewer bins);
  windows with an undefined covariate form their own bin.
- **Control 1 covariate-matched (new statistic-preserving null).** LOH
  labels are permuted within each run and within each (GC, gene-count,
  unique-kmer) tercile stratum, fixing per-run and per-stratum LOH
  counts (`seed+300`). A recurrence pattern explained by GC-rich,
  gene-dense or low-mappability windows survives this null.
- **Control 1 block permutation (dependence sensitivity).** Assessed
  windows are partitioned per run and chromosome, in coordinate order,
  into contiguous blocks of 5 assessed windows; block LOH counts are
  shuffled among same-size blocks and re-placed at random within the
  block (`seed+400`, `--block-size`). This preserves per-run burden and
  tract clustering up to 5 windows (~50 kb), addressing window
  non-independence; longer tract structure is not preserved.
- **Control 2 GC-matched.** Donor tiers widen from the fully matched
  stratum in this order: (chromosome, exact `n_runs`, exact window
  length, GC/gene-count/unique-kmer quartiles) ->
  `exact_no_mappability` -> `exact_no_gene_density` -> `exact_gc_only`
  (chromosome, exact `n_runs`, exact length, GC quartile) -> `exact`
  (chromosome, exact `n_runs`, the primary tier) -> `adjacent_runs_gc`
  (chromosome, `|n_runs difference| <= 1`, GC quartile) ->
  `adjacent_runs` -> `same_contig` -> skipped. Tier counts are reported
  (`seed+300`, reported as `seed+301`). Statistics, Holm family and
  one-sided direction are unchanged from Control 2 above.
- Remaining limits: fine-scale aligner mappability, tracts longer than
  one block, and local coverage correlation are still uncontrolled; the
  covariate and block analyses are sensitivities, not replacements for
  the primary record.

## Amendment 2026-12-15 (full-atlas descriptive run, after the A/B holdout)

Added 2026-12-15 at the author's request, after the frozen partition-A
primary, the B=10,000 partition-A sensitivity, and the A/B holdout analysis
were complete. Nothing above changes: the frozen B=1,000 partition-A primary
(`atlas_negative_controls_A.md` / `.json`) remains the primary record, and
the B=10,000 partition-A run (`atlas_negative_controls_A10k.md` / `.json`,
also `atlas_negative_controls.md` / `.json` on the 42-run pilot copy of the
same partition-A runs) remains a sensitivity. Both controls are re-run
unchanged (same statistics, matching rules and seeds) on the merged
full atlas `data/atlas_merged/atlas_windows.tsv.gz` (81 usable runs:
partition A 42 + partition B 39): `B = 1,000`, `seed = 20261214`
(`atlas_negative_controls_full.md` / `.json`), and a `B = 10,000`
sensitivity at the same seed (`atlas_negative_controls_full10k.md` /
`.json`). This full-atlas run is post hoc and descriptive only: partition B
was already used in the frozen held-out analysis, so it does not replace
the partition-A primary, does not replace held-out replication, and is not
used to choose any threshold, match or statistic. Interpretation rules
below are unchanged.

## Interpretation rule and limits

- Control 1 rejects "per-run burden alone explains recurrence" when its
  one-sided p < 0.05.
- Control 2 supports a panel-enrichment claim only when the LOH-rate
  difference has Holm-adjusted p < 0.05. Otherwise the atlas reports
  panel-window overlap descriptively, without an enrichment claim.
- Both controls are computed on windows, which are not independent; the
  matched null matches chromosome, `n_runs` and window length but not GC,
  gene density or fine-scale mappability. The permutation null preserves
  per-run LOH counts but not local coverage correlation. These limits are
  stated with every result.

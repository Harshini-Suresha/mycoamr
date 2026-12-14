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

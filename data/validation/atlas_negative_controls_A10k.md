# Atlas negative controls

Protocol: `data/validation/atlas_negative_controls_protocol.md` (SHA-256 `41be1571618611a9b17b782d5a0ff7a0fe5667cd47bb9212c842714ff32a357e`)

- Input atlas: `data/atlas_merged/atlas_A.windows.tsv.gz` (SHA-256 `0b874ed34cb443ccef89cd7afea35ec40b310bd65cb929887aa133b4f3f3c482`)
- Runs: 42; windows: 1,432; polymorphic windows: 814
- Permutations: 10,000; seed: 20261214

## Control 1 — recurrence label permutation

- Observed polymorphic windows: 814
- Null mean: 1366.9; median: 1367.0; 95th percentile: 1,379
- Observed / null mean: 0.60
- Two-sided permutation p = 0.0002 (upper 1.0000; lower 0.0001)
- Direction: lower tail (spatial concentration)

## Control 2 — resistance-panel window enrichment

- Panel genes in annotation: CDR1, CDR2, ERG11, ERG251, ERG3, ERG6, FCY1, FCY2, FKS1, FUR1, MDR1, MRR1, TAC1, UPC2
- Panel windows: 19 of 1,432 recurrent windows
- Weighted LOH rate, panel: 12.44%; non-panel: 10.60%; difference: 0.0183
- Matched-null mean difference: 0.0217; one-sided p = 0.5396 (Holm 1.0000)
- Polymorphic panel windows: 12; matched-null mean: 11.81; p = 0.5722 (Holm 1.0000)
- Matching: 19 exact `(chromosome, n_runs)`, 0 adjacent-run, 0 same-chromosome, 0 skipped

## Limits

Windows are not independent; the matched null controls chromosome, `n_runs` and window length but not GC, gene density or fine-scale mappability, and the label permutation fixes per-run LOH counts but not local coverage correlation. The cohort-level matched-position test for resistance variants (Prediction 3) is separate and is not replaced by these controls.

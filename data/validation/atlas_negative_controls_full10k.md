# Atlas negative controls

Protocol: `data/validation/atlas_negative_controls_protocol.md` (SHA-256 `e1aed4ea74491f30eb50188b0aa1619299ed20c4162825d4db6dbf05e27e20b3`)

- Input atlas: `data/atlas_merged/atlas_windows.tsv.gz` (SHA-256 `9f1843e1c4f0fb92e02ed8cd24954a9ce58764b138cfdc7e8598fab62051a579`)
- Runs: 81; windows: 1,432; polymorphic windows: 998
- Permutations: 10,000; seed: 20261214

## Control 1 — recurrence label permutation

- Observed polymorphic windows: 998
- Null mean: 1430.9; median: 1431.0; 95th percentile: 1,432
- Observed / null mean: 0.70
- Two-sided permutation p = 0.0002 (upper 1.0000; lower 0.0001)
- Direction: lower tail (spatial concentration)

## Control 2 — resistance-panel window enrichment

- Panel genes in annotation: CDR1, CDR2, ERG11, ERG251, ERG3, ERG6, FCY1, FCY2, FKS1, FUR1, MDR1, MRR1, TAC1, UPC2
- Panel windows: 19 of 1,432 recurrent windows
- Weighted LOH rate, panel: 11.97%; non-panel: 10.84%; difference: 0.0113
- Matched-null mean difference: 0.0209; one-sided p = 0.6084 (Holm 1.0000)
- Polymorphic panel windows: 14; matched-null mean: 13.84; p = 0.5844 (Holm 1.0000)
- Matching: 19 exact `(chromosome, n_runs)`, 0 adjacent-run, 0 same-chromosome, 0 skipped

## Limits

Windows are not independent; the matched null controls chromosome, `n_runs` and window length but not GC, gene density or fine-scale mappability, and the label permutation fixes per-run LOH counts but not local coverage correlation. The cohort-level matched-position test for resistance variants (Prediction 3) is separate and is not replaced by these controls.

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

## Coverage-quartile stratification (sensitivity)

Sensitivity stratification (2026-12-15 amendment; frozen B=1000 primary unchanged): usable atlas runs (genome_coverage >= 0.90 in the QC table) are assigned to quartiles by rank of genome_coverage, sorting by (genome_coverage, run) with run id as deterministic tie-breaker and splitting into four contiguous blocks whose sizes differ by at most one (remainder to earlier quartiles). Control 1 per quartile recomputes the polymorphic statistic on that subset's runs/windows and permutes LOH labels within runs of the subset only (seeds seed+101..seed+104 for Q1..Q4). The stratified combined Control 1 keeps the full-set statistic and permutes labels within each run in Q1..Q4 block order (seed+200); labels never cross run or quartile boundaries, so its null distribution is in principle the same as the primary within-run permuter (only RNG stream/order differs). Control 2 per-quartile rates are descriptive only: window classification (recurrent, panel overlap) is fixed from the full set and only the run subset changes; no per-quartile test is performed.

- QC input: `data/atlas_merged/run_qc_A.tsv` (SHA-256 `338e729c9dec401a3c898d842426f0c21baba43d2cdc67592f3f328c003d513c`); usable runs have genome_coverage >= 0.90
- Seeds: primary Control 1 uses the run seed; per-quartile Control 1 uses seed+101..seed+104 for Q1..Q4; the stratified combined Control 1 uses seed+200; Control 2 uses seed+1 as reported in its own section.
- Stratified combined Control 1 method: LOH labels permuted within each run (per-run LOH counts fixed), runs iterated in Q1-Q4 quartile blocks; labels never cross run or quartile boundaries. Statistic is the combined full-set polymorphic count, so the null distribution is the same in principle as the primary within-run permuter; only the RNG stream/order differs.
- Stratified combined Control 1: observed 814; null mean 1366.9; two-sided p = 0.0002 (upper 1.0000; lower 0.0001); seed: 20261414

Per-quartile Control 1 (statistic recomputed within each quartile subset):

| quartile | runs | coverage range | windows | observed polymorphic | null mean | two-sided p | lower p | upper p | seed |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| Q1 | 11 | 0.9237--0.9910 | 1,432 | 239 | 219.8 | 0.0250 | 0.9908 | 0.0125 | 20261315 |
| Q2 | 11 | 0.9924--0.9957 | 1,432 | 503 | 574.5 | 0.0002 | 0.0001 | 1.0000 | 20261316 |
| Q3 | 10 | 0.9957--0.9972 | 1,432 | 270 | 236.1 | 0.0004 | 1.0000 | 0.0002 | 20261317 |
| Q4 | 10 | 0.9976--1.0000 | 1,432 | 257 | 712.1 | 0.0002 | 0.0001 | 1.0000 | 20261318 |

Per-quartile Control 2 weighted LOH rates (descriptive only; window classification fixed from the full recurrent set, no new test):

| quartile | panel rate (loh/assessed) | non-panel rate (loh/assessed) | delta | panel windows assessed | non-panel windows assessed |
|---|---|---|---:|---:|---:|
| Q1 | 12.56% (26/207) | 6.58% (992/15,086) | 0.0598 | 19 | 1,413 |
| Q2 | 11.48% (24/209) | 12.40% (1,916/15,449) | -0.0092 | 19 | 1,413 |
| Q3 | 8.95% (17/190) | 7.46% (1,050/14,075) | 0.0149 | 19 | 1,413 |
| Q4 | 16.84% (32/190) | 16.07% (2,269/14,122) | 0.0077 | 19 | 1,413 |

Quartile run membership (coverage-sorted, run-id tie-break; full run lists are in the JSON output):

- Q1: 11 runs, coverage 0.9237--0.9910
- Q2: 11 runs, coverage 0.9924--0.9957
- Q3: 10 runs, coverage 0.9957--0.9972
- Q4: 10 runs, coverage 0.9976--1.0000

## Limits

Windows are not independent; the matched null controls chromosome, `n_runs` and window length but not GC, gene density or fine-scale mappability, and the label permutation fixes per-run LOH counts but not local coverage correlation. The cohort-level matched-position test for resistance variants (Prediction 3) is separate and is not replaced by these controls.

# Atlas negative controls

Protocol: `data/validation/atlas_negative_controls_protocol.md` (SHA-256 `e1aed4ea74491f30eb50188b0aa1619299ed20c4162825d4db6dbf05e27e20b3`)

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

- QC input: `data/atlas_merged/run_qc_A.tsv` (SHA-256 `7aaf6215ae93286cfa8c195afcf6e70038f992ad06bfe05e1f42d9cd11e6c35f`); usable runs have genome_coverage >= 0.90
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

## GC/gene-density/mappability-matched sensitivity

Sensitivity analyses (2026-12-15 amendment; frozen primary unchanged) matching on GC fraction, gene density (GFF gene count overlapping the window) and a sequence-derived mappability proxy (fraction of singleton 20-mers, not aligner mappability), computed from the reference FASTA and GFF over the atlas window universe. Control 1 covariate-matched: LOH labels permuted within each run and within each (GC, gene-count, unique-kmer) tercile stratum (seed+300). Control 1 block permutation: contiguous blocks of 10 assessed windows per run/chromosome have their LOH counts shuffled among same-size blocks and re-placed within the block (seed+400), preserving short tracts because windows are not independent; block sizes 3 and 10 windows (seed+401/+402) are reported as a sensitivity to that choice. Control 1 circular shift: LOH labels rotated by a random offset within each run and chromosome (seed+500), preserving tract lengths and spacing exactly (one wrap seam per run-by-chromosome) with no arbitrary block size. Control 2 GC-matched: donor tiers add exact window length and covariate quartiles to the primary (chromosome, n_runs) match, widening exact_covariates -> exact_no_mappability -> exact_no_gene_density -> exact_gc_only -> exact -> adjacent_runs_gc -> adjacent_runs -> same_contig -> skipped (seed+300, reported as seed+301). Mean covered_bp fraction is reported descriptively only and is never a matching covariate.

- FASTA input: `data/reference/calb.fa` (SHA-256 `9f067c1baa920a90179c8addc517bad246b55acac94701b08e13872bb1f65e91`); unique-kmer size k = 20; block size = 10 windows
- Control 1 covariate-matched: observed 814; null mean 1254.6; two-sided p = 0.0002 (upper 1.0000; lower 0.0001); seed: 20261514
- Control 1 block permutation: observed 814; null mean 1209.7; two-sided p = 0.0002 (upper 1.0000; lower 0.0001); seed: 20261614
- Control 1 block-size sensitivity: block 3: null mean 1225.4, two-sided p = 0.0002 (seed 20261615); block 10: null mean 1209.8, two-sided p = 0.0002 (seed 20261616)
- Control 1 circular shift: observed 814; null mean 1226.2; two-sided p = 0.0002 (upper 1.0000; lower 0.0001); seed: 20261714
- Control 1 covariate-matched strata: 27.0 strata/run, median size 42.0, movable fraction 1.000
- Control 2 GC-matched: weighted LOH rate difference 0.0183; matched-null mean 0.0279; one-sided p = 0.6694 (Holm 1.0000); polymorphic p = 0.7433 (Holm 1.0000); seed: 20261515
- Control 2 GC-matched matching tiers: exact_covariates 18, exact_no_mappability 1, exact_no_gene_density 0, exact_gc_only 0, exact 0, adjacent_runs_gc 0, adjacent_runs 0, same_contig 0, skipped 0
- Control 2 covariate balance (SMD, panel vs matched donor pools; donor-pool mean weights each panel window equally): gc_fraction -0.233, gene_count -0.056, unique_kmer_fraction -0.707, gene_bp_fraction 0.233

Window covariates over recurrent windows (panel vs non-panel means are descriptive):

| covariate | min | median | max | panel mean | non-panel mean | SMD (panel vs non-panel) |
|---|---:|---:|---:|---:|---:|---:|
| gc_fraction | 0.2465 | 0.3345 | 0.4601 | 0.3286 | 0.3348 | -0.216 |
| gene_count | 0.0000 | 5.0000 | 12.0000 | 5.1053 | 4.9965 | 0.059 |
| gene_bp_fraction | 0.0000 | 0.6634 | 1.0000 | 0.6710 | 0.6304 | 0.220 |
| unique_kmer_fraction | 0.0964 | 0.9947 | 1.0000 | 0.9761 | 0.9751 | 0.011 |
| mean_covered_fraction | 0.8380 | 0.9917 | 0.9994 | 0.9879 | 0.9863 | 0.107 |

## Limits

Windows are not independent; the circular-shift sensitivity preserves tract lengths and spacing exactly (one wrap seam per run-by-chromosome) and the block-permutation sensitivity preserves tracts of up to 10 consecutive windows (3/10-window sensitivities agree), and the matched sensitivity additionally stratifies on GC, gene density and unique-kmer mappability (a sequence proxy, not aligner mappability). Fine-scale aligner mappability and local coverage correlation remain uncontrolled. The cohort-level matched-position test for resistance variants (Prediction 3) is separate and is not replaced by these controls.

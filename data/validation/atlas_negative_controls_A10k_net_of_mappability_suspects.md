# Atlas negative controls

Protocol: `data/validation/atlas_negative_controls_protocol.md` (SHA-256 `e1aed4ea74491f30eb50188b0aa1619299ed20c4162825d4db6dbf05e27e20b3`)

- Input atlas: `data/validation/atlas_A_net_of_mappability_suspects.windows.tsv.gz` (SHA-256 `6058caedea859b86dacb1e2c3ffbbdffed1472a524d8462effae39791ce5d7a0`)
- Runs: 42; windows: 1,405; polymorphic windows: 787
- Permutations: 10,000; seed: 20261214

## Control 1 — recurrence label permutation

- Observed polymorphic windows: 787
- Null mean: 1308.7; median: 1309.0; 95th percentile: 1,322
- Observed / null mean: 0.60
- Two-sided permutation p = 0.0002 (upper 1.0000; lower 0.0001)
- Direction: lower tail (spatial concentration)

## Control 2 — resistance-panel window enrichment

- Panel genes in annotation: CDR1, CDR2, ERG11, ERG251, ERG3, ERG6, FCY1, FCY2, FKS1, FUR1, MDR1, MRR1, TAC1, UPC2
- Panel windows: 19 of 1,405 recurrent windows
- Weighted LOH rate, panel: 12.44%; non-panel: 9.54%; difference: 0.0290
- Matched-null mean difference: 0.0323; one-sided p = 0.5396 (Holm 1.0000)
- Polymorphic panel windows: 12; matched-null mean: 11.81; p = 0.5722 (Holm 1.0000)
- Matching: 19 exact `(chromosome, n_runs)`, 0 adjacent-run, 0 same-chromosome, 0 skipped

## GC/gene-density/mappability-matched sensitivity

Sensitivity analyses (2026-12-15 amendment; frozen primary unchanged) matching on GC fraction, gene density (GFF gene count overlapping the window) and a sequence-derived mappability proxy (fraction of singleton 20-mers, not aligner mappability), computed from the reference FASTA and GFF over the atlas window universe. Control 1 covariate-matched: LOH labels permuted within each run and within each (GC, gene-count, unique-kmer) tercile stratum (seed+300). Control 1 block permutation: contiguous blocks of 5 assessed windows per run/chromosome have their LOH counts shuffled among same-size blocks and re-placed within the block (seed+400), preserving short tracts because windows are not independent; block sizes 3 and 10 windows (seed+401/+402) are reported as a sensitivity to that choice. Control 1 circular shift: LOH labels rotated by a random offset within each run and chromosome (seed+500), preserving tract lengths and spacing exactly (one wrap seam per run-by-chromosome) with no arbitrary block size. Control 2 GC-matched: donor tiers add exact window length and covariate quartiles to the primary (chromosome, n_runs) match, widening exact_covariates -> exact_no_mappability -> exact_no_gene_density -> exact_gc_only -> exact -> adjacent_runs_gc -> adjacent_runs -> same_contig -> skipped (seed+300, reported as seed+301). Mean covered_bp fraction is reported descriptively only and is never a matching covariate.

- FASTA input: `data/reference/calb.fa` (SHA-256 `9f067c1baa920a90179c8addc517bad246b55acac94701b08e13872bb1f65e91`); unique-kmer size k = 20; block size = 5 windows
- Control 1 covariate-matched: observed 787; null mean 1196.8; two-sided p = 0.0002 (upper 1.0000; lower 0.0001); seed: 20261514
- Control 1 block permutation: observed 787; null mean 1185.7; two-sided p = 0.0002 (upper 1.0000; lower 0.0001); seed: 20261614
- Control 1 block-size sensitivity: block 3: null mean 1189.6, two-sided p = 0.0002 (seed 20261615); block 10: null mean 1173.8, two-sided p = 0.0002 (seed 20261616)
- Control 1 circular shift: observed 787; null mean 1190.6; two-sided p = 0.0002 (upper 1.0000; lower 0.0001); seed: 20261714
- Control 1 covariate-matched strata: 27.0 strata/run, median size 42.0, movable fraction 1.000
- Control 2 GC-matched: weighted LOH rate difference 0.0290; matched-null mean 0.0389; one-sided p = 0.6827 (Holm 1.0000); polymorphic p = 0.7790 (Holm 1.0000); seed: 20261515
- Control 2 GC-matched matching tiers: exact_covariates 18, exact_no_mappability 1, exact_no_gene_density 0, exact_gc_only 0, exact 0, adjacent_runs_gc 0, adjacent_runs 0, same_contig 0, skipped 0
- Control 2 covariate balance (SMD, panel vs matched donor pools; donor-pool mean weights each panel window equally): gc_fraction -0.259, gene_count -0.089, unique_kmer_fraction -0.721, gene_bp_fraction 0.219

Window covariates over recurrent windows (panel vs non-panel means are descriptive):

| covariate | min | median | max | panel mean | non-panel mean | SMD (panel vs non-panel) |
|---|---:|---:|---:|---:|---:|---:|
| gc_fraction | 0.2465 | 0.3346 | 0.4601 | 0.3286 | 0.3346 | -0.209 |
| gene_count | 0.0000 | 5.0000 | 12.0000 | 5.1053 | 4.9899 | 0.063 |
| gene_bp_fraction | 0.0000 | 0.6623 | 1.0000 | 0.6710 | 0.6298 | 0.223 |
| unique_kmer_fraction | 0.0964 | 0.9947 | 1.0000 | 0.9761 | 0.9749 | 0.015 |
| mean_covered_fraction | 0.8380 | 0.9916 | 0.9994 | 0.9879 | 0.9862 | 0.116 |

## Limits

Windows are not independent; the circular-shift sensitivity preserves tract lengths and spacing exactly (one wrap seam per run-by-chromosome) and the block-permutation sensitivity preserves tracts of up to 5 consecutive windows (3/10-window sensitivities agree), and the matched sensitivity additionally stratifies on GC, gene density and unique-kmer mappability (a sequence proxy, not aligner mappability). Fine-scale aligner mappability and local coverage correlation remain uncontrolled. The cohort-level matched-position test for resistance variants (Prediction 3) is separate and is not replaced by these controls.

# Feature coincidence of concentrated LOH windows

Post hoc and descriptive: the classes and the direction were chosen after the concentration result was seen. Not a registered test.

- Input atlas: `data/validation/atlas_A_plus_expansion.windows.tsv.gz` (SHA-256 `a609455c63c831e4a6afe6c14fcfa518638568b5e6969b21fb7d36b63395c34a`)
- Annotation: `data/reference/calb.gff` (SHA-256 `18c30038a4bac1aec2af44c6889aaf538e8e783dc40a4e9e24b678850e72abac`)
- Reference FASTA: `data/reference/calb.fa` (SHA-256 `9f067c1baa920a90179c8addc517bad246b55acac94701b08e13872bb1f65e91`)
- Runs: 130; recurrent windows: 1,432; polymorphic (concentrated) windows: 1,079
- Primary null: within-contig circular shift of (polymorphic label, LOH count, assessed count), one independent offset per contig; 10,000 permutations, seed 20261221
- Matched null: shuffle of the same vector within (contig, unique-20-mer tercile, GC tercile) strata (3 bins each); 72 strata, median size 18, min 1, movable fraction 1.00
- Coverage-matched null: shuffle within (contig, unique-20-mer tercile, GC tercile, covered-fraction tercile) strata; 182 strata, median size 5, min 1, movable fraction 0.98

## Feature classes

| class | intervals | annotated bp | windows overlapping | of universe |
|---|---:|---:|---:|---:|
| centromere | 8 | 26,782 | 11 | 0.8% |
| major_repeat_sequence | 11 | 114,723 | 23 | 1.6% |
| ltr | 127 | 45,171 | 117 | 8.2% |
| mge | 12 | 53,591 | 15 | 1.0% |

Derived classes (not GFF annotation):

- `any_annotated_feature`: union of the annotated GFF classes; 151 of 1,432 recurrent windows overlap it.
- `mappability_suspect`: 32 windows withheld as mappability-suspect in `data/validation/atlas_A_plus_expansion_mappability_suspect_windows.tsv` (unmappable repeat array, not biology); 32 of 1,432 recurrent windows overlap it.
- `subtelomere_50kb`: first and last 50,000 bp of each FASTA contig (telomere-proximal; derived, not annotated); 88 of 1,432 recurrent windows overlap it.

## Coincidence with concentrated windows, primary null

Observed: polymorphic windows overlapping the class. Expected: the contig-preserving expectation. p is two-sided; the direction column reads the tail.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 151 | 88 | 113.8 | 0.77 | 0.0002 | 0.0042 | 0.39 | 0.0002 | 0.0042 | depleted |
| centromere | 11 | 8 | 8.2 | 0.97 | 1.0000 | 1.0000 | 1.15 | 0.4518 | 1.0000 | depleted |
| ltr | 117 | 77 | 88.0 | 0.87 | 0.0252 | 0.2772 | 0.88 | 0.0494 | 0.3952 | depleted |
| major_repeat_sequence | 23 | 2 | 17.3 | 0.12 | 0.0002 | 0.0042 | 0.02 | 0.0002 | 0.0042 | depleted |
| mappability_suspect | 32 | 32 | 26.1 | 1.22 | 0.1790 | 1.0000 | 1.22 | 0.1790 | 1.0000 | enriched |
| mge | 15 | 4 | 11.5 | 0.35 | 0.0004 | 0.0060 | 0.38 | 0.0024 | 0.0312 | depleted |
| subtelomere_50kb | 88 | 69 | 66.4 | 1.04 | 0.7679 | 1.0000 | 1.03 | 0.8331 | 1.0000 | enriched |

## Coincidence, mappability- and GC-matched null

Same statistics, with the window vector shuffled within (contig, unique-20-mer tercile, GC tercile) strata. This asks whether a feature result survives matching on the confound that repeat-rich windows cannot be called cleanly.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 151 | 88 | 88.8 | 0.99 | 0.9285 | 1.0000 | 0.52 | 0.0002 | 0.0042 | depleted |
| centromere | 11 | 8 | 8.9 | 0.90 | 0.6427 | 1.0000 | 1.06 | 0.6507 | 1.0000 | depleted |
| ltr | 117 | 77 | 67.4 | 1.14 | 0.0372 | 0.3720 | 1.15 | 0.0388 | 0.3720 | enriched |
| major_repeat_sequence | 23 | 2 | 11.8 | 0.17 | 0.0002 | 0.0042 | 0.03 | 0.0002 | 0.0042 | depleted |
| mappability_suspect | 32 | 32 | 26.0 | 1.23 | 0.0006 | 0.0090 | 1.23 | 0.0006 | 0.0090 | enriched |
| mge | 15 | 4 | 8.8 | 0.45 | 0.0116 | 0.1392 | 0.55 | 0.1040 | 0.8319 | depleted |
| subtelomere_50kb | 88 | 69 | 70.8 | 0.97 | 0.6133 | 1.0000 | 0.97 | 0.3706 | 1.0000 | depleted |

## LOH burden at features

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm | LOH share | window share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 7.84% | 12.69% | -0.0485 | 0.0059 | 0.0002 | 0.0042 | 6.67% | 10.54% |
| centromere | 2.97% | 12.26% | -0.0929 | -0.0067 | 0.0394 | 0.3940 | 0.19% | 0.77% |
| ltr | 9.09% | 12.46% | -0.0337 | 0.0021 | 0.0420 | 0.3940 | 5.97% | 8.17% |
| major_repeat_sequence | 0.68% | 12.37% | -0.1169 | 0.0159 | 0.0002 | 0.0042 | 0.09% | 1.61% |
| mappability_suspect | 68.67% | 10.89% | 0.5778 | 0.0920 | 0.0096 | 0.1152 | 12.66% | 2.23% |
| mge | 6.64% | 12.24% | -0.0560 | 0.0260 | 0.1574 | 1.0000 | 0.50% | 1.05% |
| subtelomere_50kb | 28.07% | 11.16% | 0.1691 | 0.0081 | 0.0014 | 0.0196 | 13.98% | 6.15% |

### LOH burden, matched null

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |
|---|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 7.84% | 12.69% | -0.0485 | -0.0202 | 0.0278 | 0.3058 |
| centromere | 2.97% | 12.26% | -0.0929 | 0.0407 | 0.0008 | 0.0104 |
| ltr | 9.09% | 12.46% | -0.0337 | -0.0249 | 0.5395 | 1.0000 |
| major_repeat_sequence | 0.68% | 12.37% | -0.1169 | -0.0301 | 0.0002 | 0.0042 |
| mappability_suspect | 68.67% | 10.89% | 0.5778 | 0.1227 | 0.0002 | 0.0042 |
| mge | 6.64% | 12.24% | -0.0560 | -0.0146 | 0.3814 | 1.0000 |
| subtelomere_50kb | 28.07% | 11.16% | 0.1691 | 0.0532 | 0.0002 | 0.0042 |

## Coincidence, coverage-inclusive matched null

Same statistics, with covered-fraction tercile added to the matching. Depth and mappability are different things, and this is the null that holds both fixed.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 151 | 88 | 85.5 | 1.03 | 0.6163 | 1.0000 | 0.71 | 0.0120 | 0.1728 | enriched |
| centromere | 11 | 8 | 8.9 | 0.90 | 0.6343 | 1.0000 | 1.04 | 0.4766 | 1.0000 | depleted |
| ltr | 117 | 77 | 68.7 | 1.12 | 0.0378 | 0.4158 | 1.13 | 0.0274 | 0.3288 | enriched |
| major_repeat_sequence | 23 | 2 | 7.3 | 0.27 | 0.0060 | 0.1020 | 0.05 | 0.0008 | 0.0144 | depleted |
| mappability_suspect | 32 | 32 | 28.4 | 1.13 | 0.0108 | 0.1728 | 1.13 | 0.0108 | 0.1728 | enriched |
| mge | 15 | 4 | 6.5 | 0.62 | 0.1682 | 1.0000 | 0.85 | 0.7353 | 1.0000 | depleted |
| subtelomere_50kb | 88 | 69 | 65.0 | 1.06 | 0.0504 | 0.5039 | 1.06 | 0.0506 | 0.5039 | enriched |

### LOH burden, coverage-inclusive matched null

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |
|---|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 7.84% | 12.69% | -0.0485 | -0.0274 | 0.0504 | 0.5039 |
| centromere | 2.97% | 12.26% | -0.0929 | 0.0230 | 0.0004 | 0.0076 |
| ltr | 9.09% | 12.46% | -0.0337 | -0.0230 | 0.3802 | 1.0000 |
| major_repeat_sequence | 0.68% | 12.37% | -0.1169 | -0.0705 | 0.0144 | 0.1872 |
| mappability_suspect | 68.67% | 10.89% | 0.5778 | 0.1979 | 0.0002 | 0.0042 |
| mge | 6.64% | 12.24% | -0.0560 | -0.0487 | 0.9047 | 1.0000 |
| subtelomere_50kb | 28.07% | 11.16% | 0.1691 | 0.0512 | 0.0002 | 0.0042 |

## LOH rate vs sequence covariates (descriptive)

Spearman rho between per-window LOH rate and the covariate, under the same within-contig rotation null.

| covariate | rho | null mean | p (two-sided) | Holm | windows |
|---|---:|---:|---:|---:|---:|
| unique_kmer_fraction | 0.381 | -0.027 | 0.0002 | 0.0006 | 1,432 |
| gc_fraction | 0.288 | 0.010 | 0.0002 | 0.0006 | 1,432 |
| distance_to_contig_end_bp | -0.343 | -0.070 | 0.0220 | 0.0220 | 1,432 |

## Distance to nearest feature (bp)

| class | polymorphic median | other median | polymorphic < 10 kb | other < 10 kb |
|---|---:|---:|---:|---:|
| any_annotated_feature | 35,115 | 24,039 | 236/1,079 | 123/353 |
| centromere | 523,086 | 373,086 | 22/1,079 | 5/353 |
| ltr | 43,914 | 31,115 | 199/1,079 | 103/353 |
| major_repeat_sequence | 489,669 | 296,413 | 19/1,079 | 26/353 |
| mappability_suspect | 700,000 | 835000 | 39/187 | 0/42 |
| mge | 364,628 | 393,854 | 19/991 | 19/321 |
| subtelomere_50kb | 366,237 | 461,883 | 84/1,079 | 20/353 |

## LOH by distance band (descriptive)

Strict overlap can miss a hotspot that acts at range, and coarse windows dilute short features. Rates are assessed-weighted.

| class | band | windows | polymorphic | LOH rate |
|---|---|---:|---:|---:|
| any_annotated_feature | overlap | 151 | 88 | 7.84% |
| any_annotated_feature | 1-10 kb | 208 | 148 | 12.09% |
| any_annotated_feature | 10-50 kb | 562 | 427 | 12.95% |
| any_annotated_feature | beyond 50 kb | 511 | 416 | 12.66% |
| centromere | overlap | 11 | 8 | 2.97% |
| centromere | 1-10 kb | 16 | 14 | 2.88% |
| centromere | 10-50 kb | 64 | 47 | 4.55% |
| centromere | beyond 50 kb | 1,341 | 1,010 | 12.74% |
| ltr | overlap | 117 | 77 | 9.09% |
| ltr | 1-10 kb | 185 | 122 | 12.19% |
| ltr | 10-50 kb | 505 | 387 | 13.01% |
| ltr | beyond 50 kb | 625 | 493 | 12.09% |
| major_repeat_sequence | overlap | 23 | 2 | 0.68% |
| major_repeat_sequence | 1-10 kb | 22 | 17 | 8.03% |
| major_repeat_sequence | 10-50 kb | 88 | 54 | 9.37% |
| major_repeat_sequence | beyond 50 kb | 1,299 | 1,006 | 12.65% |
| mappability_suspect | overlap | 39 | 39 | 63.03% |
| mappability_suspect | 1-10 kb | 2 | 2 | 28.08% |
| mappability_suspect | 10-50 kb | 4 | 4 | 52.02% |
| mappability_suspect | beyond 50 kb | 184 | 142 | 11.23% |
| mge | overlap | 15 | 4 | 6.64% |
| mge | 1-10 kb | 23 | 15 | 10.41% |
| mge | 10-50 kb | 83 | 59 | 16.13% |
| mge | beyond 50 kb | 1,191 | 913 | 12.31% |
| subtelomere_50kb | overlap | 96 | 77 | 28.69% |
| subtelomere_50kb | 1-10 kb | 16 | 15 | 33.78% |
| subtelomere_50kb | 10-50 kb | 64 | 57 | 27.53% |
| subtelomere_50kb | beyond 50 kb | 1,256 | 930 | 9.88% |

## Class covariates (descriptive)

Het calls per kb of covered sequence is the paralog-artefact diagnostic: low LOH with high het density may mean the class cannot be mapped cleanly, not that it is heterozygous.

| class | GC in | GC out | unique 20-mers in | out | het/kb in | out | hom/kb in | out | covered in | out |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 0.3378 | 0.3344 | 0.8955 | 0.9845 | 7.4 | 5.6 | 1.7 | 1.6 | 0.9827 | 0.9918 |
| centromere | 0.3603 | 0.3345 | 0.9518 | 0.9753 | 9.4 | 5.8 | 2.3 | 1.6 | 0.9860 | 0.9909 |
| ltr | 0.3372 | 0.3345 | 0.9326 | 0.9789 | 6.0 | 5.8 | 1.7 | 1.6 | 0.9850 | 0.9914 |
| major_repeat_sequence | 0.3334 | 0.3348 | 0.6581 | 0.9803 | 14.7 | 5.6 | 1.9 | 1.6 | 0.9671 | 0.9912 |
| mappability_suspect | 0.3408 | 0.3346 | 0.9858 | 0.9749 | 0.1 | 5.9 | 0.8 | 1.7 | 0.9943 | 0.9908 |
| mge | 0.3329 | 0.3347 | 0.9351 | 0.9756 | 6.2 | 5.8 | 1.4 | 1.6 | 0.9807 | 0.9910 |
| subtelomere_50kb | 0.3937 | 0.3309 | 0.8941 | 0.9805 | 3.5 | 5.9 | 1.7 | 1.6 | 0.9883 | 0.9910 |

## Telomere distance decay (descriptive)

LOH rate by distance from the window to the nearest contig end, so the scale is measured rather than assumed by a 50-kb cutoff. The C. albicans assembly is chromosome-level, so contig ends are telomeres.

| distance to end | windows | polymorphic | LOH rate |
|---|---:|---:|---:|
| 0-10 kb | 32 | 14 | 17.02% |
| 10-20 kb | 16 | 16 | 34.97% |
| 20-30 kb | 16 | 16 | 31.89% |
| 30-40 kb | 16 | 15 | 36.00% |
| 40-50 kb | 16 | 16 | 34.31% |
| 50-60 kb | 16 | 15 | 33.78% |
| 60-70 kb | 16 | 15 | 30.16% |
| 70-80 kb | 16 | 14 | 31.00% |
| 80-90 kb | 16 | 14 | 28.70% |
| 90-100 kb | 16 | 14 | 20.25% |
| 100-200 kb | 160 | 133 | 18.79% |
| beyond 200 kb | 1,096 | 797 | 8.57% |

Omitting any single chromosome end leaves the subtelomeric LOH-burden difference between 0.1360 and 0.1868 (observed 0.1691).

## LOH mode: universal versus mixed (descriptive)

A *universal* LOH window is LOH in every run that assessed it (zero heterozygous runs); a *mixed* window is LOH in some runs and heterozygous in others. Universal LOH can be fixed homozygosity -- including divergence from a haploid reference of a diploid genome -- rather than recurrent rearrangement, so the split says which reading a class's LOH supports.

| class | windows | universal LOH | mixed LOH | LOH obs | share from universal |
|---|---:|---:|---:|---:|---:|
| any_annotated_feature | 151 | 0 | 102 | 1,501 | 0.00% |
| centromere | 11 | 0 | 10 | 42 | 0.00% |
| ltr | 117 | 0 | 90 | 1,345 | 0.00% |
| major_repeat_sequence | 23 | 0 | 2 | 20 | 0.00% |
| mappability_suspect | 32 | 0 | 32 | 2,851 | 0.00% |
| mge | 15 | 0 | 6 | 113 | 0.00% |
| subtelomere_50kb | 88 | 0 | 73 | 3,148 | 0.00% |

## LOH tract lengths near chromosome ends versus interior

A tract is a run of coordinate-adjacent LOH windows within one run and contig; near is within 200,000 bp of a contig end. Long end tracts would point to whole-arm loss or break-induced replication, isolated windows to local LOH.

| region | tracts | median bp | total LOH bp | fraction >= 100 kb | max bp |
|---|---:|---:|---:|---:|---:|
| near contig end | 3,375 | 20,000 | 112,381,895 | 8.09% | 330,000 |
| terminal-anchored, near end | 211 | 36,237 | 10,231,895 | 19.43% | 286,237 |
| not anchored, near end | 3,164 | 20000 | 102,150,000 | 7.33% | 330,000 |
| interior | 4,211 | 20,000 | 111,890,000 | 3.16% | 250,000 |

Terminal-anchored tracts carry 9.10% of near-end LOH bp.

## Per-run consistency (descriptive)

For each class, the LOH-rate difference (inside minus outside) is recomputed per isolate and then summarised across isolates. The pooled burden could be carried by a few isolates; this counts them instead.

| class | runs | median delta | fraction of runs positive |
|---|---:|---:|---:|
| any_annotated_feature | 130 | -0.0477 | 21.54% |
| centromere | 130 | -0.1067 | 7.69% |
| ltr | 130 | -0.0341 | 33.08% |
| major_repeat_sequence | 130 | -0.1294 | 0.77% |
| mappability_suspect | 130 | 0.6301 | 100.00% |
| mge | 130 | -0.0628 | 13.08% |
| subtelomere_50kb | 130 | 0.1656 | 99.23% |

## Leave-one-contig-out (descriptive)

Obs/exp coincidence recomputed with each contig dropped. A wide range means one chromosome carries the class result.

| class | min obs/exp | max obs/exp | widest drop |
|---|---:|---:|---|
| any_annotated_feature | 0.73 | 0.80 | NC_032096.1 |
| centromere | 0.89 | 1.09 | NC_032093.1 |
| ltr | 0.81 | 0.90 | NC_032096.1 |
| major_repeat_sequence | 0.06 | 0.15 | NC_032091.1 |
| mappability_suspect | 1.22 | 1.22 | NC_032089.1 |
| mge | 0.28 | 0.49 | NC_032094.1 |
| subtelomere_50kb | 1.01 | 1.09 | NC_032094.1 |

## By contig (descriptive)

Where the concentration sits when no annotated class carries it: windows, polymorphic windows and assessed-weighted LOH rate per contig, with the number of windows overlapping each class.

| contig | windows | polymorphic | LOH rate | centromere | major_repeat_sequence | ltr | mge |
|---|---:|---:|---:|---:|---:|---:|---:|
| NC_032089.1 | 319 | 223 | 4.25% | 1 | 2 | 22 | 2 |
| NC_032090.1 | 224 | 167 | 8.18% | 2 | 2 | 19 | 2 |
| NC_032091.1 | 180 | 160 | 27.10% | 1 | 2 | 9 | 1 |
| NC_032092.1 | 161 | 105 | 3.26% | 1 | 4 | 14 | 2 |
| NC_032093.1 | 120 | 88 | 9.24% | 2 | 3 | 10 | 0 |
| NC_032094.1 | 104 | 73 | 6.22% | 2 | 2 | 8 | 1 |
| NC_032095.1 | 95 | 76 | 24.40% | 1 | 5 | 10 | 3 |
| NC_032096.1 | 229 | 187 | 20.92% | 1 | 3 | 25 | 4 |

## Limits

- Windows are not independent and 10-kb windows are coarse: a class with short intervals is diluted, so a null result is not evidence that the feature is irrelevant at finer scale. The distance-band table is the guard against a range-acting effect.
- The rotation null preserves per-contig label patterns and LOH counts but wraps around contig ends; with eight contigs the seam cost is small. The matched null preserves counts within strata but not spatial autocorrelation, so it is a sensitivity, not the primary test.
- Mappability matching cannot fix a class that is unmappable in every stratum; it shows whether the result depends on the confound, not that no confound remains. The unique-20-mer proxy is measured against the assembly, so a collapsed multi-copy array can look unique: the mappability-suspect class has a *higher* unique-k-mer fraction than the rest of the universe.
- The coverage-inclusive matched null may over-control: low coverage in a repeat array is downstream of the repeat content, so matching on it can remove part of the effect under test. It is reported as a sensitivity beside the mappability/GC null, which remains the primary matched test, as in the registered controls.
- This measures coincidence, not causation. It complements rather than replaces the registered repeat-aware null, which asks whether the concentration count survives conditioning on the merged repeat annotation.

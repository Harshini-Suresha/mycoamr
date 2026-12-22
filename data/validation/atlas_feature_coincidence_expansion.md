# Feature coincidence of concentrated LOH windows

Post hoc and descriptive: the classes and the direction were chosen after the concentration result was seen. Not a registered test.

- Input atlas: `data/atlas_expansion_merged/atlas_windows.tsv.gz` (SHA-256 `93162392582dbee59ef12adb52ff862804c52b5dbc191458840ec3a09fcd7ad2`)
- Annotation: `data/reference/calb.gff` (SHA-256 `18c30038a4bac1aec2af44c6889aaf538e8e783dc40a4e9e24b678850e72abac`)
- Reference FASTA: `data/reference/calb.fa` (SHA-256 `9f067c1baa920a90179c8addc517bad246b55acac94701b08e13872bb1f65e91`)
- Runs: 88; recurrent windows: 1,432; polymorphic (concentrated) windows: 919
- Primary null: within-contig circular shift of (polymorphic label, LOH count, assessed count), one independent offset per contig; 10,000 permutations, seed 20261221
- Matched null: shuffle of the same vector within (contig, unique-20-mer tercile, GC tercile) strata (3 bins each); 72 strata, median size 18, min 1, movable fraction 1.00
- Coverage-matched null: shuffle within (contig, unique-20-mer tercile, GC tercile, covered-fraction tercile) strata; 181 strata, median size 5, min 1, movable fraction 0.98

## Feature classes

| class | intervals | annotated bp | windows overlapping | of universe |
|---|---:|---:|---:|---:|
| centromere | 8 | 26,782 | 11 | 0.8% |
| major_repeat_sequence | 11 | 114,723 | 23 | 1.6% |
| ltr | 127 | 45,171 | 117 | 8.2% |
| mge | 12 | 53,591 | 15 | 1.0% |

Derived classes (not GFF annotation):

- `any_annotated_feature`: union of the annotated GFF classes; 151 of 1,432 recurrent windows overlap it.
- `mappability_suspect`: 31 windows withheld as mappability-suspect in `data/atlas_expansion_merged/atlas_mappability_suspect_windows.tsv` (unmappable repeat array, not biology); 31 of 1,432 recurrent windows overlap it.
- `subtelomere_50kb`: first and last 50,000 bp of each FASTA contig (telomere-proximal; derived, not annotated); 88 of 1,432 recurrent windows overlap it.

## Coincidence with concentrated windows, primary null

Observed: polymorphic windows overlapping the class. Expected: the contig-preserving expectation. p is two-sided; the direction column reads the tail.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 151 | 71 | 98.5 | 0.72 | 0.0002 | 0.0042 | 0.39 | 0.0002 | 0.0042 | depleted |
| centromere | 11 | 7 | 7.3 | 0.96 | 1.0000 | 1.0000 | 1.15 | 0.5107 | 1.0000 | depleted |
| ltr | 117 | 62 | 75.6 | 0.82 | 0.0112 | 0.1232 | 0.81 | 0.0082 | 0.1066 | depleted |
| major_repeat_sequence | 23 | 1 | 15.2 | 0.07 | 0.0002 | 0.0042 | 0.01 | 0.0002 | 0.0042 | depleted |
| mappability_suspect | 31 | 30 | 24.0 | 1.25 | 0.1926 | 1.0000 | 1.25 | 0.1926 | 1.0000 | enriched |
| mge | 15 | 4 | 10.0 | 0.40 | 0.0074 | 0.1036 | 0.44 | 0.0178 | 0.1780 | depleted |
| subtelomere_50kb | 88 | 68 | 58.1 | 1.17 | 0.1772 | 1.0000 | 1.15 | 0.2068 | 1.0000 | enriched |

## Coincidence, mappability- and GC-matched null

Same statistics, with the window vector shuffled within (contig, unique-20-mer tercile, GC tercile) strata. This asks whether a feature result survives matching on the confound that repeat-rich windows cannot be called cleanly.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 151 | 71 | 74.7 | 0.95 | 0.4898 | 1.0000 | 0.51 | 0.0002 | 0.0042 | depleted |
| centromere | 11 | 7 | 8.2 | 0.85 | 0.5133 | 1.0000 | 1.00 | 0.8745 | 1.0000 | depleted |
| ltr | 117 | 62 | 56.0 | 1.11 | 0.2200 | 1.0000 | 1.08 | 0.3650 | 1.0000 | enriched |
| major_repeat_sequence | 23 | 1 | 9.8 | 0.10 | 0.0002 | 0.0042 | 0.02 | 0.0002 | 0.0042 | depleted |
| mappability_suspect | 31 | 30 | 24.1 | 1.24 | 0.0034 | 0.0476 | 1.24 | 0.0034 | 0.0476 | enriched |
| mge | 15 | 4 | 7.9 | 0.51 | 0.0470 | 0.5169 | 0.60 | 0.1986 | 1.0000 | depleted |
| subtelomere_50kb | 88 | 68 | 65.7 | 1.04 | 0.5461 | 1.0000 | 1.03 | 0.6119 | 1.0000 | enriched |

## LOH burden at features

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm | LOH share | window share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 7.76% | 13.53% | -0.0578 | 0.0069 | 0.0002 | 0.0042 | 6.25% | 10.54% |
| centromere | 2.69% | 13.01% | -0.1032 | -0.0090 | 0.0486 | 0.3888 | 0.16% | 0.77% |
| ltr | 8.98% | 13.28% | -0.0429 | 0.0024 | 0.0238 | 0.2142 | 5.59% | 8.17% |
| major_repeat_sequence | 0.55% | 13.13% | -0.1258 | 0.0196 | 0.0002 | 0.0042 | 0.07% | 1.61% |
| mappability_suspect | 72.79% | 11.60% | 0.6119 | 0.1054 | 0.0096 | 0.1152 | 12.24% | 2.16% |
| mge | 6.60% | 12.99% | -0.0639 | 0.0313 | 0.1552 | 1.0000 | 0.48% | 1.05% |
| subtelomere_50kb | 30.89% | 11.77% | 0.1912 | 0.0092 | 0.0018 | 0.0270 | 14.55% | 6.15% |

### LOH burden, matched null

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |
|---|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 7.76% | 13.53% | -0.0578 | -0.0203 | 0.0096 | 0.1152 |
| centromere | 2.69% | 13.01% | -0.1032 | 0.0424 | 0.0016 | 0.0240 |
| ltr | 8.98% | 13.28% | -0.0429 | -0.0254 | 0.2758 | 1.0000 |
| major_repeat_sequence | 0.55% | 13.13% | -0.1258 | -0.0305 | 0.0002 | 0.0042 |
| mappability_suspect | 72.79% | 11.60% | 0.6119 | 0.1372 | 0.0002 | 0.0042 |
| mge | 6.60% | 12.99% | -0.0639 | -0.0128 | 0.3570 | 1.0000 |
| subtelomere_50kb | 30.89% | 11.77% | 0.1912 | 0.0559 | 0.0002 | 0.0042 |

## Coincidence, coverage-inclusive matched null

Same statistics, with covered-fraction tercile added to the matching. Depth and mappability are different things, and this is the null that holds both fixed.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 151 | 71 | 69.5 | 1.02 | 0.8087 | 1.0000 | 0.73 | 0.0434 | 0.4774 | enriched |
| centromere | 11 | 7 | 8.3 | 0.85 | 0.4496 | 1.0000 | 0.96 | 0.9711 | 1.0000 | depleted |
| ltr | 117 | 62 | 54.3 | 1.14 | 0.0638 | 0.5959 | 1.14 | 0.0832 | 0.6655 | enriched |
| major_repeat_sequence | 23 | 1 | 6.1 | 0.16 | 0.0020 | 0.0380 | 0.04 | 0.0020 | 0.0380 | depleted |
| mappability_suspect | 31 | 30 | 24.8 | 1.21 | 0.0052 | 0.0832 | 1.21 | 0.0052 | 0.0832 | enriched |
| mge | 15 | 4 | 5.2 | 0.77 | 0.6007 | 1.0000 | 1.13 | 0.6661 | 1.0000 | depleted |
| subtelomere_50kb | 88 | 68 | 61.4 | 1.11 | 0.0060 | 0.0832 | 1.11 | 0.0070 | 0.0840 | enriched |

### LOH burden, coverage-inclusive matched null

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |
|---|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 7.76% | 13.53% | -0.0578 | -0.0330 | 0.0596 | 0.5959 |
| centromere | 2.69% | 13.01% | -0.1032 | 0.0158 | 0.0028 | 0.0476 |
| ltr | 8.98% | 13.28% | -0.0429 | -0.0309 | 0.4248 | 1.0000 |
| major_repeat_sequence | 0.55% | 13.13% | -0.1258 | -0.0676 | 0.0052 | 0.0832 |
| mappability_suspect | 72.79% | 11.60% | 0.6119 | 0.1892 | 0.0002 | 0.0042 |
| mge | 6.60% | 12.99% | -0.0639 | -0.0466 | 0.7727 | 1.0000 |
| subtelomere_50kb | 30.89% | 11.77% | 0.1912 | 0.0526 | 0.0002 | 0.0042 |

## LOH rate vs sequence covariates (descriptive)

Spearman rho between per-window LOH rate and the covariate, under the same within-contig rotation null.

| covariate | rho | null mean | p (two-sided) | Holm | windows |
|---|---:|---:|---:|---:|---:|
| unique_kmer_fraction | 0.353 | -0.029 | 0.0002 | 0.0006 | 1,432 |
| gc_fraction | 0.263 | 0.012 | 0.0002 | 0.0006 | 1,432 |
| distance_to_contig_end_bp | -0.336 | -0.070 | 0.0172 | 0.0172 | 1,432 |

## Distance to nearest feature (bp)

| class | polymorphic median | other median | polymorphic < 10 kb | other < 10 kb |
|---|---:|---:|---:|---:|
| any_annotated_feature | 35,317 | 25,112 | 192/919 | 167/513 |
| centromere | 543,612 | 384,114 | 17/919 | 10/513 |
| ltr | 43,824 | 36,618 | 164/919 | 138/513 |
| major_repeat_sequence | 501,569 | 314,625 | 13/919 | 32/513 |
| mappability_suspect | 700,000 | 825000 | 37/177 | 2/52 |
| mge | 337776 | 430456 | 17/838 | 21/474 |
| subtelomere_50kb | 330,000 | 501,883 | 83/919 | 21/513 |

## LOH by distance band (descriptive)

Strict overlap can miss a hotspot that acts at range, and coarse windows dilute short features. Rates are assessed-weighted.

| class | band | windows | polymorphic | LOH rate |
|---|---|---:|---:|---:|
| any_annotated_feature | overlap | 151 | 71 | 7.76% |
| any_annotated_feature | 1-10 kb | 208 | 121 | 12.73% |
| any_annotated_feature | 10-50 kb | 562 | 367 | 13.76% |
| any_annotated_feature | beyond 50 kb | 511 | 360 | 13.61% |
| centromere | overlap | 11 | 7 | 2.69% |
| centromere | 1-10 kb | 16 | 10 | 2.34% |
| centromere | 10-50 kb | 64 | 38 | 4.59% |
| centromere | beyond 50 kb | 1,341 | 864 | 13.54% |
| ltr | overlap | 117 | 62 | 8.98% |
| ltr | 1-10 kb | 185 | 102 | 12.83% |
| ltr | 10-50 kb | 505 | 337 | 13.76% |
| ltr | beyond 50 kb | 625 | 418 | 13.01% |
| major_repeat_sequence | overlap | 23 | 1 | 0.55% |
| major_repeat_sequence | 1-10 kb | 22 | 12 | 8.44% |
| major_repeat_sequence | 10-50 kb | 88 | 47 | 10.55% |
| major_repeat_sequence | beyond 50 kb | 1,299 | 859 | 13.38% |
| mappability_suspect | overlap | 39 | 37 | 67.29% |
| mappability_suspect | 1-10 kb | 2 | 2 | 32.95% |
| mappability_suspect | 10-50 kb | 4 | 4 | 62.96% |
| mappability_suspect | beyond 50 kb | 184 | 134 | 12.53% |
| mge | overlap | 15 | 4 | 6.60% |
| mge | 1-10 kb | 23 | 13 | 10.83% |
| mge | 10-50 kb | 83 | 51 | 17.71% |
| mge | beyond 50 kb | 1,191 | 770 | 13.07% |
| subtelomere_50kb | overlap | 96 | 76 | 31.52% |
| subtelomere_50kb | 1-10 kb | 16 | 15 | 36.82% |
| subtelomere_50kb | 10-50 kb | 64 | 55 | 29.85% |
| subtelomere_50kb | beyond 50 kb | 1,256 | 773 | 10.35% |

## Class covariates (descriptive)

Het calls per kb of covered sequence is the paralog-artefact diagnostic: low LOH with high het density may mean the class cannot be mapped cleanly, not that it is heterozygous.

| class | GC in | GC out | unique 20-mers in | out | het/kb in | out | hom/kb in | out | covered in | out |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 0.3378 | 0.3344 | 0.8955 | 0.9845 | 7.4 | 5.6 | 1.5 | 1.3 | 0.9861 | 0.9938 |
| centromere | 0.3603 | 0.3345 | 0.9518 | 0.9753 | 9.1 | 5.8 | 1.8 | 1.3 | 0.9880 | 0.9930 |
| ltr | 0.3372 | 0.3345 | 0.9326 | 0.9789 | 6.1 | 5.8 | 1.4 | 1.3 | 0.9881 | 0.9934 |
| major_repeat_sequence | 0.3334 | 0.3348 | 0.6581 | 0.9803 | 15.1 | 5.7 | 1.7 | 1.3 | 0.9725 | 0.9933 |
| mappability_suspect | 0.3404 | 0.3346 | 0.9858 | 0.9749 | 0.1 | 6.0 | 0.6 | 1.4 | 0.9956 | 0.9929 |
| mge | 0.3329 | 0.3347 | 0.9351 | 0.9756 | 6.0 | 5.8 | 1.2 | 1.4 | 0.9842 | 0.9931 |
| subtelomere_50kb | 0.3937 | 0.3309 | 0.8941 | 0.9805 | 3.4 | 6.0 | 1.5 | 1.3 | 0.9901 | 0.9932 |

## Telomere distance decay (descriptive)

LOH rate by distance from the window to the nearest contig end, so the scale is measured rather than assumed by a 50-kb cutoff. The C. albicans assembly is chromosome-level, so contig ends are telomeres.

| distance to end | windows | polymorphic | LOH rate |
|---|---:|---:|---:|
| 0-10 kb | 32 | 14 | 18.51% |
| 10-20 kb | 16 | 16 | 39.37% |
| 20-30 kb | 16 | 15 | 35.75% |
| 30-40 kb | 16 | 15 | 39.64% |
| 40-50 kb | 16 | 16 | 36.53% |
| 50-60 kb | 16 | 15 | 36.82% |
| 60-70 kb | 16 | 15 | 32.48% |
| 70-80 kb | 16 | 14 | 34.57% |
| 80-90 kb | 16 | 13 | 30.87% |
| 90-100 kb | 16 | 13 | 21.49% |
| 100-200 kb | 160 | 121 | 20.26% |
| beyond 200 kb | 1,096 | 652 | 8.90% |

Omitting any single chromosome end leaves the subtelomeric LOH-burden difference between 0.1563 and 0.2117 (observed 0.1912).

## LOH mode: universal versus mixed (descriptive)

A *universal* LOH window is LOH in every run that assessed it (zero heterozygous runs); a *mixed* window is LOH in some runs and heterozygous in others. Universal LOH can be fixed homozygosity -- including divergence from a haploid reference of a diploid genome -- rather than recurrent rearrangement, so the split says which reading a class's LOH supports.

| class | windows | universal LOH | mixed LOH | LOH obs | share from universal |
|---|---:|---:|---:|---:|---:|
| any_annotated_feature | 151 | 0 | 91 | 1,011 | 0.00% |
| centromere | 11 | 0 | 9 | 26 | 0.00% |
| ltr | 117 | 0 | 79 | 905 | 0.00% |
| major_repeat_sequence | 23 | 0 | 2 | 11 | 0.00% |
| mappability_suspect | 31 | 0 | 31 | 1,982 | 0.00% |
| mge | 15 | 0 | 4 | 78 | 0.00% |
| subtelomere_50kb | 88 | 0 | 70 | 2,355 | 0.00% |

## LOH tract lengths near chromosome ends versus interior

A tract is a run of coordinate-adjacent LOH windows within one run and contig; near is within 200,000 bp of a contig end. Long end tracts would point to whole-arm loss or break-induced replication, isolated windows to local LOH.

| region | tracts | median bp | total LOH bp | fraction >= 100 kb | max bp |
|---|---:|---:|---:|---:|---:|
| near contig end | 2,333 | 20,000 | 83,651,114 | 9.64% | 330,000 |
| terminal-anchored, near end | 152 | 40942 | 8,141,114 | 22.37% | 286,237 |
| not anchored, near end | 2,181 | 20,000 | 75,510,000 | 8.76% | 330,000 |
| interior | 2,726 | 20000 | 77,640,000 | 3.93% | 250,000 |

Terminal-anchored tracts carry 9.73% of near-end LOH bp.

## Per-run consistency (descriptive)

For each class, the LOH-rate difference (inside minus outside) is recomputed per isolate and then summarised across isolates. The pooled burden could be carried by a few isolates; this counts them instead.

| class | runs | median delta | fraction of runs positive |
|---|---:|---:|---:|
| any_annotated_feature | 88 | -0.0749 | 12.50% |
| centromere | 88 | -0.1286 | 6.82% |
| ltr | 88 | -0.0597 | 22.73% |
| major_repeat_sequence | 88 | -0.1377 | 0.00% |
| mappability_suspect | 88 | 0.6540 | 100.00% |
| mge | 88 | -0.0713 | 11.36% |
| subtelomere_50kb | 88 | 0.2128 | 98.86% |

## Leave-one-contig-out (descriptive)

Obs/exp coincidence recomputed with each contig dropped. A wide range means one chromosome carries the class result.

| class | min obs/exp | max obs/exp | widest drop |
|---|---:|---:|---|
| any_annotated_feature | 0.70 | 0.75 | NC_032096.1 |
| centromere | 0.84 | 1.09 | NC_032093.1 |
| ltr | 0.78 | 0.84 | NC_032096.1 |
| major_repeat_sequence | 0.00 | 0.09 | NC_032091.1 |
| mappability_suspect | 1.25 | 1.25 | NC_032089.1 |
| mge | 0.32 | 0.58 | NC_032094.1 |
| subtelomere_50kb | 1.14 | 1.25 | NC_032094.1 |

## By contig (descriptive)

Where the concentration sits when no annotated class carries it: windows, polymorphic windows and assessed-weighted LOH rate per contig, with the number of windows overlapping each class.

| contig | windows | polymorphic | LOH rate | centromere | major_repeat_sequence | ltr | mge |
|---|---:|---:|---:|---:|---:|---:|---:|
| NC_032089.1 | 319 | 141 | 3.82% | 1 | 2 | 22 | 2 |
| NC_032090.1 | 224 | 153 | 8.12% | 2 | 2 | 19 | 2 |
| NC_032091.1 | 180 | 155 | 30.63% | 1 | 2 | 9 | 1 |
| NC_032092.1 | 161 | 74 | 2.64% | 1 | 4 | 14 | 2 |
| NC_032093.1 | 120 | 81 | 9.33% | 2 | 3 | 10 | 0 |
| NC_032094.1 | 104 | 67 | 4.91% | 2 | 2 | 8 | 1 |
| NC_032095.1 | 95 | 71 | 28.00% | 1 | 5 | 10 | 3 |
| NC_032096.1 | 229 | 177 | 22.93% | 1 | 3 | 25 | 4 |

## Limits

- Windows are not independent and 10-kb windows are coarse: a class with short intervals is diluted, so a null result is not evidence that the feature is irrelevant at finer scale. The distance-band table is the guard against a range-acting effect.
- The rotation null preserves per-contig label patterns and LOH counts but wraps around contig ends; with eight contigs the seam cost is small. The matched null preserves counts within strata but not spatial autocorrelation, so it is a sensitivity, not the primary test.
- Mappability matching cannot fix a class that is unmappable in every stratum; it shows whether the result depends on the confound, not that no confound remains. The unique-20-mer proxy is measured against the assembly, so a collapsed multi-copy array can look unique: the mappability-suspect class has a *higher* unique-k-mer fraction than the rest of the universe.
- The coverage-inclusive matched null may over-control: low coverage in a repeat array is downstream of the repeat content, so matching on it can remove part of the effect under test. It is reported as a sensitivity beside the mappability/GC null, which remains the primary matched test, as in the registered controls.
- This measures coincidence, not causation. It complements rather than replaces the registered repeat-aware null, which asks whether the concentration count survives conditioning on the merged repeat annotation.

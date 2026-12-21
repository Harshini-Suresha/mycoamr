# Feature coincidence of concentrated LOH windows

Post hoc and descriptive: the classes and the direction were chosen after the concentration result was seen. Not a registered test.

- Input atlas: `data/validation/window_sensitivity/atlas_A_20000.tsv.gz` (SHA-256 `446d4ed3cfa0535b3ae98b3b02607b1be3239a3881bd3377fa651d5b1a0f1f74`)
- Annotation: `data/reference/calb.gff` (SHA-256 `18c30038a4bac1aec2af44c6889aaf538e8e783dc40a4e9e24b678850e72abac`)
- Reference FASTA: `data/reference/calb.fa` (SHA-256 `9f067c1baa920a90179c8addc517bad246b55acac94701b08e13872bb1f65e91`)
- Runs: 42; recurrent windows: 718; polymorphic (concentrated) windows: 270
- Primary null: within-contig circular shift of (polymorphic label, LOH count, assessed count), one independent offset per contig; 10,000 permutations, seed 20261221
- Matched null: shuffle of the same vector within (contig, unique-20-mer tercile, GC tercile) strata (3 bins each); 70 strata, median size 10, min 1, movable fraction 1.00
- Coverage-matched null: shuffle within (contig, unique-20-mer tercile, GC tercile, covered-fraction tercile) strata; 154 strata, median size 3, min 1, movable fraction 0.94

## Feature classes

| class | intervals | annotated bp | windows overlapping | of universe |
|---|---:|---:|---:|---:|
| centromere | 8 | 26,782 | 9 | 1.3% |
| major_repeat_sequence | 11 | 114,723 | 15 | 2.1% |
| ltr | 127 | 45,171 | 111 | 15.5% |
| mge | 12 | 53,591 | 14 | 1.9% |

Derived classes (not GFF annotation):

- `any_annotated_feature`: union of the annotated GFF classes; 131 of 718 recurrent windows overlap it.
- `mappability_suspect`: 27 windows withheld as mappability-suspect in `data/atlas_merged/atlas_mappability_suspect_windows.tsv` (unmappable repeat array, not biology); 16 of 718 recurrent windows overlap it.
- `subtelomere_50kb`: first and last 50,000 bp of each FASTA contig (telomere-proximal; derived, not annotated); 52 of 718 recurrent windows overlap it.

## Coincidence with concentrated windows, primary null

Observed: polymorphic windows overlapping the class. Expected: the contig-preserving expectation. p is two-sided; the direction column reads the tail.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 131 | 35 | 49.5 | 0.71 | 0.0048 | 0.0816 | 0.36 | 0.0010 | 0.0180 | depleted |
| centromere | 9 | 2 | 3.5 | 0.58 | 0.5223 | 1.0000 | 0.57 | 0.2602 | 1.0000 | depleted |
| ltr | 111 | 31 | 41.5 | 0.75 | 0.0314 | 0.4396 | 0.75 | 0.0534 | 0.6407 | depleted |
| major_repeat_sequence | 15 | 0 | 5.9 | 0.00 | 0.0004 | 0.0080 | 0.00 | 0.0004 | 0.0080 | depleted |
| mappability_suspect | 16 | 14 | 7.4 | 1.90 | 0.3924 | 1.0000 | 2.01 | 0.2920 | 1.0000 | enriched |
| mge | 14 | 4 | 5.7 | 0.70 | 0.5077 | 1.0000 | 0.68 | 0.4158 | 1.0000 | depleted |
| subtelomere_50kb | 52 | 28 | 20.1 | 1.39 | 0.1770 | 1.0000 | 1.26 | 0.3532 | 1.0000 | enriched |

## Coincidence, mappability- and GC-matched null

Same statistics, with the window vector shuffled within (contig, unique-20-mer tercile, GC tercile) strata. This asks whether a feature result survives matching on the confound that repeat-rich windows cannot be called cleanly.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 131 | 35 | 36.6 | 0.96 | 0.7661 | 1.0000 | 0.49 | 0.0224 | 0.3360 | depleted |
| centromere | 9 | 2 | 4.3 | 0.47 | 0.1110 | 1.0000 | 0.43 | 0.0460 | 0.5683 | depleted |
| ltr | 111 | 31 | 30.5 | 1.02 | 0.9859 | 1.0000 | 1.04 | 0.7767 | 1.0000 | enriched |
| major_repeat_sequence | 15 | 0 | 3.3 | 0.00 | 0.0406 | 0.5683 | 0.00 | 0.0406 | 0.5683 | depleted |
| mappability_suspect | 16 | 14 | 7.1 | 1.98 | 0.0002 | 0.0042 | 1.96 | 0.0002 | 0.0042 | enriched |
| mge | 14 | 4 | 3.9 | 1.03 | 1.0000 | 1.0000 | 0.92 | 0.8925 | 1.0000 | enriched |
| subtelomere_50kb | 52 | 28 | 23.2 | 1.21 | 0.0890 | 0.9789 | 1.17 | 0.1756 | 1.0000 | enriched |

## LOH burden at features

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm | LOH share | window share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 4.72% | 7.00% | -0.0228 | 0.0017 | 0.0064 | 0.1024 | 12.65% | 18.25% |
| centromere | 2.18% | 6.65% | -0.0447 | 0.0003 | 0.1454 | 1.0000 | 0.41% | 1.25% |
| ltr | 5.11% | 6.86% | -0.0175 | 0.0003 | 0.1206 | 1.0000 | 11.57% | 15.46% |
| major_repeat_sequence | 0.00% | 6.73% | -0.0673 | 0.0070 | 0.0002 | 0.0042 | 0.00% | 2.09% |
| mappability_suspect | 40.00% | 5.83% | 0.3417 | 0.0462 | 0.0358 | 0.4654 | 13.62% | 2.23% |
| mge | 3.81% | 6.64% | -0.0283 | 0.0099 | 0.2268 | 1.0000 | 0.92% | 1.95% |
| subtelomere_50kb | 15.10% | 5.95% | 0.0915 | 0.0031 | 0.0068 | 0.1024 | 16.13% | 7.24% |

### LOH burden, matched null

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |
|---|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 4.72% | 7.00% | -0.0228 | -0.0242 | 0.8433 | 1.0000 |
| centromere | 2.18% | 6.65% | -0.0447 | 0.0245 | 0.0152 | 0.2432 |
| ltr | 5.11% | 6.86% | -0.0175 | -0.0263 | 0.2612 | 1.0000 |
| major_repeat_sequence | 0.00% | 6.73% | -0.0673 | -0.0323 | 0.0004 | 0.0068 |
| mappability_suspect | 40.00% | 5.83% | 0.3417 | 0.0516 | 0.0002 | 0.0042 |
| mge | 3.81% | 6.64% | -0.0283 | -0.0244 | 0.9809 | 1.0000 |
| subtelomere_50kb | 15.10% | 5.95% | 0.0915 | 0.0255 | 0.0002 | 0.0042 |

## Coincidence, coverage-inclusive matched null

Same statistics, with covered-fraction tercile added to the matching. Depth and mappability are different things, and this is the null that holds both fixed.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 131 | 35 | 36.5 | 0.96 | 0.7713 | 1.0000 | 0.77 | 0.3684 | 1.0000 | depleted |
| centromere | 9 | 2 | 3.6 | 0.55 | 0.2446 | 1.0000 | 0.50 | 0.0714 | 1.0000 | depleted |
| ltr | 111 | 31 | 32.7 | 0.95 | 0.7071 | 1.0000 | 0.98 | 0.8931 | 1.0000 | depleted |
| major_repeat_sequence | 15 | 0 | 1.3 | 0.00 | 0.4128 | 1.0000 | 0.00 | 0.4128 | 1.0000 | depleted |
| mappability_suspect | 16 | 14 | 9.3 | 1.50 | 0.0062 | 0.1116 | 1.58 | 0.0016 | 0.0304 | enriched |
| mge | 14 | 4 | 2.7 | 1.51 | 0.4580 | 1.0000 | 1.56 | 0.3062 | 1.0000 | enriched |
| subtelomere_50kb | 52 | 28 | 23.4 | 1.20 | 0.0614 | 0.9823 | 1.18 | 0.0978 | 1.0000 | enriched |

### LOH burden, coverage-inclusive matched null

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |
|---|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 4.72% | 7.00% | -0.0228 | -0.0217 | 0.8789 | 1.0000 |
| centromere | 2.18% | 6.65% | -0.0447 | 0.0244 | 0.0262 | 0.4454 |
| ltr | 5.11% | 6.86% | -0.0175 | -0.0182 | 0.9003 | 1.0000 |
| major_repeat_sequence | 0.00% | 6.73% | -0.0673 | -0.0584 | 0.0962 | 1.0000 |
| mappability_suspect | 40.00% | 5.83% | 0.3417 | 0.1306 | 0.0002 | 0.0042 |
| mge | 3.81% | 6.64% | -0.0283 | -0.0430 | 0.1872 | 1.0000 |
| subtelomere_50kb | 15.10% | 5.95% | 0.0915 | 0.0274 | 0.0002 | 0.0042 |

## LOH rate vs sequence covariates (descriptive)

Spearman rho between per-window LOH rate and the covariate, under the same within-contig rotation null.

| covariate | rho | null mean | p (two-sided) | Holm | windows |
|---|---:|---:|---:|---:|---:|
| unique_kmer_fraction | 0.389 | -0.027 | 0.0002 | 0.0006 | 718 |
| gc_fraction | 0.307 | 0.010 | 0.0002 | 0.0006 | 718 |
| distance_to_contig_end_bp | -0.250 | -0.036 | 0.0494 | 0.0494 | 718 |

## Distance to nearest feature (bp)

| class | polymorphic median | other median | polymorphic < 10 kb | other < 10 kb |
|---|---:|---:|---:|---:|
| any_annotated_feature | 33390 | 22658 | 68/270 | 160/448 |
| centromere | 645196 | 391883 | 2/270 | 16/448 |
| ltr | 41622 | 32800 | 60/270 | 132/448 |
| major_repeat_sequence | 680636 | 323991 | 4/270 | 26/448 |
| mappability_suspect | 660,000 | 830000 | 17/53 | 2/62 |
| mge | 292,955 | 433,835 | 8/253 | 17/405 |
| subtelomere_50kb | 270000 | 454748 | 31/270 | 25/448 |

## LOH by distance band (descriptive)

Strict overlap can miss a hotspot that acts at range, and coarse windows dilute short features. Rates are assessed-weighted.

| class | band | windows | polymorphic | LOH rate |
|---|---|---:|---:|---:|
| any_annotated_feature | overlap | 131 | 35 | 4.72% |
| any_annotated_feature | 1-10 kb | 97 | 33 | 7.16% |
| any_annotated_feature | 10-50 kb | 259 | 103 | 6.93% |
| any_annotated_feature | beyond 50 kb | 231 | 99 | 7.02% |
| centromere | overlap | 9 | 2 | 2.18% |
| centromere | 1-10 kb | 9 | 0 | 1.06% |
| centromere | 10-50 kb | 32 | 7 | 2.37% |
| centromere | beyond 50 kb | 668 | 261 | 6.93% |
| ltr | overlap | 111 | 31 | 5.11% |
| ltr | 1-10 kb | 81 | 29 | 7.21% |
| ltr | 10-50 kb | 235 | 94 | 6.87% |
| ltr | beyond 50 kb | 291 | 116 | 6.75% |
| major_repeat_sequence | overlap | 15 | 0 | 0.00% |
| major_repeat_sequence | 1-10 kb | 15 | 4 | 5.46% |
| major_repeat_sequence | 10-50 kb | 44 | 12 | 4.21% |
| major_repeat_sequence | beyond 50 kb | 644 | 254 | 6.93% |
| mappability_suspect | overlap | 19 | 17 | 37.47% |
| mappability_suspect | 1-10 kb | 2 | 2 | 11.54% |
| mappability_suspect | 10-50 kb | 2 | 2 | 23.81% |
| mappability_suspect | beyond 50 kb | 92 | 32 | 5.25% |
| mge | overlap | 14 | 4 | 3.81% |
| mge | 1-10 kb | 11 | 4 | 4.99% |
| mge | 10-50 kb | 41 | 18 | 9.88% |
| mge | beyond 50 kb | 592 | 227 | 6.73% |
| subtelomere_50kb | overlap | 52 | 28 | 15.10% |
| subtelomere_50kb | 1-10 kb | 12 | 11 | 15.40% |
| subtelomere_50kb | 10-50 kb | 32 | 22 | 14.82% |
| subtelomere_50kb | beyond 50 kb | 622 | 209 | 5.31% |

## Class covariates (descriptive)

Het calls per kb of covered sequence is the paralog-artefact diagnostic: low LOH with high het density may mean the class cannot be mapped cleanly, not that it is heterozygous.

| class | GC in | GC out | unique 20-mers in | out | het/kb in | out | hom/kb in | out | covered in | out |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 0.3361 | 0.3347 | 0.9293 | 0.9851 | 6.5 | 5.5 | 2.3 | 2.2 | 0.9805 | 0.9880 |
| centromere | 0.3592 | 0.3346 | 0.9683 | 0.9750 | 8.0 | 5.6 | 2.8 | 2.2 | 0.9865 | 0.9866 |
| ltr | 0.3348 | 0.3349 | 0.9499 | 0.9795 | 5.8 | 5.7 | 2.2 | 2.2 | 0.9820 | 0.9875 |
| major_repeat_sequence | 0.3297 | 0.3350 | 0.7342 | 0.9801 | 12.1 | 5.5 | 2.1 | 2.3 | 0.9632 | 0.9871 |
| mappability_suspect | 0.3386 | 0.3348 | 0.9864 | 0.9747 | 0.1 | 5.8 | 1.2 | 2.3 | 0.9902 | 0.9866 |
| mge | 0.3242 | 0.3351 | 0.9426 | 0.9756 | 6.8 | 5.7 | 2.0 | 2.3 | 0.9757 | 0.9868 |
| subtelomere_50kb | 0.3901 | 0.3306 | 0.9060 | 0.9803 | 3.7 | 5.8 | 2.1 | 2.3 | 0.9843 | 0.9868 |

## Telomere distance decay (descriptive)

LOH rate by distance from the window to the nearest contig end, so the scale is measured rather than assumed by a 50-kb cutoff. The C. albicans assembly is chromosome-level, so contig ends are telomeres.

| distance to end | windows | polymorphic | LOH rate |
|---|---:|---:|---:|
| 0-10 kb | 20 | 4 | 7.65% |
| 10-20 kb | 12 | 9 | 14.29% |
| 20-30 kb | 4 | 3 | 23.81% |
| 30-40 kb | 12 | 9 | 19.26% |
| 40-50 kb | 4 | 3 | 30.36% |
| 50-60 kb | 12 | 11 | 15.40% |
| 60-70 kb | 4 | 3 | 25.60% |
| 70-80 kb | 12 | 8 | 15.63% |
| 80-90 kb | 4 | 3 | 16.67% |
| 90-100 kb | 12 | 8 | 9.78% |
| 100-200 kb | 80 | 39 | 10.08% |
| beyond 200 kb | 542 | 170 | 4.60% |

Omitting any single chromosome end leaves the subtelomeric LOH-burden difference between 0.0629 and 0.1036 (observed 0.0915).

## LOH mode: universal versus mixed (descriptive)

A *universal* LOH window is LOH in every run that assessed it (zero heterozygous runs); a *mixed* window is LOH in some runs and heterozygous in others. Universal LOH can be fixed homozygosity -- including divergence from a haploid reference of a diploid genome -- rather than recurrent rearrangement, so the split says which reading a class's LOH supports.

| class | windows | universal LOH | mixed LOH | LOH obs | share from universal |
|---|---:|---:|---:|---:|---:|
| any_annotated_feature | 131 | 0 | 56 | 247 | 0.00% |
| centromere | 9 | 0 | 5 | 8 | 0.00% |
| ltr | 111 | 0 | 49 | 226 | 0.00% |
| major_repeat_sequence | 15 | 0 | 0 | 0 | n/a |
| mappability_suspect | 16 | 0 | 16 | 266 | 0.00% |
| mge | 14 | 0 | 4 | 18 | 0.00% |
| subtelomere_50kb | 52 | 0 | 32 | 315 | 0.00% |

## LOH tract lengths near chromosome ends versus interior

A tract is a run of coordinate-adjacent LOH windows within one run and contig; near is within 200,000 bp of a contig end. Long end tracts would point to whole-arm loss or break-induced replication, isolated windows to local LOH.

| region | tracts | median bp | total LOH bp | fraction >= 100 kb | max bp |
|---|---:|---:|---:|---:|---:|
| near contig end | 469 | 20,000 | 19,252,493 | 9.59% | 320,000 |
| interior | 563 | 20,000 | 19,600,000 | 3.91% | 240,000 |

## Per-run consistency (descriptive)

For each class, the LOH-rate difference (inside minus outside) is recomputed per isolate and then summarised across isolates. The pooled burden could be carried by a few isolates; this counts them instead.

| class | runs | median delta | fraction of runs positive |
|---|---:|---:|---:|
| any_annotated_feature | 42 | -0.0062 | 35.71% |
| centromere | 42 | -0.0245 | 9.52% |
| ltr | 42 | -0.0020 | 42.86% |
| major_repeat_sequence | 42 | -0.0390 | 0.00% |
| mappability_suspect | 42 | 0.3642 | 95.24% |
| mge | 42 | -0.0179 | 7.14% |
| subtelomere_50kb | 42 | 0.0589 | 92.86% |

## Leave-one-contig-out (descriptive)

Obs/exp coincidence recomputed with each contig dropped. A wide range means one chromosome carries the class result.

| class | min obs/exp | max obs/exp | widest drop |
|---|---:|---:|---|
| any_annotated_feature | 0.67 | 0.76 | NC_032096.1 |
| centromere | 0.31 | 0.73 | NC_032093.1 |
| ltr | 0.67 | 0.81 | NC_032096.1 |
| major_repeat_sequence | 0.00 | 0.00 | NC_032089.1 |
| mappability_suspect | 1.90 | 1.90 | NC_032089.1 |
| mge | 0.56 | 0.93 | NC_032094.1 |
| subtelomere_50kb | 1.30 | 1.51 | NC_032096.1 |

## By contig (descriptive)

Where the concentration sits when no annotated class carries it: windows, polymorphic windows and assessed-weighted LOH rate per contig, with the number of windows overlapping each class.

| contig | windows | polymorphic | LOH rate | centromere | major_repeat_sequence | ltr | mge |
|---|---:|---:|---:|---:|---:|---:|---:|
| NC_032089.1 | 160 | 38 | 2.62% | 1 | 1 | 21 | 2 |
| NC_032090.1 | 112 | 47 | 5.33% | 1 | 1 | 18 | 2 |
| NC_032091.1 | 90 | 56 | 13.74% | 1 | 1 | 9 | 1 |
| NC_032092.1 | 81 | 13 | 2.27% | 1 | 3 | 14 | 2 |
| NC_032093.1 | 60 | 17 | 3.84% | 1 | 2 | 10 | 0 |
| NC_032094.1 | 52 | 19 | 4.73% | 2 | 1 | 7 | 1 |
| NC_032095.1 | 48 | 27 | 11.64% | 1 | 4 | 10 | 3 |
| NC_032096.1 | 115 | 53 | 11.02% | 1 | 2 | 22 | 3 |

## Limits

- Windows are not independent and 10-kb windows are coarse: a class with short intervals is diluted, so a null result is not evidence that the feature is irrelevant at finer scale. The distance-band table is the guard against a range-acting effect.
- The rotation null preserves per-contig label patterns and LOH counts but wraps around contig ends; with eight contigs the seam cost is small. The matched null preserves counts within strata but not spatial autocorrelation, so it is a sensitivity, not the primary test.
- Mappability matching cannot fix a class that is unmappable in every stratum; it shows whether the result depends on the confound, not that no confound remains. The unique-20-mer proxy is measured against the assembly, so a collapsed multi-copy array can look unique: the mappability-suspect class has a *higher* unique-k-mer fraction than the rest of the universe.
- The coverage-inclusive matched null may over-control: low coverage in a repeat array is downstream of the repeat content, so matching on it can remove part of the effect under test. It is reported as a sensitivity beside the mappability/GC null, which remains the primary matched test, as in the registered controls.
- This measures coincidence, not causation. It complements rather than replaces the registered repeat-aware null, which asks whether the concentration count survives conditioning on the merged repeat annotation.

# Feature coincidence of concentrated LOH windows

Post hoc and descriptive: the classes and the direction were chosen after the concentration result was seen. Not a registered test.

- Input atlas: `data/validation/window_sensitivity/atlas_A_50000.tsv.gz` (SHA-256 `a02579c253da4b1c463ec9068b4774968abbd30f3b4977659809fc423f4b49f8`)
- Annotation: `data/reference/calb.gff` (SHA-256 `18c30038a4bac1aec2af44c6889aaf538e8e783dc40a4e9e24b678850e72abac`)
- Reference FASTA: `data/reference/calb.fa` (SHA-256 `9f067c1baa920a90179c8addc517bad246b55acac94701b08e13872bb1f65e91`)
- Runs: 42; recurrent windows: 288; polymorphic (concentrated) windows: 40
- Primary null: within-contig circular shift of (polymorphic label, LOH count, assessed count), one independent offset per contig; 10,000 permutations, seed 20261221
- Matched null: shuffle of the same vector within (contig, unique-20-mer tercile, GC tercile) strata (3 bins each); 65 strata, median size 4, min 1, movable fraction 0.96
- Coverage-matched null: shuffle within (contig, unique-20-mer tercile, GC tercile, covered-fraction tercile) strata; 118 strata, median size 2, min 1, movable fraction 0.81

## Feature classes

| class | intervals | annotated bp | windows overlapping | of universe |
|---|---:|---:|---:|---:|
| centromere | 8 | 26,782 | 8 | 2.8% |
| major_repeat_sequence | 11 | 114,723 | 15 | 5.2% |
| ltr | 127 | 45,171 | 92 | 31.9% |
| mge | 12 | 53,591 | 12 | 4.2% |

Derived classes (not GFF annotation):

- `any_annotated_feature`: union of the annotated GFF classes; 109 of 288 recurrent windows overlap it.
- `mappability_suspect`: 27 windows withheld as mappability-suspect in `data/atlas_merged/atlas_mappability_suspect_windows.tsv` (unmappable repeat array, not biology); 7 of 288 recurrent windows overlap it.
- `subtelomere_50kb`: first and last 50,000 bp of each FASTA contig (telomere-proximal; derived, not annotated); 24 of 288 recurrent windows overlap it.

## Coincidence with concentrated windows, primary null

Observed: polymorphic windows overlapping the class. Expected: the contig-preserving expectation. p is two-sided; the direction column reads the tail.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 109 | 5 | 14.8 | 0.34 | 0.0002 | 0.0042 | 0.17 | 0.0046 | 0.0828 | depleted |
| centromere | 8 | 0 | 1.1 | 0.00 | 0.5511 | 1.0000 | 0.00 | 0.5511 | 1.0000 | depleted |
| ltr | 92 | 4 | 12.4 | 0.32 | 0.0006 | 0.0120 | 0.47 | 0.0218 | 0.3536 | depleted |
| major_repeat_sequence | 15 | 0 | 1.9 | 0.00 | 0.2716 | 1.0000 | 0.00 | 0.2716 | 1.0000 | depleted |
| mappability_suspect | 7 | 5 | 1.5 | 3.29 | 0.2624 | 1.0000 | 3.62 | 0.0860 | 1.0000 | enriched |
| mge | 12 | 1 | 1.9 | 0.53 | 0.7919 | 1.0000 | 0.25 | 0.4470 | 1.0000 | depleted |
| subtelomere_50kb | 24 | 5 | 3.4 | 1.45 | 0.5811 | 1.0000 | 0.90 | 0.9827 | 1.0000 | enriched |

## Coincidence, mappability- and GC-matched null

Same statistics, with the window vector shuffled within (contig, unique-20-mer tercile, GC tercile) strata. This asks whether a feature result survives matching on the confound that repeat-rich windows cannot be called cleanly.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 109 | 5 | 9.1 | 0.55 | 0.0630 | 1.0000 | 0.48 | 0.1342 | 1.0000 | depleted |
| centromere | 8 | 0 | 1.7 | 0.00 | 0.1898 | 1.0000 | 0.00 | 0.1898 | 1.0000 | depleted |
| ltr | 92 | 4 | 7.6 | 0.52 | 0.0814 | 1.0000 | 0.83 | 0.6529 | 1.0000 | depleted |
| major_repeat_sequence | 15 | 0 | 0.2 | 0.00 | 1.0000 | 1.0000 | 0.00 | 1.0000 | 1.0000 | depleted |
| mappability_suspect | 7 | 5 | 1.7 | 2.90 | 0.0064 | 0.1152 | 3.04 | 0.0040 | 0.0800 | enriched |
| mge | 12 | 1 | 0.5 | 1.84 | 0.9679 | 1.0000 | 2.06 | 0.7933 | 1.0000 | enriched |
| subtelomere_50kb | 24 | 5 | 3.2 | 1.55 | 0.2208 | 1.0000 | 1.75 | 0.1322 | 1.0000 | enriched |

## LOH burden at features

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm | LOH share | window share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 1.20% | 2.97% | -0.0177 | -0.0011 | 0.0038 | 0.0722 | 18.89% | 37.85% |
| centromere | 0.00% | 2.39% | -0.0239 | 0.0004 | 0.0662 | 0.9267 | 0.00% | 2.78% |
| ltr | 1.23% | 2.81% | -0.0158 | -0.0014 | 0.0208 | 0.3536 | 16.30% | 31.94% |
| major_repeat_sequence | 0.00% | 2.44% | -0.0244 | -0.0035 | 0.0294 | 0.4410 | 0.00% | 5.21% |
| mappability_suspect | 15.62% | 1.98% | 0.1364 | 0.0148 | 0.0838 | 1.0000 | 16.67% | 2.43% |
| mge | 1.83% | 2.34% | -0.0051 | 0.0042 | 0.6513 | 1.0000 | 2.59% | 4.17% |
| subtelomere_50kb | 5.28% | 2.06% | 0.0322 | 0.0007 | 0.0730 | 0.9489 | 18.52% | 8.33% |

### LOH burden, matched null

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |
|---|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 1.20% | 2.97% | -0.0177 | -0.0131 | 0.3476 | 1.0000 |
| centromere | 0.00% | 2.39% | -0.0239 | 0.0140 | 0.1362 | 1.0000 |
| ltr | 1.23% | 2.81% | -0.0158 | -0.0118 | 0.4356 | 1.0000 |
| major_repeat_sequence | 0.00% | 2.44% | -0.0244 | -0.0192 | 0.1866 | 1.0000 |
| mappability_suspect | 15.62% | 1.98% | 0.1364 | 0.0156 | 0.0002 | 0.0042 |
| mge | 1.83% | 2.34% | -0.0051 | -0.0142 | 0.3522 | 1.0000 |
| subtelomere_50kb | 5.28% | 2.06% | 0.0322 | 0.0032 | 0.0052 | 0.0988 |

## Coincidence, coverage-inclusive matched null

Same statistics, with covered-fraction tercile added to the matching. Depth and mappability are different things, and this is the null that holds both fixed.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 109 | 5 | 7.5 | 0.66 | 0.1802 | 1.0000 | 0.47 | 0.0832 | 1.0000 | depleted |
| centromere | 8 | 0 | 1.7 | 0.00 | 0.1912 | 1.0000 | 0.00 | 0.1912 | 1.0000 | depleted |
| ltr | 92 | 4 | 5.8 | 0.69 | 0.3522 | 1.0000 | 0.82 | 0.4160 | 1.0000 | depleted |
| major_repeat_sequence | 15 | 0 | 0.0 | n/a | 1.0000 | 1.0000 | n/a | 1.0000 | 1.0000 | at null |
| mappability_suspect | 7 | 5 | 3.8 | 1.33 | 0.3774 | 1.0000 | 1.45 | 0.1884 | 1.0000 | enriched |
| mge | 12 | 1 | 1.0 | 1.00 | 1.0000 | 1.0000 | 1.00 | 1.0000 | 1.0000 | at null |
| subtelomere_50kb | 24 | 5 | 3.4 | 1.49 | 0.2514 | 1.0000 | 1.62 | 0.2348 | 1.0000 | enriched |

### LOH burden, coverage-inclusive matched null

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |
|---|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 1.20% | 2.97% | -0.0177 | -0.0151 | 0.5147 | 1.0000 |
| centromere | 0.00% | 2.39% | -0.0239 | 0.0101 | 0.1564 | 1.0000 |
| ltr | 1.23% | 2.81% | -0.0158 | -0.0147 | 0.7961 | 1.0000 |
| major_repeat_sequence | 0.00% | 2.44% | -0.0244 | -0.0220 | 0.2438 | 1.0000 |
| mappability_suspect | 15.62% | 1.98% | 0.1364 | 0.0719 | 0.1218 | 1.0000 |
| mge | 1.83% | 2.34% | -0.0051 | -0.0036 | 0.3602 | 1.0000 |
| subtelomere_50kb | 5.28% | 2.06% | 0.0322 | 0.0063 | 0.0150 | 0.3150 |

## LOH rate vs sequence covariates (descriptive)

Spearman rho between per-window LOH rate and the covariate, under the same within-contig rotation null.

| covariate | rho | null mean | p (two-sided) | Holm | windows |
|---|---:|---:|---:|---:|---:|
| unique_kmer_fraction | 0.228 | -0.043 | 0.0002 | 0.0006 | 288 |
| gc_fraction | 0.210 | 0.009 | 0.0010 | 0.0020 | 288 |
| distance_to_contig_end_bp | -0.175 | -0.006 | 0.1212 | 0.1212 | 288 |

## Distance to nearest feature (bp)

| class | polymorphic median | other median | polymorphic < 10 kb | other < 10 kb |
|---|---:|---:|---:|---:|
| any_annotated_feature | 36326 | 8772 | 11/40 | 127/248 |
| centromere | 583042 | 431957 | 0/40 | 10/248 |
| ltr | 44470 | 19008 | 9/40 | 111/248 |
| major_repeat_sequence | 693516 | 359760 | 1/40 | 17/248 |
| mappability_suspect | 0 | 875000 | 6/10 | 3/36 |
| mge | 235,155 | 365,880 | 2/39 | 13/225 |
| subtelomere_50kb | 142768 | 400000 | 11/40 | 22/248 |

## LOH by distance band (descriptive)

Strict overlap can miss a hotspot that acts at range, and coarse windows dilute short features. Rates are assessed-weighted.

| class | band | windows | polymorphic | LOH rate |
|---|---|---:|---:|---:|
| any_annotated_feature | overlap | 109 | 5 | 1.20% |
| any_annotated_feature | 1-10 kb | 29 | 6 | 3.66% |
| any_annotated_feature | 10-50 kb | 80 | 14 | 2.63% |
| any_annotated_feature | beyond 50 kb | 70 | 15 | 3.07% |
| centromere | overlap | 8 | 0 | 0.00% |
| centromere | 1-10 kb | 2 | 0 | 1.19% |
| centromere | 10-50 kb | 14 | 0 | 0.00% |
| centromere | beyond 50 kb | 264 | 40 | 2.52% |
| ltr | overlap | 92 | 4 | 1.23% |
| ltr | 1-10 kb | 28 | 5 | 3.27% |
| ltr | 10-50 kb | 75 | 14 | 2.64% |
| ltr | beyond 50 kb | 93 | 17 | 2.80% |
| major_repeat_sequence | overlap | 15 | 0 | 0.00% |
| major_repeat_sequence | 1-10 kb | 3 | 1 | 5.08% |
| major_repeat_sequence | 10-50 kb | 19 | 0 | 0.27% |
| major_repeat_sequence | beyond 50 kb | 251 | 39 | 2.57% |
| mappability_suspect | overlap | 9 | 6 | 13.04% |
| mappability_suspect | 1-10 kb | 0 | 0 | n/a |
| mappability_suspect | 10-50 kb | 1 | 1 | 4.76% |
| mappability_suspect | beyond 50 kb | 36 | 3 | 1.50% |
| mge | overlap | 12 | 1 | 1.83% |
| mge | 1-10 kb | 3 | 1 | 1.60% |
| mge | 10-50 kb | 17 | 5 | 5.16% |
| mge | beyond 50 kb | 232 | 32 | 2.34% |
| subtelomere_50kb | overlap | 32 | 11 | 5.85% |
| subtelomere_50kb | 1-10 kb | 1 | 0 | 0.00% |
| subtelomere_50kb | 10-50 kb | 15 | 4 | 4.72% |
| subtelomere_50kb | beyond 50 kb | 240 | 25 | 1.71% |

## Class covariates (descriptive)

Het calls per kb of covered sequence is the paralog-artefact diagnostic: low LOH with high het density may mean the class cannot be mapped cleanly, not that it is heterozygous.

| class | GC in | GC out | unique 20-mers in | out | het/kb in | out | hom/kb in | out | covered in | out |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 0.3334 | 0.3362 | 0.9592 | 0.9847 | 6.0 | 5.5 | 2.2 | 2.2 | 0.9838 | 0.9891 |
| centromere | 0.3502 | 0.3347 | 0.9806 | 0.9749 | 6.6 | 5.6 | 2.3 | 2.2 | 0.9897 | 0.9870 |
| ltr | 0.3336 | 0.3358 | 0.9645 | 0.9800 | 5.7 | 5.6 | 2.2 | 2.2 | 0.9840 | 0.9886 |
| major_repeat_sequence | 0.3238 | 0.3357 | 0.8840 | 0.9800 | 8.7 | 5.5 | 2.1 | 2.2 | 0.9771 | 0.9876 |
| mappability_suspect | 0.3448 | 0.3349 | 0.9834 | 0.9748 | 0.1 | 5.8 | 1.1 | 2.2 | 0.9915 | 0.9870 |
| mge | 0.3327 | 0.3352 | 0.9473 | 0.9762 | 6.7 | 5.6 | 2.2 | 2.2 | 0.9835 | 0.9873 |
| subtelomere_50kb | 0.3843 | 0.3306 | 0.9096 | 0.9810 | 3.8 | 5.8 | 2.1 | 2.2 | 0.9805 | 0.9877 |

## Telomere distance decay (descriptive)

LOH rate by distance from the window to the nearest contig end, so the scale is measured rather than assumed by a 50-kb cutoff. The C. albicans assembly is chromosome-level, so contig ends are telomeres.

| distance to end | windows | polymorphic | LOH rate |
|---|---:|---:|---:|
| 0-10 kb | 17 | 2 | 2.88% |
| 10-20 kb | 0 | 0 | n/a |
| 20-30 kb | 0 | 0 | n/a |
| 30-40 kb | 4 | 1 | 7.45% |
| 40-50 kb | 11 | 8 | 9.57% |
| 50-60 kb | 1 | 0 | 0.00% |
| 60-70 kb | 0 | 0 | n/a |
| 70-80 kb | 0 | 0 | n/a |
| 80-90 kb | 4 | 1 | 5.45% |
| 90-100 kb | 11 | 3 | 4.44% |
| 100-200 kb | 32 | 6 | 3.44% |
| beyond 200 kb | 208 | 19 | 1.45% |

Omitting any single chromosome end leaves the subtelomeric LOH-burden difference between 0.0118 and 0.0372 (observed 0.0322).

## LOH mode: universal versus mixed (descriptive)

A *universal* LOH window is LOH in every run that assessed it (zero heterozygous runs); a *mixed* window is LOH in some runs and heterozygous in others. Universal LOH can be fixed homozygosity -- including divergence from a haploid reference of a diploid genome -- rather than recurrent rearrangement, so the split says which reading a class's LOH supports.

| class | windows | universal LOH | mixed LOH | LOH obs | share from universal |
|---|---:|---:|---:|---:|---:|
| any_annotated_feature | 109 | 0 | 15 | 51 | 0.00% |
| centromere | 8 | 0 | 0 | 0 | n/a |
| ltr | 92 | 0 | 14 | 44 | 0.00% |
| major_repeat_sequence | 15 | 0 | 0 | 0 | n/a |
| mappability_suspect | 7 | 0 | 5 | 45 | 0.00% |
| mge | 12 | 0 | 1 | 7 | 0.00% |
| subtelomere_50kb | 24 | 0 | 7 | 50 | 0.00% |

## LOH tract lengths near chromosome ends versus interior

A tract is a run of coordinate-adjacent LOH windows within one run and contig; near is within 200,000 bp of a contig end. Long end tracts would point to whole-arm loss or break-induced replication, isolated windows to local LOH.

| region | tracts | median bp | total LOH bp | fraction >= 100 kb | max bp |
|---|---:|---:|---:|---:|---:|
| near contig end | 108 | 50000 | 7,880,490 | 29.63% | 300,000 |
| interior | 82 | 50000 | 5,450,000 | 19.51% | 200,000 |

## Per-run consistency (descriptive)

For each class, the LOH-rate difference (inside minus outside) is recomputed per isolate and then summarised across isolates. The pooled burden could be carried by a few isolates; this counts them instead.

| class | runs | median delta | fraction of runs positive |
|---|---:|---:|---:|
| any_annotated_feature | 42 | 0.0000 | 9.52% |
| centromere | 42 | -0.0036 | 0.00% |
| ltr | 42 | 0.0000 | 11.90% |
| major_repeat_sequence | 42 | -0.0037 | 0.00% |
| mappability_suspect | 42 | 0.0000 | 45.24% |
| mge | 42 | 0.0000 | 11.90% |
| subtelomere_50kb | 42 | 0.0000 | 42.86% |

## Leave-one-contig-out (descriptive)

Obs/exp coincidence recomputed with each contig dropped. A wide range means one chromosome carries the class result.

| class | min obs/exp | max obs/exp | widest drop |
|---|---:|---:|---|
| any_annotated_feature | 0.18 | 0.42 | NC_032096.1 |
| centromere | 0.00 | 0.00 | NC_032089.1 |
| ltr | 0.11 | 0.40 | NC_032096.1 |
| major_repeat_sequence | 0.00 | 0.00 | NC_032089.1 |
| mappability_suspect | 3.29 | 3.29 | NC_032089.1 |
| mge | 0.00 | 0.81 | NC_032091.1 |
| subtelomere_50kb | 1.01 | 1.72 | NC_032095.1 |

## By contig (descriptive)

Where the concentration sits when no annotated class carries it: windows, polymorphic windows and assessed-weighted LOH rate per contig, with the number of windows overlapping each class.

| contig | windows | polymorphic | LOH rate | centromere | major_repeat_sequence | ltr | mge |
|---|---:|---:|---:|---:|---:|---:|---:|
| NC_032089.1 | 64 | 1 | 0.54% | 1 | 1 | 18 | 2 |
| NC_032090.1 | 45 | 8 | 2.10% | 1 | 2 | 14 | 2 |
| NC_032091.1 | 36 | 12 | 6.64% | 1 | 1 | 9 | 1 |
| NC_032092.1 | 33 | 2 | 0.45% | 1 | 4 | 12 | 1 |
| NC_032093.1 | 24 | 1 | 0.41% | 1 | 2 | 9 | 0 |
| NC_032094.1 | 21 | 3 | 1.31% | 1 | 1 | 7 | 1 |
| NC_032095.1 | 19 | 3 | 3.75% | 1 | 2 | 8 | 2 |
| NC_032096.1 | 46 | 10 | 3.84% | 1 | 2 | 15 | 3 |

## Limits

- Windows are not independent and 10-kb windows are coarse: a class with short intervals is diluted, so a null result is not evidence that the feature is irrelevant at finer scale. The distance-band table is the guard against a range-acting effect.
- The rotation null preserves per-contig label patterns and LOH counts but wraps around contig ends; with eight contigs the seam cost is small. The matched null preserves counts within strata but not spatial autocorrelation, so it is a sensitivity, not the primary test.
- Mappability matching cannot fix a class that is unmappable in every stratum; it shows whether the result depends on the confound, not that no confound remains. The unique-20-mer proxy is measured against the assembly, so a collapsed multi-copy array can look unique: the mappability-suspect class has a *higher* unique-k-mer fraction than the rest of the universe.
- The coverage-inclusive matched null may over-control: low coverage in a repeat array is downstream of the repeat content, so matching on it can remove part of the effect under test. It is reported as a sensitivity beside the mappability/GC null, which remains the primary matched test, as in the registered controls.
- This measures coincidence, not causation. It complements rather than replaces the registered repeat-aware null, which asks whether the concentration count survives conditioning on the merged repeat annotation.

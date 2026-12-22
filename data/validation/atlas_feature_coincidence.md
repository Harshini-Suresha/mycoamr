# Feature coincidence of concentrated LOH windows

Post hoc and descriptive: the classes and the direction were chosen after the concentration result was seen. Not a registered test.

- Input atlas: `data/atlas_merged/atlas_A.windows.tsv.gz` (SHA-256 `0b874ed34cb443ccef89cd7afea35ec40b310bd65cb929887aa133b4f3f3c482`)
- Annotation: `data/reference/calb.gff` (SHA-256 `18c30038a4bac1aec2af44c6889aaf538e8e783dc40a4e9e24b678850e72abac`)
- Reference FASTA: `data/reference/calb.fa` (SHA-256 `9f067c1baa920a90179c8addc517bad246b55acac94701b08e13872bb1f65e91`)
- Runs: 42; recurrent windows: 1,432; polymorphic (concentrated) windows: 814
- Primary null: within-contig circular shift of (polymorphic label, LOH count, assessed count), one independent offset per contig; 10,000 permutations, seed 20261221
- Matched null: shuffle of the same vector within (contig, unique-20-mer tercile, GC tercile) strata (3 bins each); 72 strata, median size 18, min 1, movable fraction 1.00
- Coverage-matched null: shuffle within (contig, unique-20-mer tercile, GC tercile, covered-fraction tercile) strata; 183 strata, median size 5, min 1, movable fraction 0.97

## Feature classes

| class | intervals | annotated bp | windows overlapping | of universe |
|---|---:|---:|---:|---:|
| centromere | 8 | 26,782 | 11 | 0.8% |
| major_repeat_sequence | 11 | 114,723 | 23 | 1.6% |
| ltr | 127 | 45,171 | 117 | 8.2% |
| mge | 12 | 53,591 | 15 | 1.0% |

Derived classes (not GFF annotation):

- `any_annotated_feature`: union of the annotated GFF classes; 151 of 1,432 recurrent windows overlap it.
- `mappability_suspect`: 27 windows withheld as mappability-suspect in `data/atlas_merged/atlas_mappability_suspect_windows.tsv` (unmappable repeat array, not biology); 27 of 1,432 recurrent windows overlap it.
- `subtelomere_50kb`: first and last 50,000 bp of each FASTA contig (telomere-proximal; derived, not annotated); 88 of 1,432 recurrent windows overlap it.

## Coincidence with concentrated windows, primary null

Observed: polymorphic windows overlapping the class. Expected: the contig-preserving expectation. p is two-sided; the direction column reads the tail.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 151 | 65 | 87.3 | 0.74 | 0.0004 | 0.0068 | 0.35 | 0.0002 | 0.0042 | depleted |
| centromere | 11 | 4 | 6.4 | 0.62 | 0.2776 | 1.0000 | 0.60 | 0.1782 | 1.0000 | depleted |
| ltr | 117 | 57 | 66.9 | 0.85 | 0.0644 | 0.6439 | 0.85 | 0.0734 | 0.6439 | depleted |
| major_repeat_sequence | 23 | 2 | 13.6 | 0.15 | 0.0002 | 0.0042 | 0.02 | 0.0002 | 0.0042 | depleted |
| mappability_suspect | 27 | 27 | 18.5 | 1.46 | 0.0710 | 0.6439 | 1.46 | 0.0710 | 0.6439 | enriched |
| mge | 15 | 4 | 8.9 | 0.45 | 0.0236 | 0.3068 | 0.49 | 0.0506 | 0.5565 | depleted |
| subtelomere_50kb | 88 | 63 | 51.7 | 1.22 | 0.2094 | 1.0000 | 1.20 | 0.2366 | 1.0000 | enriched |

## Coincidence, mappability- and GC-matched null

Same statistics, with the window vector shuffled within (contig, unique-20-mer tercile, GC tercile) strata. This asks whether a feature result survives matching on the confound that repeat-rich windows cannot be called cleanly.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 151 | 65 | 67.9 | 0.96 | 0.6051 | 1.0000 | 0.46 | 0.0002 | 0.0042 | depleted |
| centromere | 11 | 4 | 7.7 | 0.52 | 0.0102 | 0.1224 | 0.50 | 0.0118 | 0.1298 | depleted |
| ltr | 117 | 57 | 50.7 | 1.12 | 0.1938 | 1.0000 | 1.11 | 0.2826 | 1.0000 | enriched |
| major_repeat_sequence | 23 | 2 | 9.2 | 0.22 | 0.0008 | 0.0104 | 0.03 | 0.0002 | 0.0042 | depleted |
| mappability_suspect | 27 | 27 | 19.8 | 1.36 | 0.0004 | 0.0064 | 1.36 | 0.0004 | 0.0064 | enriched |
| mge | 15 | 4 | 6.5 | 0.61 | 0.2396 | 1.0000 | 0.73 | 0.4478 | 1.0000 | depleted |
| subtelomere_50kb | 88 | 63 | 60.6 | 1.04 | 0.5839 | 1.0000 | 1.03 | 0.6177 | 1.0000 | enriched |

## LOH burden at features

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm | LOH share | window share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 8.01% | 10.93% | -0.0292 | 0.0039 | 0.0028 | 0.0448 | 7.75% | 10.54% |
| centromere | 3.55% | 10.68% | -0.0713 | -0.0017 | 0.0410 | 0.4920 | 0.25% | 0.77% |
| ltr | 9.32% | 10.74% | -0.0142 | 0.0016 | 0.2788 | 1.0000 | 6.96% | 8.17% |
| major_repeat_sequence | 0.96% | 10.78% | -0.0982 | 0.0082 | 0.0002 | 0.0042 | 0.14% | 1.61% |
| mappability_suspect | 64.64% | 9.58% | 0.5506 | 0.0635 | 0.0096 | 0.1344 | 11.59% | 1.89% |
| mge | 6.72% | 10.66% | -0.0394 | 0.0149 | 0.1954 | 1.0000 | 0.55% | 1.05% |
| subtelomere_50kb | 22.09% | 9.89% | 0.1220 | 0.0057 | 0.0054 | 0.0810 | 12.54% | 6.15% |

### LOH burden, matched null

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |
|---|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 8.01% | 10.93% | -0.0292 | -0.0200 | 0.3354 | 1.0000 |
| centromere | 3.55% | 10.68% | -0.0713 | 0.0370 | 0.0006 | 0.0084 |
| ltr | 9.32% | 10.74% | -0.0142 | -0.0238 | 0.3922 | 1.0000 |
| major_repeat_sequence | 0.96% | 10.78% | -0.0982 | -0.0294 | 0.0002 | 0.0042 |
| mappability_suspect | 64.64% | 9.58% | 0.5506 | 0.1028 | 0.0002 | 0.0042 |
| mge | 6.72% | 10.66% | -0.0394 | -0.0187 | 0.5657 | 1.0000 |
| subtelomere_50kb | 22.09% | 9.89% | 0.1220 | 0.0474 | 0.0002 | 0.0042 |

## Coincidence, coverage-inclusive matched null

Same statistics, with covered-fraction tercile added to the matching. Depth and mappability are different things, and this is the null that holds both fixed.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| any_annotated_feature | 151 | 65 | 65.0 | 1.00 | 1.0000 | 1.0000 | 0.57 | 0.0004 | 0.0068 | enriched |
| centromere | 11 | 4 | 7.2 | 0.55 | 0.0138 | 0.1794 | 0.55 | 0.0256 | 0.3072 | depleted |
| ltr | 117 | 57 | 51.1 | 1.12 | 0.1640 | 1.0000 | 1.13 | 0.1444 | 1.0000 | enriched |
| major_repeat_sequence | 23 | 2 | 6.2 | 0.32 | 0.0266 | 0.3072 | 0.05 | 0.0010 | 0.0160 | depleted |
| mappability_suspect | 27 | 27 | 20.7 | 1.31 | 0.0002 | 0.0042 | 1.31 | 0.0002 | 0.0042 | enriched |
| mge | 15 | 4 | 5.2 | 0.77 | 0.6301 | 1.0000 | 0.93 | 0.9105 | 1.0000 | depleted |
| subtelomere_50kb | 88 | 63 | 57.1 | 1.10 | 0.0608 | 0.5799 | 1.10 | 0.0580 | 0.5799 | enriched |

### LOH burden, coverage-inclusive matched null

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |
|---|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 8.01% | 10.93% | -0.0292 | -0.0251 | 0.6315 | 1.0000 |
| centromere | 3.55% | 10.68% | -0.0713 | 0.0140 | 0.0014 | 0.0210 |
| ltr | 9.32% | 10.74% | -0.0142 | -0.0225 | 0.3930 | 1.0000 |
| major_repeat_sequence | 0.96% | 10.78% | -0.0982 | -0.0627 | 0.0096 | 0.1344 |
| mappability_suspect | 64.64% | 9.58% | 0.5506 | 0.1569 | 0.0002 | 0.0042 |
| mge | 6.72% | 10.66% | -0.0394 | -0.0231 | 0.5667 | 1.0000 |
| subtelomere_50kb | 22.09% | 9.89% | 0.1220 | 0.0443 | 0.0002 | 0.0042 |

## LOH rate vs sequence covariates (descriptive)

Spearman rho between per-window LOH rate and the covariate, under the same within-contig rotation null.

| covariate | rho | null mean | p (two-sided) | Holm | windows |
|---|---:|---:|---:|---:|---:|
| unique_kmer_fraction | 0.369 | -0.022 | 0.0002 | 0.0006 | 1,432 |
| gc_fraction | 0.288 | 0.008 | 0.0002 | 0.0006 | 1,432 |
| distance_to_contig_end_bp | -0.324 | -0.061 | 0.0352 | 0.0352 | 1,432 |

## Distance to nearest feature (bp)

| class | polymorphic median | other median | polymorphic < 10 kb | other < 10 kb |
|---|---:|---:|---:|---:|
| any_annotated_feature | 35756 | 26432 | 176/814 | 183/618 |
| centromere | 603426 | 349812 | 12/814 | 15/618 |
| ltr | 42799 | 38712 | 153/814 | 149/618 |
| major_repeat_sequence | 588901 | 303097 | 11/814 | 34/618 |
| mappability_suspect | 730,000 | 765000 | 35/157 | 1/72 |
| mge | 321,428 | 451,662 | 17/739 | 21/573 |
| subtelomere_50kb | 320000 | 500000 | 77/814 | 27/618 |

## LOH by distance band (descriptive)

Strict overlap can miss a hotspot that acts at range, and coarse windows dilute short features. Rates are assessed-weighted.

| class | band | windows | polymorphic | LOH rate |
|---|---|---:|---:|---:|
| any_annotated_feature | overlap | 151 | 65 | 8.01% |
| any_annotated_feature | 1-10 kb | 208 | 111 | 10.73% |
| any_annotated_feature | 10-50 kb | 562 | 319 | 11.25% |
| any_annotated_feature | beyond 50 kb | 511 | 319 | 10.66% |
| centromere | overlap | 11 | 4 | 3.55% |
| centromere | 1-10 kb | 16 | 8 | 4.02% |
| centromere | 10-50 kb | 64 | 23 | 4.48% |
| centromere | beyond 50 kb | 1,341 | 779 | 11.06% |
| ltr | overlap | 117 | 57 | 9.32% |
| ltr | 1-10 kb | 185 | 96 | 10.85% |
| ltr | 10-50 kb | 505 | 297 | 11.43% |
| ltr | beyond 50 kb | 625 | 364 | 10.15% |
| major_repeat_sequence | overlap | 23 | 2 | 0.96% |
| major_repeat_sequence | 1-10 kb | 22 | 9 | 7.16% |
| major_repeat_sequence | 10-50 kb | 88 | 36 | 6.87% |
| major_repeat_sequence | beyond 50 kb | 1,299 | 767 | 11.10% |
| mappability_suspect | overlap | 36 | 35 | 56.85% |
| mappability_suspect | 1-10 kb | 3 | 3 | 20.63% |
| mappability_suspect | 10-50 kb | 6 | 6 | 24.80% |
| mappability_suspect | beyond 50 kb | 184 | 113 | 8.50% |
| mge | overlap | 15 | 4 | 6.72% |
| mge | 1-10 kb | 23 | 13 | 9.52% |
| mge | 10-50 kb | 83 | 48 | 12.83% |
| mge | beyond 50 kb | 1,191 | 674 | 10.69% |
| subtelomere_50kb | overlap | 96 | 71 | 22.69% |
| subtelomere_50kb | 1-10 kb | 16 | 14 | 27.40% |
| subtelomere_50kb | 10-50 kb | 64 | 50 | 22.65% |
| subtelomere_50kb | beyond 50 kb | 1,256 | 679 | 8.89% |

## Class covariates (descriptive)

Het calls per kb of covered sequence is the paralog-artefact diagnostic: low LOH with high het density may mean the class cannot be mapped cleanly, not that it is heterozygous.

| class | GC in | GC out | unique 20-mers in | out | het/kb in | out | hom/kb in | out | covered in | out |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| any_annotated_feature | 0.3378 | 0.3344 | 0.8955 | 0.9845 | 7.2 | 5.5 | 2.3 | 2.3 | 0.9755 | 0.9876 |
| centromere | 0.3603 | 0.3345 | 0.9518 | 0.9753 | 10.0 | 5.6 | 3.5 | 2.2 | 0.9815 | 0.9864 |
| ltr | 0.3372 | 0.3345 | 0.9326 | 0.9789 | 5.9 | 5.7 | 2.3 | 2.3 | 0.9783 | 0.9871 |
| major_repeat_sequence | 0.3334 | 0.3348 | 0.6581 | 0.9803 | 13.8 | 5.6 | 2.1 | 2.3 | 0.9553 | 0.9869 |
| mappability_suspect | 0.3447 | 0.3345 | 0.9894 | 0.9749 | 0.1 | 5.8 | 1.0 | 2.3 | 0.9934 | 0.9862 |
| mge | 0.3329 | 0.3347 | 0.9351 | 0.9756 | 6.6 | 5.7 | 2.0 | 2.3 | 0.9729 | 0.9865 |
| subtelomere_50kb | 0.3937 | 0.3309 | 0.8941 | 0.9805 | 3.9 | 5.8 | 2.3 | 2.3 | 0.9842 | 0.9865 |

## Telomere distance decay (descriptive)

LOH rate by distance from the window to the nearest contig end, so the scale is measured rather than assumed by a 50-kb cutoff. The C. albicans assembly is chromosome-level, so contig ends are telomeres.

| distance to end | windows | polymorphic | LOH rate |
|---|---:|---:|---:|
| 0-10 kb | 32 | 14 | 13.80% |
| 10-20 kb | 16 | 13 | 25.74% |
| 20-30 kb | 16 | 15 | 23.81% |
| 30-40 kb | 16 | 14 | 28.31% |
| 40-50 kb | 16 | 15 | 29.66% |
| 50-60 kb | 16 | 14 | 27.40% |
| 60-70 kb | 16 | 14 | 25.30% |
| 70-80 kb | 16 | 11 | 23.50% |
| 80-90 kb | 16 | 14 | 24.14% |
| 90-100 kb | 16 | 11 | 17.64% |
| 100-200 kb | 160 | 116 | 15.72% |
| beyond 200 kb | 1,096 | 563 | 7.89% |

Omitting any single chromosome end leaves the subtelomeric LOH-burden difference between 0.0928 and 0.1367 (observed 0.1220).

## LOH mode: universal versus mixed (descriptive)

A *universal* LOH window is LOH in every run that assessed it (zero heterozygous runs); a *mixed* window is LOH in some runs and heterozygous in others. Universal LOH can be fixed homozygosity -- including divergence from a haploid reference of a diploid genome -- rather than recurrent rearrangement, so the split says which reading a class's LOH supports.

| class | windows | universal LOH | mixed LOH | LOH obs | share from universal |
|---|---:|---:|---:|---:|---:|
| any_annotated_feature | 151 | 0 | 91 | 490 | 0.00% |
| centromere | 11 | 0 | 9 | 16 | 0.00% |
| ltr | 117 | 0 | 80 | 440 | 0.00% |
| major_repeat_sequence | 23 | 0 | 2 | 9 | 0.00% |
| mappability_suspect | 27 | 0 | 27 | 733 | 0.00% |
| mge | 15 | 0 | 6 | 35 | 0.00% |
| subtelomere_50kb | 88 | 0 | 69 | 793 | 0.00% |

## LOH tract lengths near chromosome ends versus interior

A tract is a run of coordinate-adjacent LOH windows within one run and contig; near is within 200,000 bp of a contig end. Long end tracts would point to whole-arm loss or break-induced replication, isolated windows to local LOH.

| region | tracts | median bp | total LOH bp | fraction >= 100 kb | max bp |
|---|---:|---:|---:|---:|---:|
| near contig end | 1,042 | 20000 | 28,730,781 | 4.61% | 330,000 |
| terminal-anchored, near end | 59 | 13,292 | 2,090,781 | 11.86% | 216,237 |
| not anchored, near end | 983 | 20,000 | 26,640,000 | 4.17% | 330,000 |
| interior | 1,485 | 10,000 | 34,250,000 | 1.75% | 250,000 |

Terminal-anchored tracts carry 7.28% of near-end LOH bp.

## Per-run consistency (descriptive)

For each class, the LOH-rate difference (inside minus outside) is recomputed per isolate and then summarised across isolates. The pooled burden could be carried by a few isolates; this counts them instead.

| class | runs | median delta | fraction of runs positive |
|---|---:|---:|---:|
| any_annotated_feature | 42 | -0.0068 | 40.48% |
| centromere | 42 | -0.0521 | 9.52% |
| ltr | 42 | 0.0029 | 54.76% |
| major_repeat_sequence | 42 | -0.0762 | 2.38% |
| mappability_suspect | 42 | 0.5818 | 100.00% |
| mge | 42 | -0.0289 | 16.67% |
| subtelomere_50kb | 42 | 0.0972 | 100.00% |

## Leave-one-contig-out (descriptive)

Obs/exp coincidence recomputed with each contig dropped. A wide range means one chromosome carries the class result.

| class | min obs/exp | max obs/exp | widest drop |
|---|---:|---:|---|
| any_annotated_feature | 0.71 | 0.78 | NC_032096.1 |
| centromere | 0.39 | 0.74 | NC_032093.1 |
| ltr | 0.78 | 0.88 | NC_032096.1 |
| major_repeat_sequence | 0.08 | 0.20 | NC_032091.1 |
| mappability_suspect | 1.46 | 1.46 | NC_032089.1 |
| mge | 0.36 | 0.65 | NC_032094.1 |
| subtelomere_50kb | 1.20 | 1.28 | NC_032090.1 |

## By contig (descriptive)

Where the concentration sits when no annotated class carries it: windows, polymorphic windows and assessed-weighted LOH rate per contig, with the number of windows overlapping each class.

| contig | windows | polymorphic | LOH rate | centromere | major_repeat_sequence | ltr | mge |
|---|---:|---:|---:|---:|---:|---:|---:|
| NC_032089.1 | 319 | 143 | 5.15% | 1 | 2 | 22 | 2 |
| NC_032090.1 | 224 | 117 | 8.30% | 2 | 2 | 19 | 2 |
| NC_032091.1 | 180 | 132 | 19.70% | 1 | 2 | 9 | 1 |
| NC_032092.1 | 161 | 61 | 4.56% | 1 | 4 | 14 | 2 |
| NC_032093.1 | 120 | 75 | 9.05% | 2 | 3 | 10 | 0 |
| NC_032094.1 | 104 | 61 | 8.98% | 2 | 2 | 8 | 1 |
| NC_032095.1 | 95 | 68 | 16.79% | 1 | 5 | 10 | 3 |
| NC_032096.1 | 229 | 157 | 16.70% | 1 | 3 | 25 | 4 |

## Limits

- Windows are not independent and 10-kb windows are coarse: a class with short intervals is diluted, so a null result is not evidence that the feature is irrelevant at finer scale. The distance-band table is the guard against a range-acting effect.
- The rotation null preserves per-contig label patterns and LOH counts but wraps around contig ends; with eight contigs the seam cost is small. The matched null preserves counts within strata but not spatial autocorrelation, so it is a sensitivity, not the primary test.
- Mappability matching cannot fix a class that is unmappable in every stratum; it shows whether the result depends on the confound, not that no confound remains. The unique-20-mer proxy is measured against the assembly, so a collapsed multi-copy array can look unique: the mappability-suspect class has a *higher* unique-k-mer fraction than the rest of the universe.
- The coverage-inclusive matched null may over-control: low coverage in a repeat array is downstream of the repeat content, so matching on it can remove part of the effect under test. It is reported as a sensitivity beside the mappability/GC null, which remains the primary matched test, as in the registered controls.
- This measures coincidence, not causation. It complements rather than replaces the registered repeat-aware null, which asks whether the concentration count survives conditioning on the merged repeat annotation.

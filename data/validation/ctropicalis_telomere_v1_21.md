# Feature coincidence of concentrated LOH windows

Post hoc and descriptive: the classes and the direction were chosen after the concentration result was seen. Not a registered test.

- Input atlas: `data/ctropicalis_atlas_merged/atlas_T.windows.tsv.gz` (SHA-256 `73db66649799cb06b044c1fb6ae6e6b8744d47314982fc2cef461a98c57a8af1`)
- Annotation: `data/reference/ctropicalis/ctrop.gff` (SHA-256 `91cdf786411d3bc32cf0873fea0b0181acefd3d1246e3bc353ff2538e6e69b32`)
- Reference FASTA: `data/ctropicalis_ref/ctrop.fa` (SHA-256 `9b5c2af22dc5c3a99abdf61cd878e93e891f5b890bacac7177b5d8158143909e`)
- Runs: 34; recurrent windows: 1,465; polymorphic (concentrated) windows: 279
- Primary null: within-contig circular shift of (polymorphic label, LOH count, assessed count), one independent offset per contig; 10,000 permutations, seed 20261221
- Matched null: shuffle of the same vector within (contig, unique-20-mer tercile, GC tercile) strata (3 bins each); 119 strata, median size 10, min 1, movable fraction 0.99
- Coverage-matched null: shuffle within (contig, unique-20-mer tercile, GC tercile, covered-fraction tercile) strata; 282 strata, median size 4, min 1, movable fraction 0.96

## Feature classes

| class | intervals | annotated bp | windows overlapping | of universe |
|---|---:|---:|---:|---:|

Derived classes (not GFF annotation):

- `mappability_suspect`: 27 windows withheld as mappability-suspect in `data/atlas_merged/atlas_mappability_suspect_windows.tsv` (unmappable repeat array, not biology); 0 of 1,465 recurrent windows overlap it.
- `subtelomere_50kb`: first and last 50,000 bp of contig ends classified chromosome-terminal in `data/validation/ctropicalis_scaffold_ends.tsv`; 42 of 1,465 recurrent windows overlap it.

## Coincidence with concentrated windows, primary null

Observed: polymorphic windows overlapping the class. Expected: the contig-preserving expectation. p is two-sided; the direction column reads the tail.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| mappability_suspect | 0 | 0 | 0.0 | n/a | 1.0000 | 1.0000 | n/a | 1.0000 | 1.0000 | at null |
| subtelomere_50kb | 42 | 15 | 12.9 | 1.16 | 0.5463 | 1.0000 | 1.19 | 0.4304 | 1.0000 | enriched |

## Coincidence, mappability- and GC-matched null

Same statistics, with the window vector shuffled within (contig, unique-20-mer tercile, GC tercile) strata. This asks whether a feature result survives matching on the confound that repeat-rich windows cannot be called cleanly.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| mappability_suspect | 0 | 0 | 0.0 | n/a | 1.0000 | 1.0000 | n/a | 1.0000 | 1.0000 | at null |
| subtelomere_50kb | 42 | 15 | 13.3 | 1.13 | 0.5111 | 1.0000 | 1.15 | 0.3770 | 1.0000 | enriched |

## LOH burden at features

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm | LOH share | window share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| mappability_suspect | n/a | 3.11% | n/a | n/a | 1.0000 | 1.0000 | 0.00% | 0.00% |
| subtelomere_50kb | 7.42% | 2.98% | 0.0444 | 0.0234 | 0.2908 | 1.0000 | 6.91% | 2.87% |

### LOH burden, matched null

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |
|---|---:|---:|---:|---:|---:|---:|
| mappability_suspect | n/a | 3.11% | n/a | n/a | 1.0000 | 1.0000 |
| subtelomere_50kb | 7.42% | 2.98% | 0.0444 | 0.0334 | 0.4462 | 1.0000 |

## Coincidence, coverage-inclusive matched null

Same statistics, with covered-fraction tercile added to the matching. Depth and mappability are different things, and this is the null that holds both fixed.

| class | windows | obs | exp | obs/exp | p | Holm | bp-weighted obs/exp | p | Holm | direction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| mappability_suspect | 0 | 0 | 0.0 | n/a | 1.0000 | 1.0000 | n/a | 1.0000 | 1.0000 | at null |
| subtelomere_50kb | 42 | 15 | 12.8 | 1.17 | 0.3152 | 1.0000 | 1.17 | 0.3152 | 1.0000 | enriched |

### LOH burden, coverage-inclusive matched null

Assessed-weighted LOH rate inside the class minus outside it. A positive delta means LOH is heavier on the feature.

| class | rate inside | rate outside | delta | null mean | p (two-sided) | Holm |
|---|---:|---:|---:|---:|---:|---:|
| mappability_suspect | n/a | 3.11% | n/a | n/a | 1.0000 | 1.0000 |
| subtelomere_50kb | 7.42% | 2.98% | 0.0444 | 0.0359 | 0.5049 | 1.0000 |

## LOH rate vs sequence covariates (descriptive)

Spearman rho between per-window LOH rate and the covariate, under the same within-contig rotation null.

| covariate | rho | null mean | p (two-sided) | Holm | windows |
|---|---:|---:|---:|---:|---:|
| unique_kmer_fraction | 0.267 | -0.014 | 0.0002 | 0.0006 | 1,465 |
| gc_fraction | 0.076 | 0.025 | 0.0766 | 0.1072 | 1,465 |
| distance_to_contig_end_bp | -0.245 | -0.073 | 0.0536 | 0.1072 | 1,465 |

## Distance to nearest feature (bp)

| class | polymorphic median | other median | polymorphic < 10 kb | other < 10 kb |
|---|---:|---:|---:|---:|
| mappability_suspect | n/a | n/a | 0/0 | 0/0 |
| subtelomere_50kb | 504,078 | 792039 | 19/191 | 31/682 |

## LOH by distance band (descriptive)

Strict overlap can miss a hotspot that acts at range, and coarse windows dilute short features. Rates are assessed-weighted.

| class | band | windows | polymorphic | LOH rate |
|---|---|---:|---:|---:|
| mappability_suspect | overlap | 0 | 0 | n/a |
| mappability_suspect | 1-10 kb | 0 | 0 | n/a |
| mappability_suspect | 10-50 kb | 0 | 0 | n/a |
| mappability_suspect | beyond 50 kb | 0 | 0 | n/a |
| subtelomere_50kb | overlap | 48 | 18 | 7.35% |
| subtelomere_50kb | 1-10 kb | 7 | 4 | 5.46% |
| subtelomere_50kb | 10-50 kb | 24 | 5 | 3.95% |
| subtelomere_50kb | beyond 50 kb | 794 | 164 | 3.17% |

## Class covariates (descriptive)

Het calls per kb of covered sequence is the paralog-artefact diagnostic: low LOH with high het density may mean the class cannot be mapped cleanly, not that it is heterozygous.

| class | GC in | GC out | unique 20-mers in | out | het/kb in | out | hom/kb in | out | covered in | out |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| mappability_suspect | n/a | 0.3316 | n/a | 0.9651 | n/a | 8.1 | n/a | 2.3 | n/a | 0.9899 |
| subtelomere_50kb | 0.3494 | 0.3311 | 0.9728 | 0.9649 | 6.7 | 8.1 | 2.2 | 2.3 | 0.9956 | 0.9897 |

## Telomere distance decay (descriptive)

LOH rate by distance from the window to the nearest contig end, so the scale is measured rather than assumed by a 50-kb cutoff. The C. albicans assembly is chromosome-level, so contig ends are telomeres.

| distance to end | windows | polymorphic | LOH rate |
|---|---:|---:|---:|
| 0-10 kb | 66 | 22 | 13.28% |
| 10-20 kb | 26 | 13 | 10.87% |
| 20-30 kb | 23 | 6 | 4.73% |
| 30-40 kb | 24 | 6 | 5.39% |
| 40-50 kb | 24 | 11 | 6.63% |
| 50-60 kb | 23 | 7 | 4.73% |
| 60-70 kb | 22 | 6 | 3.10% |
| 70-80 kb | 22 | 6 | 4.30% |
| 80-90 kb | 22 | 2 | 1.74% |
| 90-100 kb | 22 | 6 | 4.44% |
| 100-200 kb | 219 | 59 | 4.18% |
| beyond 200 kb | 972 | 135 | 1.75% |

Omitting any single chromosome end leaves the subtelomeric LOH-burden difference between 0.0004 and 0.0535 (observed 0.0444).

## LOH mode: universal versus mixed (descriptive)

A *universal* LOH window is LOH in every run that assessed it (zero heterozygous runs); a *mixed* window is LOH in some runs and heterozygous in others. Universal LOH can be fixed homozygosity -- including divergence from a haploid reference of a diploid genome -- rather than recurrent rearrangement, so the split says which reading a class's LOH supports.

| class | windows | universal LOH | mixed LOH | LOH obs | share from universal |
|---|---:|---:|---:|---:|---:|
| mappability_suspect | 0 | 0 | 0 | 0 | n/a |
| subtelomere_50kb | 42 | 0 | 24 | 106 | 0.00% |

## LOH tract lengths near chromosome ends versus interior

A tract is a run of coordinate-adjacent LOH windows within one run and contig; near is within 200,000 bp of a contig end. Long end tracts would point to whole-arm loss or break-induced replication, isolated windows to local LOH.

| region | tracts | median bp | total LOH bp | fraction >= 100 kb | max bp |
|---|---:|---:|---:|---:|---:|
| near contig end | 686 | 10000 | 8,715,712 | 0.00% | 80,000 |
| terminal-anchored, near end | 201 | 10,000 | 2,015,712 | 0.00% | 60,000 |
| not anchored, near end | 485 | 10,000 | 6,700,000 | 0.00% | 80,000 |
| interior | 437 | 10,000 | 5,590,000 | 0.00% | 60,000 |

Terminal-anchored tracts carry 23.13% of near-end LOH bp.

## Per-run consistency (descriptive)

For each class, the LOH-rate difference (inside minus outside) is recomputed per isolate and then summarised across isolates. The pooled burden could be carried by a few isolates; this counts them instead.

| class | runs | median delta | fraction of runs positive |
|---|---:|---:|---:|
| mappability_suspect | 0 | n/a | n/a |
| subtelomere_50kb | 34 | 0.0338 | 73.53% |

## Leave-one-contig-out (descriptive)

Obs/exp coincidence recomputed with each contig dropped. A wide range means one chromosome carries the class result.

| class | min obs/exp | max obs/exp | widest drop |
|---|---:|---:|---|
| mappability_suspect | n/a | n/a | - |
| subtelomere_50kb | 1.05 | 1.26 | NW_003020057.1 |

## By contig (descriptive)

Where the concentration sits when no annotated class carries it: windows, polymorphic windows and assessed-weighted LOH rate per contig, with the number of windows overlapping each class.

| contig | windows | polymorphic | LOH rate |  |
|---|---:|---:|---:||
| NW_003020038.1 | 246 | 53 | 2.69% |  |
| NW_003020039.1 | 43 | 36 | 24.52% |  |
| NW_003020040.1 | 42 | 8 | 1.82% |  |
| NW_003020041.1 | 13 | 5 | 4.30% |  |
| NW_003020042.1 | 3 | 1 | 5.88% |  |
| NW_003020043.1 | 2 | 2 | 51.47% |  |
| NW_003020044.1 | 2 | 0 | 1.49% |  |
| NW_003020045.1 | 2 | 1 | 55.22% |  |
| NW_003020046.1 | 1 | 0 | 0.00% |  |
| NW_003020047.1 | 1 | 0 | 0.00% |  |
| NW_003020048.1 | 1 | 0 | 0.00% |  |
| NW_003020049.1 | 229 | 29 | 1.60% |  |
| NW_003020050.1 | 1 | 1 | 34.62% |  |
| NW_003020051.1 | 1 | 0 | 0.00% |  |
| NW_003020052.1 | 1 | 1 | 10.00% |  |
| NW_003020053.1 | 1 | 0 | 0.00% |  |
| NW_003020054.1 | 6 | 5 | 46.96% |  |
| NW_003020055.1 | 220 | 40 | 2.33% |  |
| NW_003020056.1 | 165 | 35 | 2.56% |  |
| NW_003020057.1 | 137 | 15 | 1.49% |  |
| NW_003020058.1 | 126 | 13 | 1.69% |  |
| NW_003020059.1 | 92 | 24 | 3.40% |  |
| NW_003020060.1 | 81 | 3 | 0.77% |  |
| NW_003020061.1 | 49 | 7 | 1.87% |  |

## Limits

- Windows are not independent and 10-kb windows are coarse: a class with short intervals is diluted, so a null result is not evidence that the feature is irrelevant at finer scale. The distance-band table is the guard against a range-acting effect.
- The rotation null preserves per-contig label patterns and LOH counts but wraps around contig ends; with eight contigs the seam cost is small. The matched null preserves counts within strata but not spatial autocorrelation, so it is a sensitivity, not the primary test.
- Mappability matching cannot fix a class that is unmappable in every stratum; it shows whether the result depends on the confound, not that no confound remains. The unique-20-mer proxy is measured against the assembly, so a collapsed multi-copy array can look unique: the mappability-suspect class has a *higher* unique-k-mer fraction than the rest of the universe.
- The coverage-inclusive matched null may over-control: low coverage in a repeat array is downstream of the repeat content, so matching on it can remove part of the effect under test. It is reported as a sensitivity beside the mappability/GC null, which remains the primary matched test, as in the registered controls.
- This measures coincidence, not causation. It complements rather than replaces the registered repeat-aware null, which asks whether the concentration count survives conditioning on the merged repeat annotation.

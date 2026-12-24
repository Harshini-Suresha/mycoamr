# 5-kb window sensitivity of the LOH atlas (partition A)

Source: data/atlas_a_5kb_1, data/atlas_a_5kb_2 (29 runs landed), compared against data/atlas_a, data/atlas_a2 for the 28 runs present at both scales with >= 90% genome coverage.

## LOH calls per run

| run | LOH windows 5 kb | LOH windows 10 kb | ratio |
|---|---:|---:|---:|
| ERR10226908 | 509 | 216 | 2.36 |
| ERR2708447 | 165 | 28 | 5.89 |
| SRR16959077 | 415 | 127 | 3.27 |
| SRR27719076 | 728 | 249 | 2.92 |
| SRR326095 | 151 | 42 | 3.60 |
| SRR326115 | 118 | 30 | 3.93 |
| SRR326125 | 158 | 44 | 3.59 |
| SRR326126 | 117 | 33 | 3.55 |
| SRR326143 | 85 | 17 | 5.00 |
| SRR326150 | 143 | 39 | 3.67 |
| SRR34371565 | 477 | 147 | 3.24 |
| SRR35566963 | 278 | 73 | 3.81 |
| SRR35658626 | 579 | 192 | 3.02 |
| SRR35899097 | 123 | 19 | 6.47 |
| SRR392814 | 564 | 166 | 3.40 |
| SRR393521 | 475 | 144 | 3.30 |
| SRR5083827 | 2099 | 837 | 2.51 |
| SRR538773 | 577 | 188 | 3.07 |
| SRR538781 | 855 | 282 | 3.03 |
| SRR543725 | 565 | 180 | 3.14 |
| SRR543729 | 169 | 40 | 4.22 |
| SRR629743 | 279 | 72 | 3.88 |
| SRR630037 | 646 | 210 | 3.08 |
| SRR6348608 | 746 | 311 | 2.40 |
| SRR8324560 | 277 | 80 | 3.46 |
| SRR848046 | 131 | 28 | 4.68 |
| SRR852112 | 134 | 22 | 6.09 |
| SRR9192551 | 734 | 303 | 2.42 |
| **median** | | | **3.43** |

## Parent/child agreement (10-kb call against its two 5-kb halves)

| parent LOH | LOH halves | windows |
|---:|---:|---:|
| 0 | 0 | 30737 |
| 0 | 1 | 4058 |
| 1 | 2 | 4072 |
| - | not both halves present | 694 |

## Recurrence at matched n

Windows observed in all 28 runs:

| window | observed | >= 70% LOH | of those het-free | polymorphic |
|---|---:|---:|---:|---:|
| 5kb | 2859 | 40 | 1 | 1987 |
| 10kb | 1432 | 5 | 0 | 736 |

1 of the 40 5-kb windows at >= 70% LOH have zero heterozygous observations in any run, all on NC_032096.1. They sit in 1 distinct 10-kb parents, of which 0 also reach 70% LOH at 10 kb; in the rest, heterozygous calls the parent retains fall in the sibling half.

## ChrR rDNA region

`NC_032096.1:1850000-2300000`

| window | windows | LOH | median het/kb in region | genome median het/kb |
|---|---:|---:|---:|---:|
| 5kb | 2425 | 1496 | 0.00 | 4.80 |
| 10kb | 1219 | 571 | 0.10 | 5.20 |

## Limits

These numbers rest on the 28 runs listed above, out of the 45-run partition: 29 runs landed from the 5-kb kernels, 1 excluded below 90% genome coverage. They measure window-size behaviour; the concentration permutation is not re-run here because it needs the full partition.

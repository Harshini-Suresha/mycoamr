# 5-kb window sensitivity of the LOH atlas (partition A)

Source: `data/atlas_a_5kb_1` (kernel `mycoamr-loh-atlas-a-5kb-1`, 7 of 23 runs completed, 16 failed on ENA "no FASTQ URLs"), compared against `data/atlas_a` for the same 6 runs at >= 90% genome coverage.

## LOH calls per run

| run | LOH windows 5 kb | LOH windows 10 kb | ratio |
|---|---:|---:|---:|
| ERR10226908 | 509 | 216 | 2.36 |
| ERR2708447 | 165 | 28 | 5.89 |
| SRR16959077 | 415 | 127 | 3.27 |
| SRR27719076 | 728 | 249 | 2.92 |
| SRR326095 | 151 | 42 | 3.60 |
| SRR326115 | 118 | 30 | 3.93 |
| **median** | | | **3.43** |

## Parent/child agreement (10-kb call against its two 5-kb halves)

| parent LOH | LOH halves | windows |
|---:|---:|---:|
| 0 | 0 | 6775 |
| 0 | 1 | 700 |
| 1 | 2 | 679 |
| - | not both halves present | 250 |

## Recurrence at matched n

Windows observed in all 6 runs:

| window | observed | >= 70% LOH | of those het-free | polymorphic |
|---|---:|---:|---:|---:|
| 5kb | 2859 | 31 | 12 | 536 |
| 10kb | 1432 | 8 | 0 | 172 |

12 of the 31 5-kb windows at >= 70% LOH have zero heterozygous observations in any run, all on NC_032096.1. They sit in 12 distinct 10-kb parents, of which 6 also reach 70% LOH at 10 kb; in the rest, heterozygous calls the parent retains fall in the sibling half.

## ChrR rDNA region

`NC_032096.1:1850000-2300000`

| window | windows | LOH | median het/kb in region | genome median het/kb |
|---|---:|---:|---:|---:|
| 5kb | 515 | 299 | 0.00 | 5.40 |
| 10kb | 260 | 116 | 0.10 | 5.60 |

## Limits

The 5-kb kernel completed 7 of 23 runs and one is excluded for coverage, so these numbers rest on 6 runs, not the 45-run partition. They measure window-size behaviour; the concentration permutation is not re-run here because it needs the full partition.

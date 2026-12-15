# Truth-set evaluation

- rows: 63, evaluated: 56, skipped: 7
- variant TP/FP/FN/TN: 7/0/1/6
- precision: 1.000 (Wilson 95% CI 0.65–1.00)
- recall: 0.875 (Wilson 95% CI 0.53–0.98)
- F1: 0.933
- variant denominators: precision on n=7 (TP+FP), recall on n=8 (TP+FN); 14 variant labels evaluated
- caveated resistance matches (not asserted): 23
- sensitivity-only matches: 0

## Database-match ablation

The baseline asserts a variant when a resistance-direction record matches the drug, without applying mycoamr's conflicting-evidence handling. This is an internal ablation on the same calls and truth labels, not a comparison with another software tool.

| method | TP | FP | FN | TN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| mycoamr | 7 | 0 | 1 | 6 | 1.000 | 0.875 | 0.933 |
| drug-matched record, conflicts ignored | 8 | 3 | 0 | 3 | 0.727 | 1.000 | 0.842 |

## Small-n caution

At least one headline denominator is below 10 labels (precision n=7, recall n=8), so the Wilson intervals are wide (precision CI width 0.35; recall CI width 0.45). Quote the counts and denominators with any point estimate; on its own this labelled set is a sanity check on labelled loci, not a precise accuracy estimate, and pending labels (skipped below) contribute nothing to these intervals until their VCFs exist.

Orthogonal-caller concordance (`data/validation/orthogonal*`) measures agreement between callers on shared sites. It is caller agreement, not accuracy against truth, and no concordance figure is reported as accuracy here or in the manuscript.

## Variant labels

| run | locus | drug | expected | mycoamr | outcome | database match | outcome | caveats |
|---|---|---|---:|---:|---|---:|---|---|
| SRR1544621 | ERG11 K143R | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence |
| SRR1544621 | ERG11 F126L | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1542425 | ERG11 K143R | Fluconazole | 0 | 0 | TN | 0 (TN) | — |
| SRR1542425 | ERG11 F126L | Fluconazole | 0 | 0 | TN | 0 (TN) | — |
| SRR1635038 | ERG11 K128T | Fluconazole | 0 | 0 | TN | 1 (FP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1635038 | ERG11 D116E | Fluconazole | 0 | 0 | TN | 1 (FP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1544598 | ERG11 K143R | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence |
| SRR1544598 | ERG11 F126L | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1544616 | ERG11 K143R | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence |
| SRR1544616 | ERG11 F126L | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1548194 | ERG11 R467K | Fluconazole | 0 | 0 | TN | 0 (TN) | — |
| SRR1554083 | ERG11 R467K | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, homozygous_by_loh |
| SRR1554184 | ERG11 V437I | Fluconazole | 0 | 0 | TN | 1 (FP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1554289 | ERG11 V437I | Fluconazole | 1 | 0 | FN | 1 (TP) | combination_incomplete, conflicting_evidence, homozygous_by_loh |

## Isolate labels

| run | metric | expected | actual | error | exact |
|---|---|---:|---:|---:|---|
| SRR1542425 | resistance_matches | 0 | 0 | 0 | True |
| SRR1544621 | resistance_matches | 2 | 2 | 0 | True |
| SRR1542425 | unbuffered | 0 | 0 | 0 | True |
| SRR1544621 | unbuffered | 1 | 1 | 0 | True |
| SRR1544598 | resistance_matches | 2 | 2 | 0 | True |
| SRR1544616 | resistance_matches | 2 | 2 | 0 | True |
| SRR1544598 | unbuffered | 1 | 1 | 0 | True |
| SRR1544616 | unbuffered | 1 | 1 | 0 | True |
| SRR1548198 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1548199 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1548201 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1548200 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1548205 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1548207 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1548209 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1548320 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1548333 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1553997 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1553997 | loh_chr5 | 1 | 1 | 0 | True |
| SRR1554081 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1554081 | loh_chr5 | 1 | 1 | 0 | True |
| SRR1554082 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1554082 | loh_chr5 | 1 | 1 | 0 | True |
| SRR1554083 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1554083 | loh_chr5 | 1 | 1 | 0 | True |
| SRR1554088 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1554088 | loh_chr5 | 1 | 1 | 0 | True |
| SRR1544065 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1544621 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1554292 | loh_chr5 | 1 | 1 | 0 | True |
| SRR1554289 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1554289 | loh_chr5 | 1 | 1 | 0 | True |
| SRR1554177 | loh_chr5 | 1 | 1 | 0 | True |
| SRR1554300 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1554302 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1554302 | loh_chr5 | 1 | 1 | 0 | True |
| SRR1554308 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1544598 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1544598 | loh_chr5 | 1 | 1 | 0 | True |
| SRR1544616 | loh_chr3 | 1 | 1 | 0 | True |
| SRR1554296 | loh_chr5 | 1 | 1 | 0 | True |
| SRR1544691 | loh_chr3 | 1 | 1 | 0 | True |

## Skipped

- SRR33436583
- SRR33615100
- SRR33615171
- SRR33615171
- SRR33614967
- SRR33614966
- SRR33614964

# Truth-set evaluation

- rows: 63, evaluated: 60, skipped: 3
- variant TP/FP/FN/TN: 11/1/2/4
- precision: 0.917 (Wilson 95% CI 0.65–0.99)
- recall: 0.846 (Wilson 95% CI 0.58–0.96)
- F1: 0.880
- variant denominators: precision on n=12 (TP+FP), recall on n=13 (TP+FN); 18 variant labels evaluated
- caveated resistance matches (not asserted): 32
- sensitivity-only matches: 0

## Database-match ablation

The baseline asserts a variant when a resistance-direction record matches the drug, without applying mycoamr's conflicting-evidence handling. This is an internal ablation on the same calls and truth labels, not a comparison with another software tool.

| method | TP | FP | FN | TN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| mycoamr | 11 | 1 | 2 | 4 | 0.917 | 0.846 | 0.880 |
| drug-matched record, conflicts ignored | 11 | 2 | 2 | 3 | 0.846 | 0.846 | 0.846 |

## Variant labels

| run | locus | drug | expected | mycoamr | outcome | database match | outcome | caveats |
|---|---|---|---:|---:|---|---:|---|---|
| SRR1544621 | ERG11 K143R | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence |
| SRR1544621 | ERG11 F126L | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1542425 | ERG11 K143R | Fluconazole | 0 | 0 | TN | 0 (TN) | — |
| SRR1542425 | ERG11 F126L | Fluconazole | 0 | 0 | TN | 0 (TN) | — |
| SRR1544598 | ERG11 K143R | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence |
| SRR1544598 | ERG11 F126L | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1544616 | ERG11 K143R | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence |
| SRR1544616 | ERG11 F126L | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1548194 | ERG11 R467K | Fluconazole | 0 | 0 | TN | 0 (TN) | — |
| SRR1554083 | ERG11 R467K | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, homozygous_by_loh |
| SRR1554184 | ERG11 V437I | Fluconazole | 0 | 0 | TN | 1 (FP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1554289 | ERG11 V437I | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence, homozygous_by_loh |
| SRR33615100 | ERG11 S405F | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence, homozygous_by_loh |
| SRR33615171 | ERG11 S405F | Fluconazole | 1 | 0 | FN | 0 (FN) | — |
| SRR33615171 | ERG11 Y132H | Fluconazole | 1 | 0 | FN | 0 (FN) | — |
| SRR33614967 | ERG11 S405F | Fluconazole | 0 | 1 | FP | 1 (FP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR33614966 | ERG11 S405F | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence, in_loh_tract, zygosity_unknown |
| SRR33614964 | ERG11 S405F | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence, homozygous_by_loh |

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

- SRR1635038
- SRR1635038
- SRR33436583

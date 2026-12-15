# Truth-set evaluation

- rows: 49, evaluated: 48, skipped: 1
- variant TP/FP/FN/TN: 2/0/0/4
- precision: 1.000 (Wilson 95% CI 0.34–1.00)
- recall: 1.000 (Wilson 95% CI 0.34–1.00)
- F1: 1.000
- caveated resistance matches (not asserted): 22
- sensitivity-only matches: 0

## Database-match ablation

The baseline asserts a variant when a resistance-direction record matches the drug, without applying mycoamr's conflicting-evidence handling. This is an internal ablation on the same calls and truth labels, not a comparison with another software tool.

| method | TP | FP | FN | TN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| mycoamr | 2 | 0 | 0 | 4 | 1.000 | 1.000 | 1.000 |
| drug-matched record, conflicts ignored | 2 | 2 | 0 | 2 | 0.500 | 1.000 | 0.667 |

## Variant labels

| run | locus | drug | expected | mycoamr | outcome | database match | outcome | caveats |
|---|---|---|---:|---:|---|---:|---|---|
| SRR1544621 | ERG11 K143R | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence |
| SRR1544621 | ERG11 F126L | Fluconazole | 1 | 1 | TP | 1 (TP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1542425 | ERG11 K143R | Fluconazole | 0 | 0 | TN | 0 (TN) | — |
| SRR1542425 | ERG11 F126L | Fluconazole | 0 | 0 | TN | 0 (TN) | — |
| SRR1635038 | ERG11 K128T | Fluconazole | 0 | 0 | TN | 1 (FP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1635038 | ERG11 D116E | Fluconazole | 0 | 0 | TN | 1 (FP) | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |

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

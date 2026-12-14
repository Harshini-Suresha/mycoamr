# Truth-set evaluation

- rows: 14, evaluated: 14, skipped: 0
- variant TP/FP/FN/TN: 2/0/0/4
- precision: 1.000 (Wilson 95% CI 0.34–1.00)
- recall: 1.000 (Wilson 95% CI 0.34–1.00)
- F1: 1.000
- caveated resistance matches (not asserted): 8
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

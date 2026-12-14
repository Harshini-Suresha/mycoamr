# Truth-set evaluation

- rows: 14, evaluated: 12, skipped: 2
- variant TP/FP/FN/TN: 2/0/0/2
- precision: 1.000 (Wilson 95% CI 0.34–1.00)
- recall: 1.000 (Wilson 95% CI 0.34–1.00)
- F1: 1.000
- caveated resistance matches (not asserted): 6
- sensitivity-only matches: 0

## Variant labels

| run | locus | drug | expected | actual | outcome | caveats |
|---|---|---|---:|---:|---|---|
| SRR1544621 | ERG11 K143R | Fluconazole | 1 | 1 | TP | combination_incomplete, conflicting_evidence |
| SRR1544621 | ERG11 F126L | Fluconazole | 1 | 1 | TP | combination_incomplete, conflicting_evidence, heterozygous_evidence_gap |
| SRR1542425 | ERG11 K143R | Fluconazole | 0 | 0 | TN | — |
| SRR1542425 | ERG11 F126L | Fluconazole | 0 | 0 | TN | — |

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

## Skipped

- SRR1635038
- SRR1635038

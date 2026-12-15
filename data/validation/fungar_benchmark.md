# FUNGAR benchmark report (protocol v1)

- Protocol: `data/validation/fungar_benchmark_protocol.md` (SHA-256 `34c1d76d8a94ef13e19d0c18f5e54fe508a6ddbbeb32b54b5cb1f66aaf90577e`)
- Isolates: 8 (patients 9, 42, 1, 14)
- Settings: {'fungar_version': '2.0.3', 'min_support': 3, 'genetic_code': 12, 'effective_min_orf': 20, 'effective_min_query_cover': 10, 'min_pident': 95, 'require_both_mates': True, 'threads': 6}

## Concordance (descriptive; neither output is truth)

| run | patient | isolate | MIC | FUNGAR loci | shared | FUNGAR-only | mycoamr-only (FUNGAR genes) |
|---|---|---|---|---|---|---|---|
| SRR1542425 | 9 | 1002 | 0.125 | 6 | 5 | 1 | 2 |
| SRR1544598 | 42 | 3731 | 256.0 | 5 | 5 | 0 | 0 |
| SRR1544616 | 42 | 3733 | 256.0 | 5 | 5 | 0 | 0 |
| SRR1544621 | 9 | 3795 | 128.0 | 5 | 5 | 0 | 1 |
| SRR1548194 | 1 | 1 | 0.25 | 5 | 4 | 1 | 2 |
| SRR1554083 | 1 | 16 | 96.0 | 8 | 6 | 2 | 3 |
| SRR1554184 | 14 | 580 | 1.5 | 5 | 5 | 0 | 0 |
| SRR1554289 | 14 | 2501 | 96.0 | 4 | 4 | 0 | 0 |
| **pooled** | | | | **43** | **39** | **4** | **8** |

## Labelled subset (the only accuracy numbers here)

n = 4 locus-isolate combinations (ERG11 K143R/F126L in SRR1542425/SRR1544621, labels from `data/truth_set.tsv`).

| tool | TP | FP | FN | TN |
|---|---|---|---|---|
| FUNGAR | 2 | 0 | 0 | 2 |
| mycoamr | 2 | 0 | 0 | 2 |

With four labels, precision/recall CIs span most of [0, 1]; no
general accuracy claim is made for either tool from this subset.

## Discordant loci

| run | locus | direction | support / zygosity |
|---|---|---|---|
| SRR1542425 | MRR1 S171P | fungar_only | 5 reads / 5 pairs |
| SRR1542425 | MRR1 L171P | mycoamr_only_in_fungar_genes | het, AF=0.4489795918367347 |
| SRR1542425 | MRR1 V27I | mycoamr_only_in_fungar_genes | het, AF=0.41935483870967744 |
| SRR1544621 | MRR1 S757P | mycoamr_only_in_fungar_genes | het, AF=0.5081967213114754 |
| SRR1548194 | MRR1 S171P | fungar_only | 5 reads / 4 pairs |
| SRR1548194 | MRR1 L171P | mycoamr_only_in_fungar_genes | het, AF=0.5 |
| SRR1548194 | MRR1 V27I | mycoamr_only_in_fungar_genes | het, AF=0.38333333333333336 |
| SRR1554083 | ERG11 L238F | fungar_only | 3 reads / 3 pairs |
| SRR1554083 | MRR1 S171P | fungar_only | 9 reads / 8 pairs |
| SRR1554083 | MRR1 G947S | mycoamr_only_in_fungar_genes | hom_alt, AF=1.0 |
| SRR1554083 | MRR1 L171P | mycoamr_only_in_fungar_genes | hom_alt, AF=1.0 |
| SRR1554083 | MRR1 V27I | mycoamr_only_in_fungar_genes | hom_alt, AF=1.0 |

Note: MRR1 S171P (FUNGAR-only) and MRR1 L171P (mycoamr-only) occur
in the same isolates at the same codon with different reference
amino acids — a database/reference discrepancy at one locus, not
two variants (see `data/validation/README.md` §fungar).

Zygosity, phase and LOH are not scored: FUNGAR does not produce
them (protocol §Explicitly not claimed).

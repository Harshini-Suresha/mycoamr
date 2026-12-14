# FUNGAR expansion: eight isolates, four patients

This extends the four-isolate comparison with two pre-specified serial pairs: patient 1 (1 vs 16; MIC 0.25 vs 96) and patient 14 (580 vs 2501; MIC 1.5 vs 96). The original pairs are patient 9 (1002 vs 3795) and patient 42 (3731 vs 3733).

FUNGAR v2.0.3 settings: `-code 12`, `--min-support 3`, effective `-orf 20`, query cover 10%, identity 95%, both mates required. The added FASTQs were downloaded from SRA, processed one isolate at a time, and deleted after the summary was written.

## Isolates

| Run | Patient | Isolate | MIC | Phenotype | Cohort |
|---|---:|---:|---:|---|---|
| SRR1542425 | 9 | 1002 | 0.125 | susceptible | original |
| SRR1544621 | 9 | 3795 | 128.0 | resistant | original |
| SRR1544598 | 42 | 3731 | 256.0 | resistant | original |
| SRR1544616 | 42 | 3733 | 256.0 | resistant | original |
| SRR1548194 | 1 | 1 | 0.25 | susceptible | expansion |
| SRR1554083 | 1 | 16 | 96.0 | resistant | expansion |
| SRR1554184 | 14 | 580 | 1.5 | susceptible | expansion |
| SRR1554289 | 14 | 2501 | 96.0 | resistant | expansion |

## Locus concordance

| Run | FUNGAR loci | mycoamr substitutions | shared | FUNGAR-only | mycoamr-only in FUNGAR genes |
|---|---:|---:|---:|---:|---:|
| SRR1542425 | 6 | 80 | 5 | 1 | 2 |
| SRR1544621 | 5 | 55 | 5 | 0 | 1 |
| SRR1544598 | 5 | 60 | 5 | 0 | 0 |
| SRR1544616 | 5 | 60 | 5 | 0 | 0 |
| SRR1548194 | 5 | 74 | 4 | 1 | 2 |
| SRR1554083 | 8 | 78 | 6 | 2 | 3 |
| SRR1554184 | 5 | 95 | 5 | 0 | 0 |
| SRR1554289 | 4 | 89 | 4 | 0 | 0 |

## Resistance-gene calls

Shared loci are listed below. `matched` means mycoamr has at least one FungAMR record at that amino-acid substitution; it is not a resistance assertion for this isolate.

| Run | Locus | FUNGAR reads/pairs | mycoamr zygosity | AF | matched |
|---|---|---:|---|---:|---:|
| SRR1542425 | CAP1 M140I | 49/39 | het | 0.54 | 0 |
| SRR1542425 | MRR1 E1020Q | 20/15 | het | 0.33 | 0 |
| SRR1542425 | MRR1 L248V | 10/10 | het | 0.55 | 0 |
| SRR1542425 | MRR1 V341E | 35/29 | het | 0.50 | 0 |
| SRR1542425 | MRR2 V451A | 37/32 | het | 0.52 | 0 |
| SRR1544621 | CAP1 M140I | 33/26 | het | 0.52 | 0 |
| SRR1544621 | ERG11 F126L | 11/11 | het | 0.50 | 8 |
| SRR1544621 | ERG11 K143R | 56/48 | hom_alt | 1.00 | 40 |
| SRR1544621 | MRR1 Q350L | 73/60 | hom_alt | 1.00 | 0 |
| SRR1544621 | MRR2 V451A | 56/51 | hom_alt | 1.00 | 0 |
| SRR1544598 | CAP1 M140I | 47/41 | het | 0.69 | 0 |
| SRR1544598 | ERG11 F126L | 25/20 | het | 0.34 | 8 |
| SRR1544598 | ERG11 K143R | 76/62 | hom_alt | 1.00 | 40 |
| SRR1544598 | MRR1 Q350L | 69/59 | hom_alt | 1.00 | 0 |
| SRR1544598 | MRR2 V451A | 62/56 | hom_alt | 1.00 | 0 |
| SRR1544616 | CAP1 M140I | 39/32 | het | 0.54 | 0 |
| SRR1544616 | ERG11 F126L | 9/9 | het | 0.36 | 8 |
| SRR1544616 | ERG11 K143R | 77/65 | hom_alt | 0.99 | 40 |
| SRR1544616 | MRR1 Q350L | 52/42 | hom_alt | 1.00 | 0 |
| SRR1544616 | MRR2 V451A | 71/59 | hom_alt | 1.00 | 0 |
| SRR1548194 | CAP1 M140I | 49/39 | het | 0.45 | 0 |
| SRR1548194 | MRR1 E1020Q | 31/23 | het | 0.35 | 0 |
| SRR1548194 | MRR1 L248V | 18/18 | het | 0.55 | 0 |
| SRR1548194 | MRR1 V341E | 50/45 | het | 0.59 | 0 |
| SRR1554083 | CAP1 M140I | 46/37 | het | 0.54 | 0 |
| SRR1554083 | ERG11 R467K | 54/41 | hom_alt | 1.00 | 10 |
| SRR1554083 | MRR1 E1020Q | 58/44 | hom_alt | 1.00 | 0 |
| SRR1554083 | MRR1 L248V | 43/39 | hom_alt | 1.00 | 0 |
| SRR1554083 | MRR1 V341E | 58/48 | hom_alt | 1.00 | 0 |
| SRR1554083 | UPC2 A643V | 30/25 | het | 0.50 | 0 |
| SRR1554184 | CAP1 M140I | 24/20 | het | 0.41 | 0 |
| SRR1554184 | ERG11 V437I | 22/19 | het | 0.33 | 18 |
| SRR1554184 | MRR1 E1020Q | 23/18 | het | 0.41 | 0 |
| SRR1554184 | MRR2 V451A | 87/70 | hom_alt | 1.00 | 0 |
| SRR1554184 | UPC2 I142S | 30/25 | het | 0.43 | 0 |
| SRR1554289 | CAP1 M140I | 47/39 | het | 0.63 | 0 |
| SRR1554289 | ERG11 V437I | 75/57 | hom_alt | 1.00 | 18 |
| SRR1554289 | MRR2 V451A | 83/63 | hom_alt | 1.00 | 0 |
| SRR1554289 | UPC2 I142S | 40/31 | het | 0.58 | 0 |

## Discordant loci

A locus in one output and not the other is a database/scope difference unless it is a labelled locus. The added isolates have no variant-level labels, so these rows are listed for review, not scored.

### SRR1542425

| FUNGAR-only locus | reads | drugs |
|---|---:|---|
| MRR1 S171P | 5 | Brefeldin A, Cerulenin, Fluconazole |

| mycoamr-only locus in a FUNGAR gene | zygosity | AF | matched |
|---|---|---:|---:|
| MRR1 L171P | het | 0.45 | 0 |
| MRR1 V27I | het | 0.42 | 0 |

### SRR1544621


| mycoamr-only locus in a FUNGAR gene | zygosity | AF | matched |
|---|---|---:|---:|
| MRR1 S757P | het | 0.51 | 0 |

### SRR1548194

| FUNGAR-only locus | reads | drugs |
|---|---:|---|
| MRR1 S171P | 5 | Brefeldin A, Cerulenin, Fluconazole |

| mycoamr-only locus in a FUNGAR gene | zygosity | AF | matched |
|---|---|---:|---:|
| MRR1 L171P | het | 0.50 | 0 |
| MRR1 V27I | het | 0.38 | 0 |

### SRR1554083

| FUNGAR-only locus | reads | drugs |
|---|---:|---|
| ERG11 L238F | 3 | Clotrimazole, Fluconazole, Isavuconazole, Itraconazole, Posaconazole, Voriconazole |
| MRR1 S171P | 9 | Brefeldin A, Cerulenin, Fluconazole |

| mycoamr-only locus in a FUNGAR gene | zygosity | AF | matched |
|---|---|---:|---:|
| MRR1 G947S | hom_alt | 1.00 | 0 |
| MRR1 L171P | hom_alt | 1.00 | 0 |
| MRR1 V27I | hom_alt | 1.00 | 0 |

## Limits

- Eight isolates from four patients; descriptive only. No variant-level truth labels exist for the four expansion isolates.
- FUNGAR reports mutation presence, not zygosity, AF, LOH or phase. Shared loci therefore say nothing about the distinguishing states.
- mycoamr substitutions are counted across all annotated genes, not only FUNGAR's database; raw counts are not comparable as false-positive rates.
- The added pairs are not independent biological replicates; each patient contributes one susceptible and one resistant isolate.
- ChroQueTas remains out of scope: it requires an assembly or proteome and cannot consume these reads.

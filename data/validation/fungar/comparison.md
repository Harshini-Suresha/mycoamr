# FUNGAR task-matched comparison

FUNGAR v2.0.3 and mycoamr were run on the same paired FASTQs derived from the four retained BAMs. The comparison is limited to protein substitutions in FUNGAR's *Candida albicans* database. It is a small, locus-level check, not a precision or recall claim.

## Provenance

- FUNGAR 2.0.3 (`863be4ddb258`), DIAMOND 2.1.24, Python 3.12.16, pandas 3.1.2.
- Protein database SHA-256 `9d4806554feb74b0548e862a8c9bcd4ddac425aabed647ba4a28046699e075ba`; mutation CSV SHA-256 `f9a1444de812979ccb2e3633e9ec1a0ba9cabe98ae0902038f95e12c634743e0` (23,453 rows).
- Effective settings: min support 3, genetic code 12, min ORF 20 aa, query cover 10%, identity 95%, require both mates true.
- The v2.0.3 help text lists different ORF and query-cover defaults, and passes the ORF value to DIAMOND in amino acids; the values above are the effective ones recorded in the generated report footer.
- Reads were 101 bp on average; BAMs were collated before paired FASTQ extraction.
- FUNGAR expands one substitution into one row per drug and, for ERG11 K143R, carries both Cyp51 and Erg11 database entries. Loci here are deduplicated to gene + substitution.
- mycoamr 0.1.0, FungAMR release `FungAMR_070425`.

## Labelled loci

Only variant-level truth rows covered by both tools are scored. The SC5314 truth rows are not evaluable because that isolate has no retained BAM and was not run through FUNGAR. Four labels remain; this is a concordance check, not an estimate of operating characteristics. Both labelled loci are in FUNGAR's database, since it calls them in SRR1544621, so their absence in SRR1542425 is a database-aware negative. Detection is drug-aware: the labelled drug must appear in FUNGAR's row, and mycoamr must have a resistance record for that drug without a conflicting sensitivity record.

| Isolate | Locus | Drug | Expected | FUNGAR | mycoamr |
|---|---|---|---:|---|---|
| SRR1544621 | ERG11 K143R | Fluconazole | present | called | called |
| SRR1544621 | ERG11 F126L | Fluconazole | present | called | called |
| SRR1542425 | ERG11 K143R | Fluconazole | absent | not called | not called |
| SRR1542425 | ERG11 F126L | Fluconazole | absent | not called | not called |

| Tool | TP | FP | FN | TN | Precision | Recall |
|---|---:|---:|---:|---:|---:|---:|
| FUNGAR | 2 | 0 | 0 | 2 | 1.00 | 1.00 |
| mycoamr | 2 | 0 | 0 | 2 | 1.00 | 1.00 |

## SRR1542425

FUNGAR's normalized locus set has 6 entries; mycoamr annotated 80 protein substitutions across all genes; 5 are shared.

| Shared locus | FUNGAR reads/pairs | mycoamr zygosity | AF | mycoamr matched |
|---|---:|---|---:|---:|
| CAP1 M140I | 49/39 | het | 0.54 | 0 |
| MRR1 E1020Q | 20/15 | het | 0.33 | 0 |
| MRR1 L248V | 10/10 | het | 0.55 | 0 |
| MRR1 V341E | 35/29 | het | 0.50 | 0 |
| MRR2 V451A | 37/32 | het | 0.52 | 0 |

FUNGAR-only keys (mycoamr has no call with the same reference and alternate amino acids):

| Locus | FUNGAR reads | Drugs |
|---|---:|---|
| MRR1 S171P | 5 | Brefeldin A, Cerulenin, Fluconazole |

mycoamr-only substitutions in genes FUNGAR reported:

| Locus | Zygosity | AF | Matched |
|---|---|---:|---:|
| MRR1 L171P | het | 0.45 | 0 |
| MRR1 V27I | het | 0.42 | 0 |

## SRR1544598

FUNGAR's normalized locus set has 5 entries; mycoamr annotated 60 protein substitutions across all genes; 5 are shared.

| Shared locus | FUNGAR reads/pairs | mycoamr zygosity | AF | mycoamr matched |
|---|---:|---|---:|---:|
| CAP1 M140I | 47/41 | het | 0.69 | 0 |
| ERG11 F126L | 25/20 | het | 0.34 | 8 |
| ERG11 K143R | 76/62 | hom_alt | 1.00 | 40 |
| MRR1 Q350L | 69/59 | hom_alt | 1.00 | 0 |
| MRR2 V451A | 62/56 | hom_alt | 1.00 | 0 |

## SRR1544616

FUNGAR's normalized locus set has 5 entries; mycoamr annotated 60 protein substitutions across all genes; 5 are shared.

| Shared locus | FUNGAR reads/pairs | mycoamr zygosity | AF | mycoamr matched |
|---|---:|---|---:|---:|
| CAP1 M140I | 39/32 | het | 0.54 | 0 |
| ERG11 F126L | 9/9 | het | 0.36 | 8 |
| ERG11 K143R | 77/65 | hom_alt | 0.99 | 40 |
| MRR1 Q350L | 52/42 | hom_alt | 1.00 | 0 |
| MRR2 V451A | 71/59 | hom_alt | 1.00 | 0 |

## SRR1544621

FUNGAR's normalized locus set has 5 entries; mycoamr annotated 55 protein substitutions across all genes; 5 are shared.

| Shared locus | FUNGAR reads/pairs | mycoamr zygosity | AF | mycoamr matched |
|---|---:|---|---:|---:|
| CAP1 M140I | 33/26 | het | 0.52 | 0 |
| ERG11 F126L | 11/11 | het | 0.50 | 8 |
| ERG11 K143R | 56/48 | hom_alt | 1.00 | 40 |
| MRR1 Q350L | 73/60 | hom_alt | 1.00 | 0 |
| MRR2 V451A | 56/51 | hom_alt | 1.00 | 0 |

mycoamr-only substitutions in genes FUNGAR reported:

| Locus | Zygosity | AF | Matched |
|---|---|---:|---:|
| MRR1 S757P | het | 0.51 | 0 |

## Sensitivity

- SRR1544621, genetic code 1 instead of 12: no change in the FUNGAR locus set.

## Limits

- Two isolates carry variant-level truth labels; the other two resistant isolates have isolate-level labels only, so their ERG11 agreement is reported but not scored.
- FUNGAR reports mutation presence. It does not report zygosity, allele fraction, loss of heterozygosity or compound heterozygosity, so this comparison cannot test mycoamr's distinguishing features.
- A locus called by one tool and not the other is a scope or database difference unless it is one of the labelled loci. Unlabelled calls are not counted as errors.
- mycoamr's substitution count covers all annotated genes, not only FUNGAR's database. The raw counts are therefore not comparable as false-positive rates; only the labelled loci are scored.
- The truth rows are drug-specific assertion labels. This comparison scores drug-aware detection; on these four rows detection and mycoamr's drug-specific assertion agree. Caveat-aware locus-wide assertion is covered in truth_report_complete.
- FUNGAR's database can disagree with mycoamr's reference at the same codon. MRR1 position 171 is reported as S171P by FUNGAR and L171P by mycoamr; the position agrees, the reference amino acid does not, so this is not independent evidence of two variants.
- ChroQueTas is not run: it requires assemblies or proteomes, and this comparison starts from reads. Its absence is an input incompatibility, not a negative result.

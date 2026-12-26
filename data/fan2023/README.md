# Fan et al. 2023 *C. tropicalis* cohort — the gate-clearing cohort

Source: Fan X, Nilsson RH, Fisher MC, Pappas PG, *et al.*, "Tandem gene
duplications contributed to high-level azole resistance in a rapidly expanding
*Candida tropicalis* population", *Nature Communications* 14:8369 (2023),
doi `10.1038/s41467-023-43380-2`, PMC `PMC10724272`. Open access.

`supplementary_data_1.xlsx` and `supplementary_data_2.xlsx` are the published
Supplementary Data 1 and 2 (`MOESM4`/`MOESM5`), downloaded unmodified. Reads
are `PRJNA946688`, **459 public runs in ENA**.

## Why this matters

`ANALYSIS_PLAN.md` already recorded this cohort and set it aside: *"459 ENA
runs, fluconazole MICs discussed and isolate lists in Supplementary Data 1-2,
**unopened**"*, with the expectation that *"a surveillance collection
assembled from invasive isolates is enriched for exactly the saturated
homozygous calls that made the earlier cohorts unusable… the honest
expectation is that it fails on the same step, at a larger n."*

**Opening the file shows that expectation was wrong on both counts.**

## What Supplementary Data 2 contains, per isolate

629 rows, 31 columns, including `Erg11p key substitution`,
**`ERG11 Heterozygosity`**, `ERG11 copy numbers`, `Polyploidy`,
`Average coverage depth`, nine antifungal MICs in mg/L, and
`NCBI SRA accession no.`

| gate that closed the earlier cohorts | CHIF-NET (v1.24) | **Fan 2023** |
|---|---:|---:|
| isolates with a per-isolate numeric fluconazole MIC | 370 | **612** |
| MIC spread | 0.12–256 | **0.12–1024**, 19 distinct values |
| carriers of an *ERG11* key substitution | 48 | **119** |
| **heterozygous** among those carriers | **4** | **92** |
| isolates with a deposited SRA accession | 370 | **629 of 629** |

v1.24 required **five** calls below the probability cut and got four. This
cohort holds **92 heterozygous *ERG11*-substituted isolates** with accessions
and numeric MICs — eighteen times that floor — and its *ERG11* zygosity runs
92 heterozygous to 27 homozygous, the reverse of the 42-of-48 homozygous
saturation that made the earlier cohort unusable. The saturation assumption
did not hold here, most likely because this is a global collection spanning
continents rather than a single national invasive-isolate series.

## Disclosure, recorded before any endpoint is registered

Deciding whether a test is possible meant looking at the cohort, and what was
looked at is stated here so a reader can discount it, exactly as v1.24 and
v1.32 disclosed the same thing:

* **Seen:** the count of *ERG11* substitution carriers; the
  heterozygous/homozygous split among them (92/27); the cohort-wide
  fluconazole MIC distribution (19 values, 0.12–1024 mg/L); column headings.
* **Not seen, deliberately:** any cross-tabulation of zygosity against MIC,
  any per-isolate pairing of the two, and any association between them. That
  cross-tab **is** the hypothesis, and it is not inspected until an endpoint
  is registered with its thresholds fixed.

No endpoint is registered yet and nothing has been computed from these files
beyond the counts above.

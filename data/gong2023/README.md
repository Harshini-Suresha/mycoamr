# Gong et al. 2023 — the CHIF-NET *C. albicans* cohort

Source: Gong J, Chen X-F, Fan X, Xu J, Zhang H, Li R-Y, Chen SC-A, Kong F,
Zhang S, et al. "Emergence of Antifungal Resistant Subclades in the Global
Predominant Phylogenetic Population of *Candida albicans*."
*Microbiology Spectrum* 11(1):e03807-22, 26 January 2023.
doi [10.1128/spectrum.03807-22](https://doi.org/10.1128/spectrum.03807-22),
PMC9927326. CC BY 4.0.

`gong2023_cohort.tsv` and `gong2023_manifest.tsv` are extracted from the
article's Supplementary Table S1 (`spectrum.03807-22-s0002.xlsx`, sheet
"Table S01"), downloaded from PMC on 24 December 2026.

## What it contains

| | |
|---|---|
| isolates | **370** *C. albicans*, CHIF-NET surveillance, 33 Chinese cities, 2010–2016 |
| MICs | CLSI broth microdilution, **nine agents**; fluconazole numeric for **370/370** |
| FLC range | **0.12 – 256 µg/mL**, eleven two-fold dilutions |
| non-susceptible | 50 (32 R, 18 SDD) |
| reads | `PRJNA689765`, **370 runs, 370/370 joined by sample alias**, one run per strain |
| platform | Illumina, paired, median 2.25 Gb ≈ **157× coverage** |
| genotypes | *ERG11*, *ERG3*, *ERG2*, *TAC1* (azole); *GSC1*, *GSL1/2*; *FUR1*, *FCA1*; *ERG2/5/6* |
| **zygosity** | **not reported** |

The join is exact: every strain id in Table S1 appears once as an ENA
`sample_alias`, and every alias appears in Table S1. No strain lacks a run;
no strain has two.

## Why it is interesting

Grouping the 370 on their **complete reported azole genotype** (identical
alleles at all four of *ERG11*, *ERG3*, *ERG2*, *TAC1*) gives 151 distinct
classes, 20 of them with n ≥ 4. Within those classes the published mutation
table cannot distinguish one isolate from another, yet fluconazole MIC
varies widely:

- **12 of 20** classes span ≥ 3 two-fold dilutions
- **9 of 20** span ≥ 5
- largest span **10** dilutions (0.25 → 256 µg/mL)
- **155 isolates** sit in classes spanning ≥ 3

The cleanest single class is **16 isolates with *ERG11* Y132H + T123I and
wild-type *ERG3*, *ERG2* and *TAC1***. Thirteen sit at 2–4 µg/mL; F0374 and
F0376 sit at 256 and 64. Same reported genotype, six to seven dilutions apart.

Allele dosage at Y132H is one candidate explanation, and it is the one this
project measures. It is **not the only one**, and the honest reading is that
this is a well-powered setting in which to *test* the question, not evidence
about its answer.

## What could sink it — read this before running anything

1. **Gong did not genotype the efflux regulators.** *MRR1*, *UPC2*, *CDR1*,
   *CDR2* and *MDR1* appear nowhere in Table S1. Overexpression of *CDR1/2*
   and *MDR1* is the single most-cited driver of azole resistance in
   *C. albicans*, so the residual within-genotype variance has a large,
   well-established candidate explanation that is simply unmeasured here.
   Any zygosity effect must be fitted alongside it, not instead of it.
2. **Aneuploidy.** Chr5 trisomy and the i(5L) isochromosome are established
   azole-resistance mechanisms in this species and are not in the table.
3. **Clonality.** F0374 and F0376 are both from Wuhan and may be related, in
   which case the pair is one event, not two.
4. **Zygosity is still unmeasured.** It would have to be called from the
   reads for all 370 — the largest compute this project has attempted — and
   the result may be that the resistance calls are overwhelmingly homozygous,
   which is what closed every earlier cohort.

Points 1 and 2 are callable from the same reads, which is what makes the
test worth running: the competing explanations can be measured rather than
assumed. But a prediction that fails is a real possibility and must be
registered as such **before** any calling is done.

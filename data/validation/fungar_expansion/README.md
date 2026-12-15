# FUNGAR expansion: eight isolates, four patients

This directory extends the four-isolate FUNGAR comparison in
`data/validation/fungar/` with two additional serial pairs from Ford et al.
2015. It is a descriptive locus-concordance check, not an accuracy estimate.
The added pairs' ERG11 loci (R467K, V437I) gained variant truth labels in
the 2026-12-15 expansion (`examples/build_variant_truth_expansion.py`,
scored in `data/validation/truth_report_expanded.*`); the generated
`comparison.{md,json}` in this directory predates that labelling and
still scores no accuracy. All other loci here remain unlabelled.

## Pre-specified selection

The rule was fixed before downloading the added reads:

1. Start from the 42-isolate table in `data/ford2015_cohort.tsv`.
2. Keep patients with at least one VCF-linked susceptible isolate
   (fluconazole MIC <= 2 µg/mL) and one VCF-linked resistant isolate
   (MIC >= 8 µg/mL).
3. Exclude isolates with blank MIC, MIC 4 µg/mL (S-DD), or no local VCF.
4. Exclude isolates already used in the original four-isolate comparison.
5. Take the first two eligible patients in table order. No genotype
   information was used.

Result:

| Patient | Susceptible isolate | MIC | Resistant isolate | MIC |
|---:|---|---:|---|---:|
| 1 | SRR1548194 (isolate 1) | 0.25 | SRR1554083 (isolate 16) | 96 |
| 14 | SRR1554184 (isolate 580) | 1.5 | SRR1554289 (isolate 2501) | 96 |

The original comparison covers patient 9 (SRR1542425 MIC 0.125 vs
SRR1544621 MIC 128) and patient 42 (SRR1544598 MIC 256 vs SRR1544616 MIC
256). The combined set is eight isolates from four patients: three
susceptible and five resistant, with three susceptible/resistant pairs
(patients 9, 1 and 14) plus the patient 42 stable-high-MIC control.

## Settings

- FUNGAR v2.0.3, commit `863be4ddb258bec60bcc919915c85088b883e32a`.
- `-code 12` (Candida albicans nuclear code).
- `--min-support 3`.
- Effective defaults: `-orf 20` amino acids, query cover 10%, identity 95%.
- `--require-both-mates true`.
- 6 threads, 20-minute timeout per isolate.
- Same DIAMOND 2.1.24 and database hashes as the original comparison.

The added FASTQs were downloaded from NCBI SRA with `prefetch` and
`fasterq-dump`, processed one isolate at a time, and deleted after the
summary was written. The SRR1554289 transfer was interrupted once and
resumed; the completed `.sra` passed prefetch validation.

## Results

`comparison.md` and `comparison.json` contain the per-isolate tables.
Summary of the locus check:

| Run | Patient | MIC | FUNGAR loci | Shared | FUNGAR-only |
|---|---:|---:|---:|---:|---:|
| SRR1542425 | 9 | 0.125 | 6 | 5 | 1 |
| SRR1544621 | 9 | 128 | 5 | 5 | 0 |
| SRR1544598 | 42 | 256 | 5 | 5 | 0 |
| SRR1544616 | 42 | 256 | 5 | 5 | 0 |
| SRR1548194 | 1 | 0.25 | 5 | 4 | 1 |
| SRR1554083 | 1 | 96 | 8 | 6 | 2 |
| SRR1554184 | 14 | 1.5 | 5 | 5 | 0 |
| SRR1554289 | 14 | 96 | 4 | 4 | 0 |

Across the eight isolates, the shared FUNGAR/mycoamr loci include ERG11
K143R, F126L, R467K and V437I; CAP1 M140I; MRR1 L248V, V341E, Q350L and
E1020Q; MRR2 V451A; and UPC2 A643V/I142S. The expansion adds two independent
ERG11 resistance alleles to the comparison: R467K in patient 1 and V437I in
patient 14.

The added pairs also show the paired-transition pattern in the mycoamr
output. In patient 1, ERG11 R467K is absent in the susceptible isolate and
appears homozygous in the resistant isolate, inside an acquired LOH tract.
In patient 14, ERG11 V437I is heterozygous in the susceptible isolate and
homozygous in the resistant isolate, with the ERG11 locus moving into LOH.
These observations are consistent with the LOH/zygosity mechanism but are
not scored as causal; see `compare_patient1.log` and `compare_patient14.log`.
FUNGAR reports the same ERG11 substitutions but not their zygosity, allele
fraction or LOH state.

## Discordant loci

These are listed, not scored:

- MRR1 position 171: FUNGAR reports S171P, mycoamr reports L171P. The codon
  agrees, the reference amino acid does not; this is a reference/database
  discrepancy, not two independent variants.
- MRR1 V27I, S757P and G947S appear in mycoamr and not FUNGAR. They are not
  FungAMR-curated in the retained output and are not counted as errors.
- ERG11 L238F appears in FUNGAR for SRR1554083 with 3 supporting reads;
  mycoamr does not make the same call. Low support makes this a review item,
  not a scored disagreement.
- FUNGAR can emit a comma-separated gene field such as
  `Cdr1, Erg11_P10613`. The expansion comparison skips ambiguous multi-gene
  rows and retains the resolved single-gene row when present. This avoids
  double-counting the same ERG11 V437I call.

## Limits

- Eight isolates from four patients; descriptive only.
- The added pairs are not independent biological replicates: each patient
  contributes one susceptible and one resistant isolate.
- FUNGAR reports mutation presence. It does not report zygosity, allele
  fraction, LOH or phase, so shared loci do not test the paper's
  distinguishing states.
- mycoamr substitution counts cover all annotated genes, not only FUNGAR's
  database; raw counts are not comparable as false-positive rates.
- Variant truth labels exist only for the added pairs' ERG11 loci
  (R467K/V437I, added 2026-12-15) and are scored against mycoamr in
  the truth-set evaluation, not here; no FUNGAR sensitivity,
  specificity or accuracy is claimed from this comparison.
- ChroQueTas remains out of scope: it requires an assembly or proteome and
  cannot consume these reads. See `notes/chroqueta-scope.md`.

## Reproduce

```bash
# Download one accession at a time (about 2-3 GB compressed, 5-7 GB FASTQ)
prefetch --max-size 20G --output-directory sra SRR1548194
fasterq-dump --split-files --skip-technical --threads 6 \
  --outdir reads sra/SRR1548194/SRR1548194.sra

PATH=/opt/anaconda3/envs/fungar_env/bin:$PATH /usr/bin/timeout 1200 \
  /var/folders/q6/cp9jx5g5667ctxzvhphw5qqh0000gn/T/opencode/fungar/fungar \
  -id SRR1548194 -sp Candida_albicans \
  -1 reads/SRR1548194_1.fastq -2 reads/SRR1548194_2.fastq \
  -o data/validation/fungar_expansion/SRR1548194 \
  -c 6 -code 12 --min-support 3

.venv/bin/python examples/compare_fungar_expansion.py
```

The exact accession-level read counts, output hashes and commands are in
`provenance.json`.

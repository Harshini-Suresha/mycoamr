# FungAMR↔ENA cohort mining (improvement item 5)

Source: FungAMR `FungAMR_070425` (Bédard et al. 2025,
doi:10.1038/s41564-025-02084-7; CC BY-NC-ND 4.0 — this report and the
manifest contain only join facts: run accessions, strain labels, record
IDs, PubMed IDs, drugs and MIC values) joined to ENA
*Candida albicans* (taxon 5476) `library_strategy="WGS"` read runs.
Fetched 2026-12-15.

## §4a sizing, reproduced on the pinned release

| quantity | §4a (Dec 2026) | this run |
|---|---:|---:|
| FungAMR rows | 35,792 | 35,792 |
| rows with a numeric MIC (any number in field) | 31,300 | 31,300 |
| … also with a strain identifier | 6,031 | 6,031 |
| … *C. albicans* | 1,093 | 1,093 |
| distinct raw `strain_ID` values (*C. albicans*) | 290 | 290 |
| distinct papers (*C. albicans*) | 49 | 49 |
| ENA *C. albicans* WGS runs | 4,729 | 4,508 |
| … with ENA strain exactly `SC5314` | 1,259 | 1,208 |

ENA counts drift between snapshots (reclassified/submitted runs); the
FungAMR side reproduces exactly because the release is pinned.

## Join result

1,265 ENA runs matched 62
normalised strain keys (12 placeholder
keys such as `ND`/`Variable` were never candidates):

| classification | strain keys | runs |
|---|---:|---:|
| ambiguous_numeric_label | 13 | 15 |
| candidate_new | 33 | 33 |
| ford_overlap | 15 | 15 |
| reference_sc5314 | 1 | 1202 |

- `reference_sc5314` — excluded; the mapping reference, not an isolate.
- `ford_overlap` — runs already in `data/ford2015_cohort.tsv` (the FungAMR
  rows for these strains come from Perea et al. 2001, whose isolate
  numbers Ford et al. later sequenced). Not new data.
- `ambiguous_numeric_label` — ≤2-digit numeric tokens, pure-numeric
  tokens matched only via `sample_alias`, or generic `P4`-style tokens.
  Verified as collisions, not matches: Goldman 2004's isolates are from
  Brazilian AIDS patients and Desnos-Ollivier 2008's from the French
  reference centre, whereas PRJNA991137's numbered isolates are from a
  vulvovaginal-recurrence study. Excluded.
- `candidate_new` — distinctive tokens with an ENA WGS run, not in Ford
  (studies: PRJNA1264048, PRJNA613282, PRJNA664290, PRJNA689765, PRJNA892132). Includes `sample_alias`-only
  matches such as Gong 2023's F-codes (PRJNA689765 — the same paper as
  the FungAMR rows) and Coste 2007's DSY732/DSY735.

## Serial-series assessment

A serial candidate needs ≥2 ENA runs for one strain key **and** ≥2
distinct MICs for the same drug in FungAMR. Candidates:
none.

At the per-token level no strain is a serial candidate (≥2 runs and ≥2 distinct MICs for one drug): each matched isolate has one run and one MIC per drug. **At the group level the route is positive.** Coste et al. 2007 describe five groups of related clinical isolates; 9 of their 15 isolates have ENA WGS runs (complete groups: A, B, C), in PRJNA1264048 under their DSY sample aliases (the runs' ENA strain field misleadingly reads SC5314). Groups A–C are usable susceptible→resistant related-isolate series with fluconazole MICs from the paper (Table 2) — see `data/coste2007_cohort.tsv`. Groups D and E have no ENA WGS run under their DSY codes. The remaining genuinely new matches (Gong 2023 F-codes in PRJNA689765; AMS/ATCC singletons) are cross-sectional.

Also note Siikala et al. 2010 (PMID 20876623): FungAMR itself encodes a
serial cohort (`Patient1_2001`→`Patient1_2004`, Patient2/4/5/6/7/8
series with MICs), but no ENA runs exist under those labels — serial in
the database, unsequenced in the archive. The Coste groups below are
the sequenced counterpart.

Per-run detail, cautions (non-paired/non-Illumina, multi-value MICs,
strain-field/sample-alias disagreements) and FungAMR provenance are in
`data/fungamr_ena_cohort.tsv`; Coste et al. 2007 groups with MICs are
in `data/coste2007_cohort.tsv`.

## Reproduce

```bash
python examples/build_fungamr_ena_cohort.py
# offline, from a saved ENA report:
python examples/build_fungamr_ena_cohort.py --ena-tsv PATH
```

FungAMR SHA-256: `d28ac0dc9a784d51cad3df6bbe232f50ccf40d2db2c11a841ec891991c8244c6`
ENA query: `https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=tax_eq%285476%29+AND+library_strategy%3D%22WGS%22&fields=run_accession%2Cstrain%2Csample_accession%2Csample_alias%2Cstudy_accession%2Cscientific_name%2Clibrary_layout%2Cread_count%2Cbase_count%2Cinstrument_platform&limit=10000&format=tsv` (fetched live from ENA portal API)

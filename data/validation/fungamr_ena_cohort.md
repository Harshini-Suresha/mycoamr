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

1,241 ENA runs matched 34
normalised strain keys (12 placeholder
keys such as `ND`/`Variable` were never candidates):

| classification | strain keys | runs |
|---|---:|---:|
| ambiguous_numeric_label | 8 | 8 |
| candidate_new | 10 | 10 |
| ford_overlap | 15 | 15 |
| reference_sc5314 | 1 | 1208 |

- `reference_sc5314` — excluded; the mapping reference, not an isolate.
- `ford_overlap` — runs already in `data/ford2015_cohort.tsv` (the FungAMR
  rows for these strains come from Perea et al. 2001, whose isolate
  numbers Ford et al. later sequenced). Not new data.
- `ambiguous_numeric_label` — ≤2-digit numeric tokens matched in
  PRJNA991137 (a vulvovaginal-recurrence study whose isolates are also
  numbered 1–24). A string match here is not evidence of the same isolate;
  excluded pending verification against the source papers
  (Goldman 2004 / Desnos-Ollivier 2008).
- `candidate_new` — distinctive tokens with an ENA WGS run, not in Ford
  (studies: PRJNA613282, PRJNA664290).

## Serial-series assessment

A serial candidate needs ≥2 ENA runs for one strain key **and** ≥2
distinct MICs for the same drug in FungAMR. Candidates:
none.

No matched strain is a serial-series candidate (≥2 runs and ≥2 distinct MICs for one drug), so this route yields no new clonal series for the §4a design. The genuinely new matches are cross-sectional singletons, which that design rejects as confounded by strain background.

Per-run detail, cautions (non-paired/non-Illumina, multi-value MICs,
multiple token spellings) and FungAMR provenance are in
`data/fungamr_ena_cohort.tsv`.

## Reproduce

```bash
python examples/build_fungamr_ena_cohort.py
# offline, from a saved ENA report:
python examples/build_fungamr_ena_cohort.py --ena-tsv PATH
```

FungAMR SHA-256: `d28ac0dc9a784d51cad3df6bbe232f50ccf40d2db2c11a841ec891991c8244c6`
ENA query: `https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=tax_eq%285476%29+AND+library_strategy%3D%22WGS%22&fields=run_accession%2Cstrain%2Cstudy_accession%2Cscientific_name%2Clibrary_layout%2Cread_count%2Cbase_count%2Cinstrument_platform&limit=10000&format=tsv` (fetched live from ENA portal API)

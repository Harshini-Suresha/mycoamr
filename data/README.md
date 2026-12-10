# Cohort manifests

## `ford2015_cohort.tsv`

The 42 *C. albicans* isolates of Ford et al. 2015 (eLife,
[doi:10.7554/eLife.00662](https://doi.org/10.7554/eLife.00662)), BioProject
`PRJNA257929`, with their ENA run accessions.

The archive records each run's `strain` field as the isolate number the paper
uses, so runs join to the paper's published MICs directly. That join is the
reason this cohort is usable at all: a join through FungAMR's strain
identifiers recovers only about 29 *C. albicans* isolates with both an MIC
and deposited reads, because 1,259 of the 4,729 *C. albicans* WGS runs on ENA
are the SC5314 reference strain.

Columns:

| column | meaning |
|---|---|
| `run_accession` | ENA/SRA run |
| `isolate` | the paper's isolate number |
| `patient` | the paper's patient number, where the MIC is transcribed |
| `fluconazole_mic_ug_ml` | fluconazole E-test MIC, µg/mL |
| `mic_source` | blank where the MIC has not been transcribed yet |
| `library_layout`, `base_count` | from ENA |

**MICs are transcribed by hand and only where verified.** 13 runs across 5
patients carry a value; the remaining 29 are blank and are to be read from
the paper's tables. A blank is not a missing measurement — the paper reports
MICs for all 43 isolates — it means nobody has copied it across yet. Do not
treat a blank as zero or as susceptible.

See `STRATEGY.md` §4a for the design these support, including the registered
predictions and the internal negative control (patient 42, MIC unchanged).

# Cohort manifests

## `ford2015_cohort.tsv`

The 42 sequenced *C. albicans* isolates of Ford et al. 2015 (eLife,
[doi:10.7554/eLife.00662](https://doi.org/10.7554/eLife.00662)), BioProject
`PRJNA257929`, joined to the fluconazole MICs in the paper's Table 1.

**37 of the 42 runs carry a verified MIC, across 10 patients with two or
more isolates each.** That is the dataset the design in `STRATEGY.md` §4a
needs.

### Why this cohort and not a database join

A join through FungAMR's strain identifiers recovers only about 29
*C. albicans* isolates with both an MIC and deposited reads, because 1,259
of the 4,729 *C. albicans* WGS runs on ENA are the SC5314 reference strain.
This cohort works instead because ENA's `strain` field carries the paper's
own isolate numbers, so runs join to published MICs directly.

### The MIC gradient

Fold-change across each patient's series, which is what the analysis
correlates against:

| patient | isolates | MIC range (µg/mL) | fold |
|---|---|---|---|
| 9 | 2 | 0.125 → 128 | 1024× |
| 1 | 16 | 0.25 → 96 | 384× |
| 14 | 3 | 1.5 → 96 | 64× |
| 59 | 3 | 2 → 128 | 64× |
| 16 | 3 | 4 → 96 | 24× |
| 15 | 2 | 4 → 64 | 16× |
| 43 | 2 | 0.125 → 0.75 | 6× |
| 7 | 2 | 0.25 → 0.75 | 3× |
| 30 | 2 | 0.5 → 0.75 | 2× |
| **42** | 2 | **256 → 256** | **1×** |

Six patients rise 16-fold or more; four barely move. Patient 42 does not
move at all. This is a gradient rather than two groups, so the test can be a
rank correlation between MIC fold-change and the number of zygosity
transitions, which is stronger than a two-group comparison and does not
depend on where a threshold is drawn.

### Provenance columns, and why they are there

| column | meaning |
|---|---|
| `run_accession` | ENA/SRA run |
| `ena_strain_label` | the label ENA carries, verbatim |
| `isolate` | the paper's isolate number |
| `patient` | the paper's `PT` column |
| `fluconazole_mic_ug_ml` | Table 1, "E-test MIC (µg/mL)" |
| `mic_source` | blank exactly where Table 1 is blank |
| `isolate_mapping` | how the run was matched to the isolate |
| `caution` | a reason to treat the row carefully |

Three things are recorded rather than assumed.

**Five blanks are blank in Table 1.** Isolates 2823, 3184, 3281, 1691 and
4018 have no MIC in the source. A blank is not zero and not susceptible.

**Patient 1's mapping is inferred, and marked so.** ENA labels those runs
`TWTC1`–`TWTC9` and `TWTC11`–`TWTC17`; Table 1 numbers the same patient's
strains 1–9 and 11–17. Both lists contain exactly the same numbers and both
skip 10, which is strong corroboration — but the paper never states the
mapping, so every such row carries
`isolate_mapping = inferred_twtc_to_strain_number`. Patient 1 is the largest
series in the cohort, 16 isolates, so it matters most and is the row set to
drop first in a sensitivity check.

**Strain 15 is flagged.** It was treated with clotrimazole rather than
fluconazole, and Table 1 does not say which drug its MIC of 24 was measured
against. Flagged rather than dropped, so the choice is visible.

Isolate 4380 appears in Table 1 with no MIC and has no run in the
BioProject, so it is absent here.

## `fungamr_ena_cohort.tsv`

The FungAMR↔ENA join mined in `STRATEGY.md` §4a (improvement item 5),
built by `examples/build_fungamr_ena_cohort.py`. One row per matched ENA
WGS run, joining on the run's `strain` field **and** `sample_alias`
(`match_route`; alias-only matches include Gong 2023's F-codes). With
`classification` ∈ {`reference_sc5314`, `ford_overlap`,
`ambiguous_numeric_label`, `candidate_new`} and a `serial_series_candidate`
flag (≥2 runs and ≥2 distinct MICs for one drug — none per token; the
group-level series is in `coste2007_cohort.tsv` below). FungAMR is
CC BY-NC-ND 4.0: the manifest carries only join facts (run accessions,
strain labels, record/PubMed IDs, drugs, MICs), not a normalised copy
of the database. Cite Bédard et al. 2025 for any use.

## `coste2007_cohort.tsv`

Coste et al. 2007 (doi:10.1128/ec.00151-07, PMC2043391, Tables 1–2):
five groups (A–E) of related *C. albicans* clinical isolates, each a
fluconazole-susceptible progenitor with resistant derivatives that
acquired hyperactive TAC1 alleles by LOH/gene conversion. Fluconazole
MICs are transcribed from Table 2; ENA runs (study PRJNA1264048) are
joined by DSY `sample_alias` — **groups A–C are complete (9 runs,
paired Illumina); groups D–E have no ENA run under their DSY codes**
(blank `run_accession`, flagged in `caution`). Caution: those runs'
ENA `strain` field reads `SC5314`; the DSY alias is the isolate's
identity. As Coste's paper already reports the TAC1-LOH mechanism,
this cohort validates the measurement pipeline post hoc; it is not an
independent pre-registered test (Scott remains that).

### Cost of sequencing the whole cohort

42 runs at roughly 20 minutes each of download, alignment and calling:
about 14 hours unattended. The two isolates of patient 9 and the two of
patient 42 are the informative extremes and are done first.

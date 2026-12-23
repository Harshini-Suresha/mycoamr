# Can the clinical test be powered? What the public data actually allows

Searched 2026-12-23. The binding constraint on this project has been treated as
"find more cohorts". That framing is wrong, and the search says why.

## Reads are not the constraint

ENA holds **4,950** *C. albicans* WGS runs (`tax_tree(5476)`, library_strategy
WGS). Sequence has never been the limit.

## Phenotypes are, and they are not in the metadata

Of the **431** *C. albicans* BioSamples in NCBI that mention fluconazole at all,
**zero** carry a structured MIC attribute. Checked by parsing all 431 records:
80 distinct attribute names in total (strain, geo_loc_name, collection_date,
isolation_source, host, treatment, ...), **not one** susceptibility field. Most
fluconazole mentions are experimental-evolution `treatment` values
("growth in YPD solid medium + fluconazole"), not clinical susceptibility.

Counts for completeness: *C. auris* 132 samples mention fluconazole,
*C. tropicalis* 10.

**Consequence: no automated harvest of genome+MIC pairs is possible.** Phenotypes
live in the supplementary tables of individual papers and have to be taken from
each paper by hand. Any plan that assumes a queryable phenotyped cohort is built
on something that does not exist.

## The one concrete, open, usable cohort found

**Ford et al. 2015, eLife, "The evolution of drug resistance in clinical isolates
of Candida albicans"** (PMID 25646566, PMC4383195, doi 10.7554/eLife.00662)

- **43 isolates from 11 oral candidiasis patients**, as time series
  (2-16 isolates per patient).
- **Per-isolate E-test fluconazole MIC in ug/mL, in Table 1** — read directly
  from the open full text, not inferred. Table 1 columns: Publication name, PT,
  Strain, Entry date, Drug treatment, Dose (mg/day), **E-test MIC (ug/mL)**,
  Depth of coverage, Reads, Percent aligned.
- **Reads public at NCBI SRA `PRJNA257929`**, no application needed.
- Each isolate is a single colony, so "a single diploid genotype".
- In each series the first isolate predates any azole treatment, and resistance
  rises along the series.

### Why this design is better than more isolates would be

43 isolates across 11 patients is **not** n=43: serial isolates from one patient
share ancestry, so the independent unit is the patient and a between-isolate
test would be pseudo-replicated at about n=11. That is not an improvement on the
current n=25.

The value is the **paired within-host design**. Each series runs from a
pre-treatment progenitor to a resistant endpoint **in the same genetic
background**. That allows the question the project actually needs to answer:

> within a patient, as fluconazole MIC rises, does P(no wild-type copy) at
> resistance loci rise with it -- and does it track the MIC better than
> presence/absence of the same variants?

That is a paired test, it removes between-patient confounding, and it is the
form in which the buffering thesis makes its sharpest prediction: the buffered
heterozygote should sit at an intermediate MIC, and loss of the wild-type copy
should coincide with the step up in MIC.

It can also still come out null. It is a real test, not a formality.

## Not usable / not reachable

- **Jay et al. 2026** (bioRxiv 10.64898/2026.10.28.762049): in Europe PMC as
  preprint PPR1353400 but **not open access and not in EPMC full text**;
  bioRxiv returns HTTP 429 to automated fetches. Phenotype table not obtainable
  from here. This is the most promising recent cohort and remains unexamined.
- **Ropars et al. 2018** (Nature Communications): nature.com redirects
  automated fetches to a login IdP. Not read.
- NCBI Pathogen Detection has no fungal organism directories, so its AST
  browser contributes nothing here.

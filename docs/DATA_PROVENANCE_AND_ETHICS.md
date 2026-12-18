# Data provenance and research ethics

Every isolate analysed in this project was cultured from a person. The
sequencing runs come from clinical studies of patients, from bloodstream
infections, and in one surveyed cohort from mothers and their infants. Nothing in this repository said so before this file existed,
and that was the gap it closes: a reader could previously audit the
statistics in detail and find no statement of where the material came from
or under whose approval it was collected.

## What this project did and did not do

**No human subjects were recruited, consented, sampled or contacted for
this work, and no new sequencing was performed.** Every run analysed here
was already public in the European Nucleotide Archive or the NCBI Sequence
Read Archive when this project read it. The work is a secondary analysis of
deposited microbial genome data.

Ethical approval for the collection of each isolate rests with the original
depositing study, under that study's own institutional review, and is
documented in that study's publication — not here, and this project makes no
claim to approvals of its own. No separate approval was sought, because
secondary analysis of already-public, de-identified microbial sequence data
is not human-subjects research under the common frameworks. That judgement
is stated plainly here so a reader or reviewer can disagree with it rather
than having to infer that it was made.

## The organism is the subject, but the host is implicated

The analysed genome is *Candida albicans*, not the patient. But the
distinction is not absolute and should not be presented as though it were:

- **Host reads.** Sequencing of a clinical swab or blood culture can carry
  human DNA. This project calls variants against a *C. albicans* reference,
  so human reads largely fail to map and are not analysed. It does not
  thereby guarantee a deposit is free of host sequence. Where that matters
  it is the depositing archive's screening and the submitter's
  responsibility, and this project neither re-screens the deposits nor
  redistributes raw reads.
- **Re-identification.** The quantities this project derives — allele
  fractions, zygosity posteriors, LOH tracts in a fungal genome — carry no
  human genotype and cannot identify a patient.
- **Linkage.** Some cohorts are small, serially sampled, and tied to
  described clinical courses. A series of three isolates from one patient
  with a documented MIC trajectory is not an anonymous unit in the way a
  large cross-sectional cohort is. This project reports such series by their
  archive accession and the study's own patient label, both already public,
  and adds no clinical detail beyond what the source paper published.

## Cohorts analysed, and where their approvals live

| cohort | material | approval documented in |
|---|---|---|
| Ford 2015 | serial clinical isolates | Ford, Funt, Abbey et al., "The evolution of drug resistance in clinical isolates of *Candida albicans*", *eLife* 2015, doi:10.7554/eLife.00662 |
| McTaggart 2020 | serial clinical isolates | the depositing study |
| Scott 2026 | serial bloodstream isolates | Scott et al., *Microbial Genomics* 2026, doi:10.1099/mgen.0.001659 |
| Coste 2007 | matched progenitor/derivative clinical isolates (CHUV) | Coste et al. 2007, and 2006 for the series |
| PRJNA926612 | oral isolates from mother–infant dyads, infants included | Alkhars et al., *J Fungi* 2023, doi:10.3390/jof9050580; *PLOS ONE* 2024, doi:10.1371/journal.pone.0290938 |
| atlas runs | public *C. albicans* WGS, mixed provenance | the depositing studies |

PRJNA926612 deserves a specific note. It was surveyed for this project and
then **excluded** from the analysis (ANALYSIS_PLAN.md v1.9) because its
fluconazole MICs do not vary. It is listed here anyway: it was read, its
structure was parsed down to subject and visit, and a record of what was
examined should not quietly omit what was discarded. No isolate-level data
from it enters any result, and no attempt was made to link its subject
identifiers to anything outside the archive.

## What this project will not do with these data

- It will not attempt to re-identify a subject, or to link archive subject
  identifiers to any external source.
- It will not redistribute raw reads. Reports carry derived, aggregate or
  per-variant quantities on the fungal genome, with accessions so a reader
  can obtain the originals from the archive themselves under the archive's
  terms.
- It will not add clinical detail beyond what each source study published.

## Database licensing

Resistance records come from FungAMR under **CC BY-NC-ND 4.0**, which
permits non-commercial use without modification. `mycoamr` fetches the
release at runtime rather than redistributing it, and does not alter its
records. Gene identifiers come from the Candida Genome Database. Cite both
in work that uses this package. This is restated from `CONTRIBUTING.md` so
that a reader who finds only this file still sees the constraint.

## If you think this is wrong

If you believe a deposit analysed here was made without adequate consent,
carries host sequence it should not, or should not be used for this purpose,
that is worth raising. Open an issue, or contact the maintainer. The right
response to a credible objection is to stop using the data and say so in
`ANALYSIS_DEVIATIONS.md`, not to argue that the archive's terms permit it.

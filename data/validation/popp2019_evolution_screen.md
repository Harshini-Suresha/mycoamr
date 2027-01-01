# Screen: Popp et al. 2019 parasexual evolution cohort, and the species question

Run 2027-01-01, after the day's sweep
(`new_cohort_screen.md`, `new_cohort_sweep_2027-01-01.md`) concluded that
route 1 — experimental evolution with per-lineage MIC — is the best
remaining route to a testable stratum. This screen asks whether route 1
was searched exhaustively, and whether the species set was.

## The species set is closed, and was closed before screening began

*C. parapsilosis* appears 28 times in this repository and in none of the
cohort screens, which looked like a gap. It is not. v1.13 excluded it on
heterozygosity, and the reason is recorded in `panels/panel.py`:

> 2-6 heterozygous variants per kb, against 3.2-9.9 in *C. albicans* and
> 0.16-0.95 in *C. parapsilosis*. [...] a buffering hypothesis needs
> heterozygosity to lose.

The same criterion removes *C. glabrata* and *C. auris* (haploid or
effectively clonal). So the diploid, adequately heterozygous set is
*C. albicans* and *C. tropicalis*, which is what has been screened. No
species gap exists.

## Popp et al. 2019 — the best-designed candidate found, and why it fails

mBio 10:e02740-18 (PMC6428756), read via NCBI E-utilities because both the
publisher and the PMC web front end refuse automated clients. On design it
is the closest match to the registered need that any sweep has produced:

- engineered **heterozygous** parents in one isogenic SC5314 background;
- fluconazole passaging that drives loss of the wild-type allele;
- **per-clone MIC** beside per-clone zygosity at *ERG11*, *MRR1*, *TAC1*
  and *UPC2* (Tables 1-4), with duplicate independent lineages throughout.

It fails on the instrument, not the design. Searching the full text for
`PRJNA`, `PRJEB`, `SRR`, `SRP`, `SRX`, `ERR` and `GSE` returns **nothing**,
and the article carries no data-availability statement. Zygosity was
established by Southern hybridisation and by Sanger sequencing of PCR
products (Microsynth Seqlab), gene by gene, with named primers. mycoamr's
P(no wild-type copy) is a posterior over read-level allele depths; a
chromatogram gives presence or absence and no allele fraction, so there is
nothing for the instrument to read. This is the same disqualifier recorded
for the Mycopathologia 2026 *C. tropicalis* cohort, reached independently.

## What its MIC table does and does not add

Table 1 lists isogenic het -> hom pairs with MICs (SC5314 = 0.5 ug/ml):

| gene | substitution | het MIC | hom MIC | fold |
|---|---|---:|---:|---:|
| *ERG11* | G464S | 2 | 4 | 2x |
| *MRR1* | P683S | 4 | 16 | 4x |
| *TAC1* | G980E | 2 | 8 | 4x |
| *UPC2* | G648D | 2 | 4 | 2x |

Each in two independent lineages, both giving the same values. Taken at
face value this is +1 to +2 doublings on losing the wild-type copy, which
is the direction the model predicts.

**It adds no independent evidence.** The MICs are not Popp's measurements:
the table attributes them to refs 42 (Sasse 2012), 62 (Schubert 2011), 60
(Sasse 2011) and 31 (Heilmann 2010), and three of those four are already
rows in `allele_replacement_synthesis.tsv`. Counting Popp would be
double-counting the same primary measurements through a secondary table.

## The one gap it looked able to fill, and why it stays open

`allele_replacement_synthesis.tsv` carries *TAC1* G980E with `NA` in both
effect columns. Popp's table appears to supply them. Checking the primary
source instead of the secondary table shows it does not:

Sasse et al. 2011 (PLoS One 6:e25623, ref 60) introduced G980E **into both
endogenous *TAC1* alleles**. It reports no heterozygous strain and no
heterozygous MIC. Its values are wild-type 0.39 -> homozygous 3.13 ug/ml,
an 8-fold (3-doubling) step by a microdilution method in SD medium.

Popp's table instead gives wild-type 0.5, het 2, hom 8 — a 16-fold
wild-type-to-homozygous step, against the primary source's 8-fold, on a
different baseline. The het value has no traceable primary measurement and
the two sources disagree on the step that both do report.

**The row stays `NA`.** Filling it would mean taking a number from a
secondary table that conflicts with its own cited source, in the one
direction that favours the hypothesis. The gap is justified, which is the
result of this check.

## Conclusion

Route 1 is now searched as well as routes 2 and 3. The best-designed
cohort in the literature has per-clone MIC and per-clone zygosity at four
resistance genes and still cannot be used, because it predates the
requirement for deposited reads. Nothing here changes the standing
conclusion: no public cohort combines retained heterozygosity at a
resistance locus with per-isolate MIC variance at stratum size, and the
named triggers (`PRJNA1452242`, the two inaccessible supplements) remain
the route, alongside the prospective design.

## Trigger recheck and second route-1 search, 2027-01-01 (later the same day)

Asked directly whether a deposited evolution cohort exists that this
project has not seen.

| accession | runs in ENA today |
|---|---:|
| `PRJNA1452242` | 0 |
| `PRJNA1427196` | 0 |

Both still embargoed. A further literature search for evolved-clone WGS
with per-clone MIC returned one cohort not named in the earlier sweeps --
Nature Communications 2023, tandem *ERG11* duplications in an expanding
*C. tropicalis* population -- and it is already cited in `ANALYSIS_PLAN.md`
and `references.bib`. Its zygosity observation covers five isolates
(3 heterozygous, 2 homozygous), far below stratum size, and they are
clinical rather than evolved.

Everything else returned was a cohort already screened and rejected, on
grounds already recorded: population rather than single-colony sequencing,
no per-clone MIC, or no deposit.

**Route 1 is therefore closed for public data.** What the route needs is an
evolution experiment run with per-lineage MIC and single-colony sequencing,
which is bench work this project does not do. It is registered as the
prospective design, not attempted here, and the manuscript claims nothing
that depends on it.

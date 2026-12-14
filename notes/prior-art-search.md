# Prior-art search: zygosity, LOH, phase and MIC across serial isolates

Search date: 2026-12-13  
Search owner: mycoamr manuscript preparation  
Reproducer: `examples/prior_art_search.py`  
Raw results: `notes/prior-art-search-results.json`

## Question

Across serial clinical fungal isolates, has anyone already tested whether
per-variant zygosity, loss of heterozygosity (LOH), or cis/trans phase
transitions quantitatively track changes in antifungal MIC, including the
possibility that a wild-type allele buffers a heterozygous resistance allele
or that two resistance alleles occur in trans?

This is narrower than “is LOH involved in azole resistance?” That broader
question is already answered: LOH is a well-established route to azole
resistance in *Candida*. The question here is whether the *per-variant,
phase-aware, serial-isolate MIC trajectory* has already been tested.

## Bottom line

**The broad novelty claim is not defensible.** The search identified direct
precedents:

- **Ford et al. 2015 (eLife)** sequenced 43 serial oral isolates from 11
  patients, had E-test MICs, and reported that LOH events were commonly
  associated with acquired fluconazole resistance. This is a direct
  LOH-versus-acquired-resistance study in serial clinical isolates.
- **Scott et al. 2026 (Microbial Genomics)** analysed 101 bloodstream isolates
  from 55 patients, including serial isolates from 19 patients. They found
  extensive LOH, aneuploidy and CNV, and showed that a heterozygous *ERG251*
  W145* variant drives azole tolerance. They tested genome-wide and
  chromosome-level heterozygosity against supra-MIC tolerance (SMG), not
  against MIC: all 101 isolates were fluconazole-susceptible by EUCAST MIC.
- **Vande Zande et al. 2024 (PLoS Pathogens)** experimentally dissected a
  stepwise CNV-then-*KSR1*-LOH trajectory that produced a >500-fold decrease
  in azole susceptibility. This establishes the mechanism and the MIC effect,
  albeit in evolved laboratory lineages rather than a clinical serial cohort.
- **Després et al. 2025 (Genetics)** used allele-specific CRISPR-Cas9 to induce
  targeted LOH and recapitulated an LOH event that increases fluconazole
  resistance. This is functional validation of LOH as a resistance mechanism,
  not a cohort-level MIC association.

**The remaining gap is methodological and quantitative.** I did not identify a
study that does all of the following in serial clinical isolates:

1. resolves per-variant zygosity/allele fraction from reads;
2. resolves cis/trans phase (or explicitly reports when phase is unresolved);
3. treats LOH/zygosity change as a temporal exposure variable;
4. tests those transitions against the MIC trajectory across isolates; and
5. evaluates compound heterozygosity, including a resistance allele buffered
   by a wild-type allele.

That is the defensible contribution: not “first LOH–MIC link,” but
“genotype-resolution, phase-aware quantification of zygosity/LOH transitions
that exposes buffering and exposure states bulk mutation calls cannot express.”

## Evidence table

| Study | Design | What was tested | What remains open |
|---|---|---|---|
| Ford et al. 2015, eLife, doi:10.7554/eLife.00662 | 43 serial oral isolates, 11 HIV patients; WGS, E-test MIC | LOH events associated with acquired fluconazole resistance; aneuploidies mostly transient and not correlated with resistance | Single-colony isolates, no per-variant allele fraction or phase; no formal per-variant zygosity-transition/MIC model; no compound-heterozygosity analysis |
| Scott et al. 2026, Microb Genom, doi:10.1099/mgen.0.001659 | 101 bloodstream isolates, 55 patients, 19 serial sets; EUCAST MIC and supra-MIC growth (SMG) | Extensive LOH/aneuploidy/CNV; heterozygous *ERG251* W145* drives tolerance; genome-wide heterozygosity did not correlate with SMG, with chromosome-level correlations | All isolates were fluconazole-susceptible by MIC, so MIC changes could not be tested; heterozygosity was bulk/chromosomal, not per-variant phase; no cis/trans resolution |
| Vande Zande et al. 2024, PLoS Pathog, doi:10.1371/journal.ppat.1012497 | Experimental evolution; WGS, phenotyping | Sequential Chr4 CNV followed by ChrR *KSR1* LOH; >500-fold azole susceptibility decrease; recurrent *KSR1* LOH in independent lineages | Evolved laboratory lineages, not serial clinical isolates; no per-variant phase/MIC trajectory in patients |
| Després et al. 2025, Genetics, doi:10.1093/genetics/iyaf154 | Allele-specific CRISPR-Cas9; long-read validation | Targeted LOH recapitulates an LOH event that increases fluconazole resistance; genome-wide allele-specific sgRNA database | Functional mechanism, not a serial-isolate cohort or MIC association; does not test natural phase transitions |
| Selmecki et al. 2006, Science, doi:10.1126/science.1128242 | Clinical/laboratory *C. albicans*; aneuploidy mapping | Isochromosome 5L and aneuploidy associated with azole resistance; gain/loss tracks resistance changes | Aneuploidy, not LOH per se; not per-variant phase/MIC across serial isolates |
| Forche et al. 2011, mBio, doi:10.1128/mBio.00129-11 | Experimental stress; LOH assays | Oxidative stress, heat and antifungals increase LOH rates; stress type changes LOH class | Mechanism/rates, not clinical MIC trajectories |
| Coste et al. 2006, Genetics, doi:10.1534/genetics.105.054767 | Clinical *C. albicans* | *TAC1* mutation coupled with chromosome 5 LOH mediates azole resistance | Candidate-gene mechanism; not a systematic zygosity/phase-MIC analysis |
| Dunkel et al. 2008, Mol Microbiol, doi:10.1111/j.1365-2958.2008.06309.x | Clinical *C. albicans* | *MRR1* mutation followed by LOH causes *MDR1* overexpression and fluconazole resistance | Candidate-gene mechanism; not per-variant phase/MIC trajectory |
| Gador-Whyte et al. 2026, Microb Genom, doi:10.1099/mgen.0.001710 | Review of fungal AMR databases/tools | Notes that ChroQueTas requires an assembled genome, is coding-only, and is limited for minor populations/heterozygosity | Confirms the tool gap; not a primary LOH-MIC study |
| FUNGAR 2026, BMC Bioinformatics, doi:10.1186/s12859-026-06636-4 | Read-based fungal AMR detection | Detects curated resistance mutations directly from short reads | Output is mutation support; no per-variant zygosity/phase/LOH state; comparison here is presence/absence only |

## What is already established

- LOH can remove a wild-type allele and expose a resistance allele; this is a
  canonical mechanism in *C. albicans* and other fungi.
- Clinical serial isolates can acquire LOH during infection, and LOH has been
  associated with acquired fluconazole resistance (Ford 2015).
- Heterozygosity can modulate azole *tolerance* without changing MIC (Scott
  2026), and a heterozygous *ERG251* loss-of-function allele can drive
  tolerance.
- Aneuploidy/CNV and LOH can act sequentially to produce large MIC shifts
  (Vande Zande 2024; Selmecki 2006).
- Read-based tools such as FUNGAR detect curated mutations, but their retained
  outputs do not resolve cis/trans phase or LOH status.

## What is not established by the identified literature

- A per-variant, read-backed analysis that distinguishes:
  - heterozygous resistance allele with wild-type partner;
  - LOH/homozygous resistance allele;
  - two resistance alleles in cis versus in trans;
  - unphased ambiguity; and
- a quantitative test of those states against MIC changes across serial
  isolates from the same patient, with the wild-type-buffering case modelled
  explicitly.

This is the gap the case studies and the expanded comparison should target.
The contribution is a measurement/interpretation advance, not the discovery
that LOH can cause resistance.

## Search strategy

### Databases

- Europe PMC REST API (`resultType=core`, top 25 per query).
- PubMed E-utilities `esearch` (counts only).
- OpenAlex works and citation chains.

### Primary queries

Twenty-four queries were run. Full query strings, counts and retrieved
records are in `notes/prior-art-search-results.json`. The core queries were:

| ID | Topic | Europe PMC hits | PubMed hits |
|---|---|---:|---:|
| q01 | LOH and azole resistance in serial Candida isolates | 443 | 6 |
| q02 | zygosity/heterozygosity versus MIC in Candida/fungi | 428 | 8 |
| q03 | LOH versus MIC across fungi | 521 | 7 |
| q04 | LOH in serial/sequential fungal isolates | 63 | 5 |
| q06 | phasing/haplotype and antifungal resistance over time | 248 | 0 |
| q07 | heterozygous resistance mutation with wild-type allele | 212 | 2 |
| q09 | aneuploidy/CNV plus LOH in Candida | 512 | 27 |
| q11 | within-host evolution with heterozygosity/LOH/aneuploidy | 130 | 5 |
| q12 | heteroresistance as a near-miss concept | 332 | 15 |
| q14 | mycoamr-like ploidy/zygosity-aware fungal AMR tools | 33 | 0 |
| q15 | ChroQueTas/FUNGAR/MARDy comparisons | 41 | 4 |
| q17 | serial Candida isolates and fluconazole microevolution | 213 | 23 |
| q19 | compound heterozygosity in Candida/fungi (refined) | 623 | 15 |
| q20 | allele fraction/VAF and antifungal resistance | 363 | 20 |
| q21 | zygosity/heterozygosity in serial Candida isolates (refined) | 69 | 6 |
| q22 | LOH versus MIC in serial/longitudinal isolates (refined) | 279 | 0 |
| q23 | phased/read-backed LOH in Candida/fungi (refined) | 216 | 3 |
| q24 | heterozygous resistance in Candida/fungi (refined) | 9 | 1 |

The original q05 used the phrase “in trans” and returned 13,769 Europe PMC
hits, overwhelmingly unrelated; it was discarded as non-specific. The refined
q19–q24 queries replaced it for screening.

### Citation chaining

OpenAlex citation chains were retrieved for:

- Ford et al. 2015 (359 citing works; top 200 retrieved and title-screened);
- Scott et al. 2026 (5 citing works);
- Gador-Whyte et al. 2026 (2 citing works);
- Selmecki et al. 2006 (820 citing works; top 200 retrieved and
  title-screened).

The Ford and Selmecki chains were screened for titles mentioning LOH,
heterozygosity, serial isolates, MIC, tolerance, aneuploidy, phase or
antifungal resistance. No additional direct per-variant phase–MIC study
surfaced.

### Screening

- Title/abstract screening of the top 25 Europe PMC records per query.
- Full-text/preprint inspection for the closest hits: Ford 2015 (PMC4383195)
  and the Scott 2026 bioRxiv preprint (doi:10.1101/2025.10.27.684856).
- Abstract-level review for the remaining near-misses.
- Single screener; no PRISMA dual screening; no exhaustive full-text review of
  all 358 retrieved records.

## Limitations

- This is a documented scoping search, not a systematic review. It cannot
  prove that no study exists.
- Europe PMC/PubMed indexing is incomplete for some journals, preprints and
  non-English work.
- Most records were screened at title/abstract level; subscription full texts
  were not read.
- The search was designed around the mycoamr hypothesis and may miss work
  using different terminology (for example, “allelic imbalance,” “LOH
  exposure,” or “clonal interference”).
- Citation chains were capped at the top 200 works; older citing works and
  non-indexed theses were not exhaustively screened.

## Implications for the manuscript

1. Cite Ford 2015 as the direct precursor, not as a trivial antecedent. It
   already linked LOH to acquired resistance in serial isolates with MIC data.
2. Cite Scott 2026 as the closest modern serial-isolate study. It tested
   heterozygosity against tolerance in isolates that were all MIC-susceptible;
   it did not test LOH transitions against MIC changes.
3. Cite Vande Zande 2024 and Després 2025 for the causal LOH–resistance
   mechanism; do not claim to discover that mechanism.
4. Frame the novelty as genotype-resolution, phase-aware measurement and
   interpretation: wild-type buffering, LOH exposure, cis/trans compound
   heterozygosity, and unphased ambiguity, quantified against MIC trajectories.
5. Replace “first” or “nobody has tested” language with “to our knowledge, no
   study has resolved per-variant zygosity/phase transitions against MIC
   changes across serial isolates.”
6. If a stronger priority claim is desired, commission a dual-screened
   systematic review with full-text assessment. The current note is sufficient
   for honest manuscript framing, not for a formal priority claim.

## Candidate wording

> Prior work established that LOH can accompany acquired azole resistance in
> serial clinical isolates (Ford et al., 2015) and that heterozygosity can
> modulate azole tolerance without changing MIC (Scott et al., 2026). What has
> not been reported, to our knowledge, is a per-variant, read-backed analysis
> that resolves zygosity and cis/trans phase across serial isolates and tests
> whether those transitions track MIC changes, including compound
> heterozygosity in which a wild-type allele buffers a resistance allele.

This wording is deliberately bounded: it claims the measurement gap, not the
biology.

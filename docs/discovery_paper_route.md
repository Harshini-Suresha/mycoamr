# What a discovery paper would actually require

Written in answer to a direct question, with an explicit instruction not to
soften it. The honest answer is that a discovery paper is **not reachable from
the data that exists**, and the reason is already established in this repository
rather than being a new judgement.

## The requirement, stated precisely

A discovery paper has to show that `P(no wild-type copy)` predicts resistance
phenotype. That needs a cohort satisfying four conditions at once, recorded
earlier as requirements rather than wishes:

1. isolates sampled **without reference to resistance phenotype**;
2. **primary MIC on every isolate**, mapped accession by accession, not aggregate;
3. enough azole exposure that the MIC distribution **has a tail**;
4. heterozygosity retained at a resistance locus in **at least five** isolates.

**Conditions 1 and 3 are in structural tension, and that tension is the whole
problem.** A population under azole pressure has isolates that have finished
loss of heterozygosity. A population sampled without regard to phenotype is
almost entirely susceptible. The buffered intermediate state is precisely the
state public sequencing under-samples, for a reason in the sampling process
rather than by accident.

## Every candidate, and why each fails

| cohort | heterozygosity retained | phenotype tail | verdict |
|---|---|---|---|
| Gong 2023, n=48 | **no** — 36/48 zero reference reads at 87–155x | yes, 10 doublings | fails (1) by construction |
| Scott 2025, n=101 | yes, 0.3–0.65% | **no** — 100/101 at MIC50 0.5 | fails (3) |
| PRJNA926612, n=146 paired | unknown | **no** — 0.25–1 µg/mL, 100% susceptible, aggregate only | fails (3) |
| Ropars 2018, n=182 | yes, 65,629 het SNPs each | **no MIC data at all** | fails (2) |
| SENTRY | — | — | no reads ever deposited |
| mBio catheter cohort | — | — | unsuitable by design: MIC is not a property of the genotype |

This is not a shortlist of the promising ones. **All 646 ENA *C. albicans*
studies were swept, 2,449 eligible runs at draw time**, and the sweep found
essentially no further serial sets beyond the twelve already registered. The
search is finished, not unfinished.

Writing to authors for per-isolate MICs does not rescue any of these, which is
worth stating because it is the obvious cheap idea. The cohorts whose MICs are
aggregate-only are the ones that fail condition 3 anyway: knowing each isolate's
value does not create a tail where the published range is 0.25–1 µg/mL and
100% susceptible.

## So what would produce one

**Prospective sampling in a high-azole-exposure setting with per-isolate MIC.**
That is a collection protocol, not a database query, and it means new isolates
and new susceptibility testing.

Three routes, honestly costed.

**Route A — a collaborator with an existing collection.** Someone holding
serial or consecutive clinical isolates from an azole-exposed population, with
per-isolate MICs, who has not sequenced them or has sequenced without
publishing zygosity. They do the laboratory work; the computation is already
built. This is the only route that does not require the first author in a
laboratory, and it is a normal collaboration rather than a favour: the library
is the contribution being brought.
*Realistic timeline: months, and contingent on someone agreeing.*

**Route B — controlled-access or unpublished data.** Clinical sequencing held
outside ENA, in hospital or national collections. Requires applications, data
agreements, and usually an institutional sponsor.
*Realistic timeline: months to a year, with a real chance of nothing.*

**Route C — generate it.** Prospective collection and susceptibility testing.
*Ruled out: this project is explicitly a no-wet-lab project, and that
constraint is not up for renegotiation here.*

## Two lines never searched

The project's own record lists these as unexamined, and they are the only
places a cheaper answer could still be hiding: ***C. dubliniensis***, and
**allele-specific expression**. Neither is likely to resolve the tension above,
because the tension is about sampling rather than about organism, but neither
has been checked and so neither should be asserted to fail.

## The honest recommendation

**Do not reframe the current work as a discovery paper.** The evidence does not
support it, five pre-registered attempts failed upstream of their models, and a
reviewer who noticed would be right. Framing it that way is the one move that
could turn a publishable methods contribution into a rejected overclaim.

**The methods paper is not a consolation prize.** Neither ABAQS nor REMAG, both
accepted in the target category this month, discovers new biology. The bar in
that category is a measurable claim against named competitors, which this work
has, with calibration and synthetic ground truth that are stronger than the
comparators'.

**The discovery paper is a second paper, later, if the material appears.** The
registrations already stand and are timestamped; v1.32 is registered and waiting
for a cohort that can carry it. If Route A or B ever delivers, the analysis runs
unchanged against a pre-committed plan, which is a far stronger position than
most groups have — and it is only possible because the thresholds were not moved
when the data disappointed.

There is no deadline here. Taking the time is the right call, and it costs
nothing to publish the method first: the method paper is what makes the
collaboration in Route A worth someone's while.

---

## The two unsearched lines, searched — 2026-12-25

Both were listed in this project's own record as never examined. Both have now
been searched. One produced a real candidate that is **not yet usable**, and one
produced no cohort but a piece of **literature support that had been missed**.

### Line 1: *Candida dubliniensis* — a candidate cohort exists, embargoed

**bioRxiv 2025.10.23.684142**, "High genomic and phenotypic diversity among
*Candida dubliniensis*...": 33 oral isolates from 12 people living with HIV in
Argentina, Illumina NovaSeq 150 bp paired-end, phenotyped on Sensititre
YeastOne Y010.

This is the first cohort found anywhere that plausibly satisfies all four
conditions at once:

| condition | status |
|---|---|
| 1. sampled without reference to resistance phenotype | **plausible** — oral carriage isolates, but the selection criterion is **not reported**; 33 of 36 viable isolates were "selected for genomic analysis" with no stated basis |
| 2. per-isolate MIC | **yes** — Table 1 is captioned "MIC values for **each isolation** and antifungal", covering four azoles, three echinocandins, 5-FC and amphotericin B |
| 3. phenotype tail | **yes** — **16 of 33** at or above the fluconazole ECV, with voriconazole co-occurring in 11 |
| 4. heterozygosity retained | **yes, genome-wide** — mean **9,124** heterozygous SNPs per isolate, range **918–13,361** |

That combination — azole-exposed population, real MIC spread, retained
heterozygosity, per-isolate values — is the one the archive sweep concluded did
not exist in *C. albicans*. It exists here because the sampling is oral carriage
in a high-exposure group rather than a resistance series.

**Why it cannot be used today.** The reads are not public. The preprint reports
deposit under **PRJNA1347061**; ENA returns **zero runs** for it and NCBI
returns *"No items found"*, with the accession itself not recognised. That is
the normal state for a preprint whose data is released on acceptance. Until it
is released there is nothing to download.

**Three further cautions, none fatal but all real.** It is a preprint and not
peer reviewed. It is a different species, so FungAMR coverage and the library's
*C. albicans* calling presets would both need checking rather than assuming.
And 33 isolates from 12 patients is heavy clustering — the effective sample size
is nearer the patient count, which matters for any test with a floor of five.

**Also recorded against interest:** the only *ERG11* variant the readable text
reports, F126L, is described as **homozygous** in Cd-8, Cd-9 and Cd-10. If the
resistance loci turn out homozygous here too, this cohort fails condition 4 at
the locus that matters in exactly the way Gong did, despite passing it
genome-wide. The genome-wide heterozygosity figure does not settle the
locus-level question, and should not be read as if it did.

**Verdict: watch, do not plan around.** Concretely: re-check PRJNA1347061
periodically, and read Table 3 and Supplementary ST5 for per-variant zygosity
when the full text is reachable. This is the first live lead in the cohort
search, and it is a lead rather than a cohort.

### Line 2: allele-specific expression — no cohort, but missed support

No study was found that applies allele-specific expression or allelic imbalance
to heterozygous *ERG11* in *C. albicans*. As a route to a cohort, this line is
empty.

**But the search surfaced direct experimental evidence for the buffering thesis
that this project had not cited.** In the Darlington strain work (*AAC*
44(11):2985–2990, 2000), replacing **one** copy of *ERG11* in a susceptible
strain with the resistant allele produced expression of the integrated copy and
only a **modest** increase in azole resistance — while strains **homozygous**
for substitutions showed decreased susceptibility beyond what any single
substitution conferred.

That is the buffering prediction, tested by allele swap, two decades ago, and
not framed as a zygosity result. It does not supply a cohort and it is not a
registered endpoint, so it changes no verdict here. What it does is strengthen
the Introduction's premise with experimental rather than observational support:
the claim that a surviving wild-type copy matters is not only plausible from
first principles, it has been demonstrated at a single locus by construction.

**Verdict: no cohort; one citation worth adding to the Introduction.**

### What these two searches change

Nothing about the current submission. The recommendation above stands: publish
the method now. What they change is the standing of the discovery paper, which
moves from "needs material that does not exist" to "needs material that exists
and is not yet released, in a related species, with a locus-level question still
open". That is a better position than this document described an hour ago, and
it is still not a paper.

---

## One more sweep, 2026-12-25: nothing new, and the earlier rejection was right

Run because the *C. dubliniensis* lead raised a fair question: if oral carriage
in an azole-exposed group is the sampling design that escapes the
anticorrelation, had the earlier sweep missed such cohorts by searching only
*C. albicans*?

### Fresh archive counts, all diploid Candida

| species | ENA studies | WGS runs |
|---|---:|---:|
| *C. albicans* | 507 | 4,729 |
| *C. tropicalis* | 69 | 1,724 |
| *C. dubliniensis* | 10 | **83** |
| *C. parapsilosis* | 3 | 0 |

*C. dubliniensis* at 83 WGS runs is small enough to enumerate exhaustively, so
it was: **all 17 studies holding those runs were listed and titled.** Most are
single-isolate deposits, reference genomes, or bloodstream/skin surveys with no
susceptibility data. Only one had the shape worth chasing.

### PRJNA926612 re-examined, and it fails

This cohort was rejected in the earlier sweep on the *C. albicans* arm being
100% susceptible. It turns out also to hold **34 *C. dubliniensis* runs**, so
the rejection was re-tested rather than assumed to transfer. It does transfer,
and the cohort fails on two of the four conditions.

Its companion paper is Alkhars *et al.*, *J Fungi* 2023, 9(5):580, oral
*Candida* from 41 mother–infant dyads, prenatal to 24 months.

- **Composition: 126 isolates — 114 *C. albicans*, 6 *C. parapsilosis*, only
  4 *C. dubliniensis*, 2 *C. lusitaniae*.** The 34 dubliniensis *runs* in the
  BioProject do not correspond to 34 dubliniensis *isolates* in the analysis.
  Four isolates cannot clear a floor of five on their own.
- **Fails condition 3, no phenotype tail.** *C. albicans* fluconazole MICs span
  0.25–1 µg/mL with **zero resistant and zero SDD** isolates under CLSI; the
  four *C. dubliniensis* isolates are all at 0.5. The paper's own discussion
  states none of the tested isolates were fluconazole resistant. The authors do
  define an ECV-based wild-type / non-wild-type split at >0.5 µg/mL, which
  separates a sizeable group, but a split inside the susceptible range is not
  the MIC variance the design needs.
- **Fails condition 2, no per-isolate MIC.** No per-isolate table was found in
  the text or in the named supplementary files; MICs appear as distributions
  and as triplicate-averaged figures. The data availability statement directs
  readers to contact the corresponding authors.
- No isolate-to-run accession mapping was found either, so even with MICs in
  hand the genotypes could not be matched to them without asking the authors.

### What this sweep establishes

**The earlier conclusion survives a second, wider test.** It was not an artefact
of searching one species: across 6,536 WGS runs in four diploid Candida species,
the combination of per-isolate MIC, a genuine phenotype tail, and retained
heterozygosity at a resistance locus does not occur in released public data.

The only candidate that plausibly has all three remains the embargoed
*C. dubliniensis* preprint cohort above, and its locus-level zygosity is still
unknown.

This closes the public-archive line. Further searching of released data is not
a good use of time, and this document is the record so that it is not started
again from scratch.

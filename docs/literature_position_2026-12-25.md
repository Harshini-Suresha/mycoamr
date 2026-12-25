# Where this project sits in the literature, checked 2026-12-25

A deliberate check of whether the work here is already done elsewhere, run
because the alternative is finding out from a reviewer.

## 1. ESM on fungal AMR variants: no prior work found

Searches for protein-language-model scoring of antifungal resistance variants
returned nothing that does it. The nearest work does something else:

- **MolDiffusion** uses ESM-2 650M to represent fungal targets, but to *design
  inhibitors*, not to score resistance variants.
- **AntiFP2** fine-tunes ESM-2 to classify whether a protein is antifungal --
  a protein-level label, not a variant effect.
- **AMRscope** does use ESM-2 embeddings for resistance from single mutations,
  but its models are trained on *M. tuberculosis*. Bacterial, haploid.
- **ResFungi** is an HMM profile database of resistance genes, not a model.

So v1.31 -- ESM-2 masked-marginal LLRs against the continuous DMS selection
coefficient for *C. albicans* ERG11 -- has no located precedent. That is a
claim about a literature search, not a proof of priority.

## 2. The closest competitor, and what it does not do

**Harrison M-C, Rinker DC, LaBella AL, Opulente DA, Wolters JF, Zhou X, Shen
X-X, Groenewald M, Hittinger CT, Rokas A. "Machine learning identifies novel
signatures of antifungal drug resistance in Saccharomycotina yeasts." PLoS
Genetics 22(3): e1012091, published 17 March 2026.**
DOI 10.1371/journal.pgen.1012091.

This is the nearest published work: it runs an in-silico DMS of Erg11 and
checks it against the same Bédard et al. experimental scan that supplies
FungAMR's strength-3 rows. It differs from v1.31 on every axis that matters:

| | Harrison 2026 | v1.31 here |
|---|---|---|
| model | Rosetta `cartesian_ddg` + XGBoost on alignment columns | ESM-2 650M masked-marginal LLR |
| target | **binary** fluconazole resistance, MIC >= 8 | **continuous** selection coefficient |
| position as confounder | **not treated at all** | per-position means removed |
| baselines | **none reported** | leave-one-out identity, shuffled, position |
| azoles in the DMS analysis | fluconazole only | six, with a 4-of-6 rule |

Their headline is 75.2% balanced accuracy, and they say plainly that "none of
our models is highly accurate."

**The gap that matters is their position handling.** Their central Erg11 claim
is that the top predictive sites do not overlap the 36 clinically implicated
sites -- a **site-level** claim, compared pooled across sites with a
Mann-Whitney test. Without a within-position analysis that cannot be separated
from a within-site substitution effect. v1.30 and v1.31 here exist precisely
because position turned out to carry nearly all of the binarised signal
(0.9415), which is the confound their design leaves open.

This is not a criticism of a careful paper that states its own limits. It is
the specific reason the work here is not redundant with it.

## 3. Ploidy-aware annotation: no established competitor

No widely adopted tool for zygosity-aware antifungal resistance annotation was
found. GATK handles ploidy but must be told it, and only haploid or diploid.
SnpEff annotates consequence without zygosity awareness. Several studies
classify heterozygous calls by an allele-balance band, typically 25-75%,
which is the hard-threshold practice this library's posterior replaces.

A 2026 **Frontiers in Fungal Biology** review of antifungal resistance in
moulds states independently that standard WGS resistance workflows rely on
fixed-ploidy assumptions during calling. That is this project's thesis stated
by someone else, which is better corroboration than anything self-reported.

## 4. The buffering mechanism itself is already accepted

This matters for how v1.24 should be framed, and it is **not** in this
project's favour as a novelty claim:

- **Popp et al., mBio 2019** -- fluconazole-selected strains lose the wild-type
  allele under continued pressure and become more resistant.
- Serial isolates from oropharyngeal candidiasis show a shift from
  heterozygosity to homozygosity for a mutant *ERG11* tracking a continuous
  fall in susceptibility.
- Fluconazole itself promotes LOH in strains heterozygous for resistance
  mutations in *TAC1*, *ERG11*, *MRR1* and *UPC2*.
- A 2024 *Nature Microbiology* study tracks copy number and LOH during
  antifungal adaptation with single-cell reporters; a 2024 *PLoS Pathogens*
  study describes stepwise resistance by copy-number gain followed by LOH.

**So the mechanism is established, qualitatively, and has been for years.**
What is not established is a quantitative, probabilistic treatment of it, or
whether P(no wild-type copy) predicts MIC *beyond a hard genotype call*. That
second question is exactly v1.24.

The honest framing for any write-up: the biology is not the novelty. The
novelty is the estimator, the tool, and -- if v1.24 runs positive -- the
demonstration that the distinction carries information a binary call discards.

## 5. What this says about the idle GPU

Nothing found here is a better GPU question than the ones already answered.
No second gene in FungAMR can replicate v1.31 on v1.31's own terms: *Fks1* in
*S. cerevisiae* has 17 usable positions against a floor of 30, and *Dhfr* in
*P. jirovecii* has one drug against a four-drug rule, and that drug is
methotrexate, a research probe rather than a clinical antifungal.

The GPU stays idle. That is the correct outcome of this search, not a failure
of it.

## 6. The full sweep, after being asked whether the first one was thorough

It was not. The first pass checked FungAMR's strength-3 rows and the
literature, and never queried the deep-mutational-scanning databases. Redone:

**Every FungAMR confidence tier, not just 3.** Only three gene/species pairs
carry a parseable continuous measurement at any tier, and all of them sit at
+/-3: *Erg11* in *C. albicans* (3,819 substitutions, 6 azoles), *Fks1* in
*S. cerevisiae* (272, 3 echinocandins, **17 positions**), *Dhfr* in
*P. jirovecii* (354, **1 drug**, methotrexate). The other tiers hold
categorical MIC breakpoints, not quantitative measurements.

**MaveDB, queried against its API rather than inferred.** `Erg11`, `CYP51`,
`FKS1`, `fluconazole` and `antifungal` each return **zero** score sets. The
`azole` hits are false positives: 3-AT is 3-amino-triazole, a
histidine-pathway inhibitor, and the alpha-synuclein set is yeast toxicity, not
antifungal resistance. **No fungal AMR deep mutational scan is deposited.**

So the Bédard *ERG11* scan carried by FungAMR is, as far as this search
reaches, the only substantial fungal AMR DMS dataset in existence -- and it is
already used here, three times.

**The option dismissed without justification last time: a larger ESM.** ESM-2
exists at 3B and 15B. At fp16 the 3B fits a T4's 15.6 GB and the 15B does not
without sharding, so 3B is technically runnable. It is a legitimate experiment
and it is stated here so the choice is visible rather than silent. It is not
being run because v1.31 measured within-position rho at 0.38 against
identity-alone at 0.31, a gap of 0.07, and scaling 650M to 3B typically moves
DMS Spearman by a few hundredths. The likely outcome is 0.40 for the same
claim: a model-comparison result, not a result about this project, and the
clearest possible case of chasing a number.

**What the GPU is actually waiting for.** v1.31's positive licensed reopening
the composite at the **position** level, where the signal demonstrably lives.
That needs position-level severity -- already in hand, from the v1.28 LLRs --
multiplied by zygosity, which is the CHIF-NET cohort still being called. So
there is a real question queued behind the GPU, and it needs no GPU at all.

---

## 7. Patents, and the zygosity-aware models that appeared in 2026

Added the same day, after the sections above. Two questions this time: is there
patent cover over any of this, and is anyone else now treating zygosity as a
first-class object.

### 7.1 Patents: I could not search them, and that is the finding

This has to be stated plainly rather than dressed up as a negative result.

| attempt | outcome |
|---|---|
| keyword search, zygosity + AMR + diploid | returned papers and this repository, no patents |
| keyword search, fungal AMR diagnostics + claims | returned papers only |
| keyword search, ERG11/cyp51A + sequencing + claim | returned papers only |
| `patents.google.com/?q=...`, four queries | HTTP 200, **14-byte JavaScript shell**, no results in the HTML |
| `patents.google.com/xhr/query` JSON endpoint | returned 352 results, all off-target: cotton transgenic events, soybean rust, seed samplers |
| `ppubs.uspto.gov` | HTTP 404 |
| `patft.uspto.gov` | DNS failure |

Google Patents renders results client-side, so an empty page from it is **not**
evidence of an empty field. The one endpoint that answered ignored most of the
query terms. Espacenet, WIPO Patentscope and Lens.org were not tried.

**So: no freedom-to-operate conclusion can be drawn from this repository's
searches, in either direction.** The nearest readable hit was US11643685B2
(Personalis, 2023), "Methods and systems for genetic analysis", whose claim 14
covers a biomedical report identifying the zygosity of a variant -- human
genomics, but the closest subject matter seen. Anyone needing an actual FTO
answer needs a patent attorney or a paid database. Recording the gap rather
than a false all-clear.

### 7.2 ZygosityPredictor: the same question, asked in oncology

Found via the sweep and worth a citation, because it is the strongest evidence
that this project's question is a real one -- somebody else asks it, in a
different field.

Rheinnecker M, Ruebsam M, Huebschmann D, Froehlich M, Hutter B.
*ZygosityPredictor: Package for prediction of zygosity for variants/genes in NGS
data.* Bioconductor, v1.14.0, DKFZ Heidelberg. doi:10.18129/B9.bioc.ZygosityPredictor

It predicts "how many copies of a gene are affected by small variants" and
states "if and how many wild-type copies of the gene are left". It phases
variant pairs within a gene, consumes LOH segments, and reports a gene status of
`all_copies_affected`, `wt_copies_left` or `undefined`.

That is recognisably the same question. The differences are what matter:

| | ZygosityPredictor | mycoamr |
|---|---|---|
| domain | **human cancer** (TP53, BRCA1; hg38/hg19) | fungal pathogens |
| resistance | **not mentioned at all** | the entire purpose |
| inference | **threshold**: `wt_copies_left` if > 0.5 copies remain; chi-squared tests for phase | **posterior** over genotypes from read counts |
| needs | **tumour purity** (compulsory), **sCNA segments from an external CNV caller** (compulsory), sex (compulsory) | read counts |
| assumes | a **fully clonal tumour**; subclonal results flagged unreliable | no such requirement |

Its "no wild-type copy" means *all tumour copies affected*, computed from
tumour purity and tumour total copy number. It would not transfer to a fungal
genome without substantial rework, and it carries no pathogen or resistance
content whatsoever. biocViews lists BiomedicalInformatics and SomaticMutation;
nothing microbial.

**Why this strengthens rather than weakens the position.** The sharpest framing
available to this project is now a three-way one:

- Oncology **asks** "is any wild-type copy left", and answers it with a
  threshold on an estimated copy number.
- Human genomics has begun **representing** zygosity in learned models (7.3).
- Fungal AMR, where the answer decides which drug a patient receives, **does not
  ask it at all**.

mycoamr is the probabilistic form of a question one field asks with thresholds,
in a field that does not ask it. That is a more defensible novelty claim than
"nobody has done this", and it comes with a citation.

### 7.3 Zygosity-aware sequence models, 2025-2026

Two preprints appeared while this project was being built, both human, both
converging on the same premise this library was built on.

**DNT: Diploid Genomic Foundation Model.** bioRxiv 2026.09.05.749576. A diploid
vocabulary where each position is a single token encoding homozygous and
heterozygous state, phase and indels; continually pretrained from Nucleotide
Transformer v3 on phased 1000 Genomes. Reported AUROC 0.649 against 0.506 for a
vocabulary-adapted control, with models ignoring relative phase at chance --
that figure is secondhand, from an alphaXiv listing, and is not verified here.
The authors are explicit that this establishes a way to expose diploid genotype
to a language model, **not** a general gain in variant prediction, and say
validation in accurately phased clinical cohorts is still needed.

**Zygosity-Aware DNA Language Modeling Improves Ancestry and Gene Expression
Prediction.** bioRxiv 2025.11.19.689326, submitted to RECOMB 2026. Zygosity-aware
representations beat a reference-only model on ancestry and expression.

Neither touches antimicrobial resistance, and neither is fungal. Their premise
-- that collapsing a diploid genotype to one sequence throws away information
that matters -- is this project's premise, now independently argued in human
genomics by two groups. That is corroboration, not competition.

### 7.4 What this changes about what to build next

Nothing about the pre-registrations, which stand as written. What it changes is
the *argument* around the composite already queued behind the CHIF-NET cohort:

The composite multiplies position-level severity (from the v1.28 ESM LLRs) by
zygosity (from the cohort posterior). Before this sweep that was a reasonable
next question. After it, it is the only place where the three threads above
meet: oncology's wild-type-copy question, human genomics' learned zygosity
representations, and a pathogen domain where the answer is clinically
actionable. Nobody is at that intersection, and reaching it needs no GPU --
only the last six isolates.

The honest caveat stays attached: v1.31 established that ESM carries real
within-position signal on ERG11 selection coefficients. It did **not**
establish that multiplying that signal by zygosity predicts anything, and that
remains an open, pre-registrable question rather than a result.

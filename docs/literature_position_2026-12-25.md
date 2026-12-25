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

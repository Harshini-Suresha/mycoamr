# Gong et al. 2023 — the CHIF-NET *C. albicans* cohort

Source: Gong J, Chen X-F, Fan X, Xu J, Zhang H, Li R-Y, Chen SC-A, Kong F,
Zhang S, et al. "Emergence of Antifungal Resistant Subclades in the Global
Predominant Phylogenetic Population of *Candida albicans*."
*Microbiology Spectrum* 11(1):e03807-22, 26 January 2023.
doi [10.1128/spectrum.03807-22](https://doi.org/10.1128/spectrum.03807-22),
PMC9927326. CC BY 4.0.

`gong2023_cohort.tsv` and `gong2023_manifest.tsv` are extracted from the
article's Supplementary Table S1 (`spectrum.03807-22-s0002.xlsx`, sheet
"Table S01"), downloaded from PMC on 24 December 2026.

## What it contains

| | |
|---|---|
| isolates | **370** *C. albicans*, CHIF-NET surveillance, 33 Chinese cities, 2010–2016 |
| MICs | CLSI broth microdilution, **nine agents**; fluconazole numeric for **370/370** |
| FLC range | **0.12 – 256 µg/mL**, eleven two-fold dilutions |
| non-susceptible | 50 (32 R, 18 SDD) |
| reads | `PRJNA689765`, **370 runs, 370/370 joined by sample alias**, one run per strain |
| platform | Illumina, paired, median 2.25 Gb ≈ **157× coverage** |
| genotypes | *ERG11*, *ERG3*, *ERG2*, *TAC1* (azole); *GSC1*, *GSL1/2*; *FUR1*, *FCA1*; *ERG2/5/6* |
| **zygosity** | **not reported** |

The join is exact: every strain id in Table S1 appears once as an ENA
`sample_alias`, and every alias appears in Table S1. No strain lacks a run;
no strain has two.

## Why it is interesting

Grouping the 370 on their **complete reported azole genotype** (identical
alleles at all four of *ERG11*, *ERG3*, *ERG2*, *TAC1*) gives 151 distinct
classes, 20 of them with n ≥ 4. Within those classes the published mutation
table cannot distinguish one isolate from another, yet fluconazole MIC
varies widely:

- **12 of 20** classes span ≥ 3 two-fold dilutions
- **9 of 20** span ≥ 5
- largest span **10** dilutions (0.25 → 256 µg/mL)
- **155 isolates** sit in classes spanning ≥ 3

The cleanest single class is **16 isolates with *ERG11* Y132H + T123I and
wild-type *ERG3*, *ERG2* and *TAC1***. Thirteen sit at 2–4 µg/mL; F0374 and
F0376 sit at 256 and 64. Same reported genotype, six to seven dilutions apart.

Allele dosage at Y132H is one candidate explanation, and it is the one this
project measures. It is **not the only one**, and the honest reading is that
this is a well-powered setting in which to *test* the question, not evidence
about its answer.

## What could sink it — read this before running anything

1. **Gong did not genotype the efflux regulators.** *MRR1*, *UPC2*, *CDR1*,
   *CDR2* and *MDR1* appear nowhere in Table S1. Overexpression of *CDR1/2*
   and *MDR1* is the single most-cited driver of azole resistance in
   *C. albicans*, so the residual within-genotype variance has a large,
   well-established candidate explanation that is simply unmeasured here.
   Any zygosity effect must be fitted alongside it, not instead of it.
2. **Aneuploidy.** Chr5 trisomy and the i(5L) isochromosome are established
   azole-resistance mechanisms in this species and are not in the table.
3. **Clonality.** F0374 and F0376 are both from Wuhan and may be related, in
   which case the pair is one event, not two.
4. **Zygosity is still unmeasured.** It would have to be called from the
   reads for all 370 — the largest compute this project has attempted — and
   the result may be that the resistance calls are overwhelmingly homozygous,
   which is what closed every earlier cohort.

Points 1 and 2 are callable from the same reads, which is what makes the
test worth running: the competing explanations can be measured rather than
assumed. But a prediction that fails is a real possibility and must be
registered as such **before** any calling is done.

## Confound check, 24 December 2026 — run before any registration

The four objections listed above were checked against the remaining ten
supplementary sheets before anything was registered. Three of the four can
be addressed from Gong's own data, and the result favours the hypothesis
more than expected.

### 1. Efflux — measured by Gong, and absent in the isolates that matter

**Table S7** reports ΔΔCT expression fold-changes (SC5314 reference, *ACT1*
internal control) for *ERG11*, *CDR1*, *CDR2*, *MDR1*, *FLU1* and *CYTb*
across 33 selected Clade 1 / Cluster E strains. Extracted to
`gong2023_expression.tsv`.

Across those 33, log2(fluconazole MIC) correlates with *CDR1* at r = +0.50
and *CDR2* at r = +0.48, and with ***ERG11* expression at r = +0.013** —
that is, not at all. Azole-pump overexpression tracks MIC; target
overexpression does not.

Of the **10 strains at MIC ≥ 32 µg/mL**, seven carry *CDR2* upregulation of
10- to 412-fold. **Three do not:**

| strain | FLC MIC | *CDR2* | *CDR1* | *MDR1* | *ERG11* expr | *TAC1* | city |
|---|---|---|---|---|---|---|---|
| F0374 | **256** | 2.82 | 2.73 | 2.78 | 2.26 | WT | Wuhan |
| F0376 | **64** | 2.16 | 1.89 | 2.79 | 3.42 | WT | Wuhan |
| F0129 | **32** | 2.04 | 1.42 | 2.15 | 3.48 | WT | Nanjing |

The 15 fully susceptible strains in the same table have median *CDR2* 2.13
(range 0.99–4.98), *CDR1* 1.67, *MDR1* 2.06. **All three isolates sit inside
the susceptible range on every pump measured**, while carrying *ERG11*
Y132H + T123I and wild-type *TAC1* — and sitting three to seven dilutions
above their genotype-matched peers.

So the leading competing explanation was measured by the original authors,
in exactly the isolates in question, and it is not there.

**The honest limit on this.** Only 2 of the 16 Y132H + T123I isolates were
assayed, and both are high-MIC (F0374, F0376). The 14 at 2–4 µg/mL were not.
So efflux is ruled out as *the mechanism of resistance in these isolates*,
but no genotype-matched differential can be computed from Gong's data — the
comparison is against susceptible non-carriers, not against low-MIC carriers
of the same allele. F0129 carries an additional K143R and so belongs to a
neighbouring class, not the 16.

### 2. LOH — Gong's analysis does not reach *ERG11*

**Table S4** lists 548 genes in regions of clade-unique loss of
heterozygosity: 304 genes on **chromosomes 2 and 3** for Clade 1-R, and 244
on **chromosome R** for Clade 1-R-α. *ERG11* is on **chromosome 5** and
appears nowhere in the table; the only *ERG* genes listed are *ERG25*,
*ERG27* and *ERG4*. Their LOH work characterised clade-defining tracts, not
zygosity at the resistance locus. **Zygosity at *ERG11* Y132H is genuinely
unexamined in this cohort**, which is the gap this project is built to fill.

### 3. Clonality — weakened, not eliminated

F0374 and F0376 are both from Wuhan and may be related. **F0129 is from
Nanjing**, so the pattern appears at two independent geographic origins.
Pairwise SNP distances are not in the supplement and would have to be
computed from the reads.

### 4. Aneuploidy — still unmeasured, but callable

Chromosome 5 trisomy and i(5L) are not reported anywhere in the supplement.
They are, however, callable from the same reads by coverage, so this
confound can be measured rather than assumed. Until it is, it remains the
strongest live alternative to allele dosage.

### Where this leaves the test

The prediction becomes specific and falsifiable: **if allele dosage drives
the residual, F0374, F0376 and F0129 should carry Y132H homozygously (or on
an amplified chromosome 5) while the 14 isolates at 2–4 µg/mL carry it
heterozygously.** Reads for all 16 are public at 135–148× —
`SRR13587617` (F0374), `SRR13587615` (F0376), `SRR13587756` (F0129).

That prediction can fail in at least three ways: the high-MIC isolates may
be heterozygous, the low-MIC isolates may be homozygous, or all 16 may share
one zygosity state and the residual may be chromosome-5 copy number. Each
must be a declared failure criterion before calling begins.

## Aneuploidy, checked 24 December 2026 — and what the check turned up instead

### The aneuploidy claim: made, but not inspectable

Gong address it in one sentence, quoted verbatim from the Results:

> "A read depth analysis did not identify any significant aneuploidy
> phenomena as contributing to azole-resistance."

So the authors did look. Three things keep this from closing the confound:

1. **No data supports it.** No table, figure or per-isolate value accompanies
   the sentence, so F0374, F0376 and F0129 cannot be checked individually.
2. **The only depth method described cannot detect it.** The Methods say, again
   verbatim: "The sequencing depth was calculated using SAMtools version 1.6.
   The parameter -aa was added to count the sequencing depth at the reference,
   and then **the average of all of the site depths in each sample was
   calculated**." A single genome-wide mean per sample cannot reveal a
   chromosome-level gain by construction; detecting chromosome 5 trisomy needs
   per-chromosome or windowed depth, and no such analysis is described.
3. **It is a claim about association, not existence.** "did not identify any
   significant aneuploidy phenomena *as contributing to azole-resistance*"
   leaves open that aneuploidies were present but uncorrelated across the
   cohort — which says nothing about three specific isolates.

**Conclusion: aneuploidy stays a declared covariate to be measured from the
reads, not a confound dismissed on the authors' sentence.** It is the one
remaining alternative that has not been independently checked, and chromosome
5 copy number must be fitted alongside allele dosage in any analysis.

### The larger find: Gong computed zygosity for every site, then discarded it

Looking for the depth method turned up the LOH methods, quoted verbatim:

> "This matrix of SNPs after filtering ... included **741,793 sites across 551
> isolates**. To analyze the LOH patterns, the genetic state of each locus in
> each sample was coded to distinguish the loci that were homozygous for the
> haploid reference (−1), **heterozygous SNPs (0)**, and homozygous SNPs for
> the nonreference state (1). We divided the genome into consecutive 10 kb
> windows and calculated the number of heterozygous SNPs in each window
> (**with allele frequencies between 0.15 and 0.85**)."

Every one of 741,793 sites in all 551 isolates was classified as heterozygous
or homozygous. That classification was then aggregated into 10 kb windows for
a genome-wide LOH picture, and **Table S1 reports only the amino acid
substitution** — whether Y132H sits on one chromosome or both appears nowhere
in the paper or its supplement, for any isolate.

This is the second documented instance of the pattern this project was built
around, after Bergin et al. 2024, and much the larger of the two: 551
isolates, 741,793 sites, zygosity computed and then dropped at precisely the
loci where it carries clinical meaning.

Their heterozygous call is also a **fixed allele-frequency window of
0.15–0.85** applied uniformly — no depth weighting, no uncertainty, the same
cutoff at 20× as at 300×. At this cohort's median 157× that discards real
information, which is the specific thing a probabilistic treatment of zygosity
is for.

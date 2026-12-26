# Is there newer public data that could decide what the nulls could not?

**A screen for data availability only. No association was computed, no
isolate was called, and no result from these cohorts informs any claim in the
manuscript.** The point of running it before writing anything is that a search
across fourteen candidate cohorts, stopped when one gives a wanted answer, is
p-hacking with extra steps. What is recorded here is what exists.

## Why it was run

Six registered endpoints returned nulls, and the manuscript locates the cause
upstream of the model: no public cohort combines retained heterozygosity with
phenotype variance, because the sampling that generates public fungal genomes
selects against their co-occurrence. That is a claim about the **archive**,
not about biology, and archives change. If a cohort exists that combines the
two, the question becomes answerable by a new registered test rather than by
reinterpreting an old one.

## Method

NCBI SRA, *Candida albicans*[Organism] AND (fluconazole OR azole), restricted
to records released in the 365 days to 2026-12-26. That returned **210 runs
across 14 BioProjects**. Each project was then checked for library strategy,
organism and whether a minimum inhibitory concentration appears anywhere in
SRA or BioSample metadata.

## What is there

| BioProject | runs | strategy | what it is |
|---|---:|---|---|
| PRJNA1394484 | 153 | WGS | Fluconazole-**evolved** *C. albicans* lineages and unexposed parents, mixed with rapamycin-evolved *S. cerevisiae* |
| PRJNA1491355 | 39 | 15 WGS, 24 RNA-Seq | Catheterised urinary tract, MRR1-mediated efflux and fluconazole resistance |
| PRJNA1518938 | 360 | OTHER | Functional genomic fitness screen |
| PRJNA1574023 | 22 | MNase-Seq, RNA-Seq | Chd1 chromatin remodeller and azole tolerance |
| PRJNA1299409 | 23 | WGS | CAP1 laboratory mutants |
| PRJNA1165997 | 20 | RNA-Seq, WGS | Mnl1 and azole tolerance |
| 8 further projects | 1--12 each | RNA-Seq | Deletion mutants, biofilms, nanoparticle treatments |

## What this screen establishes

**No MIC is recorded in the metadata of any of them.** A representative
BioSample from the most clinically relevant project, SAMN61481528 in
PRJNA1491355, carries strain, isolation source, collection date, geographic
location, sample type and mating type, and no susceptibility field. Where
MICs exist they are in the publications, not in the archive, so the
manuscript's claim about public metadata survives this screen unchanged.

**Two projects are worth a closer look, and neither is a clinical cohort.**

PRJNA1491355 has 15 *C. albicans* WGS runs from catheterised-urinary-tract
isolates and concerns MRR1, a gene this work already reports. Fifteen isolates
is below the size at which the registered MIC endpoints were powered, and the
phenotype would have to be read from the paper.

PRJNA1394484 is the more interesting design and the further from the clinic.
Fluconazole-evolved lineages with their unexposed parents is a setting where
heterozygosity and phenotype *can* co-vary, because selection is applied to a
known starting genotype rather than sampled after the fact --- which is the
exact confound the manuscript identifies in clinical archives. It is 153 runs,
but mixed with an *S. cerevisiae* arm, and ENA returns no tax_id per run, so
the *C. albicans* subset must be separated before anything can be said about
its size. **A positive result there would support the mechanism and would not
support a clinical claim**, and any write-up would have to say so.

## What would have to happen next, in this order

1. Separate the *C. albicans* runs in PRJNA1394484 and count them.
2. Read the two publications for MIC values, since the archive does not hold
   them.
3. Register the inclusion criteria, the primary test and the thresholds in
   `ANALYSIS_PLAN.md` **before** any isolate is called.
4. Only then call and score.

Skipping step 3 would turn fourteen candidate cohorts and one reported result
into exactly the thing the pre-registrations in this project exist to prevent.

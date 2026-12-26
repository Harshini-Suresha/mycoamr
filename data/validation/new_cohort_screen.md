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

## Follow-up on the two candidates, 2026-12-26

Both were traced to their publications and read. **Still availability only:
no isolate was called and no association computed.**

### PRJNA1394484 — *Cell* 2026, prion-based mutators (PMC13293528)

The species split is **51 *C. albicans* runs and 102 *S. cerevisiae***,
resolved from NCBI per-run organism because ENA returns no tax_id here.

The 51 are fluconazole-evolved lineages of **SN95**, a laboratory derivative
of SC5314, wild-type and `hsp104` null, with their unexposed parents.
Variants were called with MuTect2 against SC5314 A21; Table S6 summarises the
sequencing and Figure 7E reports CNV gain events.

**There is no per-lineage MIC.** Of 71 MIC mentions in the paper, **none**
sits in a *C. albicans* context: the fluconazole readout for that arm is
adaptation and CNV size distribution, not a titre per lineage. Every
heterozygosity passage concerns engineered *S. cerevisiae* diploids, not
*C. albicans* zygosity at resistance loci.

What it could support is narrower than the registered endpoints and still
real: the lineages descend from a **known heterozygous parent**, so
P(no wild-type copy) at resistance loci can be contrasted against a measured
baseline rather than inferred from a cross-sectional archive. That is a
mechanistic question. It is a laboratory strain under laboratory selection,
so **a positive result would not support a clinical claim**, and the absence
of MIC means it cannot test the prediction the registered nulls were about.

### PRJNA1491355 — *mBio* 2026, catheterised urinary tract (PMC13712843)

15 *C. albicans* WGS runs. MICs exist and are **environment-dependent**, which
is the problem. By standard CLSI in RPMI the majority are susceptible and
three are resistant; in pooled human urine **all** were resistant at up to
128 ug/mL. The medium that gives a spread gives a badly unbalanced one, and
the medium closest to the infection site gives no variance at all. Values are
in bar charts (Fig. 6B–D), not a per-isolate table.

It is nonetheless the closest in subject matter: it concerns *MRR1* and
*TAC1*, both of which this work already reports.

### Conclusion of the screen

Neither cohort can decide what the registered nulls could not. The
manuscript's claim stands as written: no public cohort combines retained
heterozygosity with phenotype variance. One of the two could support a
separate, narrower, mechanistic endpoint, which would have to be registered
before any of the 51 runs is called.

## Second sweep, 2026-12-26: the first sweep asked the wrong question

The first sweep searched **archive metadata** and concluded that no cohort
combines retained heterozygosity with phenotype variance. It then noted, as an
aside, that MICs live in the publications rather than the archive — and did not
go and search the publications. That was an unfinished search reported as a
conclusion, and the framing it produced ("there is no MIC data") was wrong.

### What searching the literature actually returned

Europe PMC, *C. albicans* with whole-genome sequencing and MIC and azole terms:
**299 papers**. Four were read in full. Several are genuinely on-target, which
the metadata sweep could never have shown.

### But the binding constraint is not missing MICs, and never was

This project already holds a cohort with per-isolate MICs beside deposited
reads: **CHIF-NET `PRJNA689765`, 370 runs**, fluconazole MIC 0.12–256 µg/mL
across eleven two-fold dilutions, joined 370/370 to the reads with no gaps.

v1.24 ran on it and returned NOT EVALUABLE. The reason is recorded in
`data/validation/gong_allele_dosage.md` and it is not about phenotype:

| allele fraction at the call used | isolates |
|---|---:|
| >= 0.98, clean homozygous alt | 42 |
| 0.85 – 0.98 | 2 |

**42 of 48 isolates had already lost the wild-type copy entirely.** Four
cleared P(no wild-type copy) < 0.95, against a registered floor of five.

So the missing ingredient is **heterozygous resistant isolates**, not MIC
values. By the time a resistant isolate is cultured from a patient, loss of
heterozygosity at the resistance locus has usually run to completion. The
buffered state this work measures is a transient intermediate, and clinical
collections under-sample it **by construction**, because they sample after
selection rather than during it. That is a biological claim about when
isolates are collected, and it is testable, which "no data exists" was not.

### What would actually supply the combination

1. **Experimental evolution with per-lineage MIC** — catches lineages while
   LOH is still incomplete. v1.37's cohort is exactly this design and has no
   MIC, which is why v1.37 cannot test the clinical prediction.
2. **Serial isolates through therapy** — catches the transition in one host.
   This project's serial (Ford) cohort is that design, at its own small n.

### Two cohorts that would move this, both embargoed today

| accession | what it is | status 2026-12-26 |
|---|---|---|
| `PRJNA1452242` | CHIF-NET 2022–23, **604** *C. tropicalis*, 42.3% fluconazole-resistant, LOH analysed in 10 kb windows | **0 runs** in ENA, SRA and BioSample |
| `PRJNA1427196` | 6 fluconazole- and 6 caspofungin-resistant lab-evolved *C. albicans* | **0 runs**; and 12 isolates is too few regardless |

Also checked: **no *Candida* BioSample carries an antibiogram or AST attribute
at all** — four query forms, zero hits each. The archive has no structured
susceptibility field for this genus, so the literature is the only route to
MICs, which is what the first sweep should have said.

### Standing conclusion

The manuscript's claim survives, but it should be stated the precise way: not
that MIC data is unavailable, but that **resistant clinical isolates are
almost always already homozygous**, so the buffering quantity has almost no
variance among exactly the isolates that carry resistance mutations. Pooling
cohorts to reach the registered floor of five would be curating to a
threshold, and is not done.

`PRJNA1452242` is worth re-checking as it releases. 604 diploid isolates with
measured azole MICs is the single best candidate this project has found.

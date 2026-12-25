# Cover letter — PLOS Computational Biology, Research Article

**Manuscript:** Ploidy-aware probabilistic annotation reveals a surviving
wild-type copy at fungal antimicrobial-resistance variants

> DRAFTING NOTE, to be deleted before submission. Addressee, author list and
> affiliations are placeholders and must be completed by the corresponding
> author. Every figure quoted below is drawn from a committed artifact in the
> repository, and nothing is claimed here that the manuscript does not support.

Dear Editors,

We submit the above for consideration as a Research Article. PLOS
Computational Biology asks two questions of a cover letter, and we answer both
directly.

## Why this manuscript is suitable for PLOS Computational Biology

The paper introduces a computational method and applies it, which is the
journal's own description of a research article: novel scientific advances
"through the introduction of novel methods, software, or tools, or through the
application of computational methods to provide profound new biological
insights."

*Candida albicans* is an obligately heterozygous diploid, so a resistance allele
on one homologue is buffered by the wild-type copy on the other. That
distinction changes the clinical reading of a variant, and current tooling does
not express it.

**We did not assume that gap; we measured it.** In the VCF snippy actually
reports (`snps.vcf`) it emits **0 heterozygous genotypes across 27,355 calls**,
while the unfiltered freebayes stage of the same run (`snps.raw.vcf`) holds
**135,987 heterozygous calls out of 169,048 (80.4%)**. The heterozygosity is
detected at the caller and removed by the pipeline's filtering policy before any
user sees it. That is a stronger claim than an inability to represent zygosity:
the information exists inside the pipeline and is discarded. TheiaEuk wraps the
same caller and inherits the behaviour.

We note that this figure corrects an earlier internal measurement of our own. A
first pass pooled genotype counts across every VCF snippy writes, which
double-counted homozygotes appearing in three files and imported pre-filter
heterozygotes into a figure meant to describe reported output; it reported
135,987 of 251,712 and reached the opposite conclusion. The corrected
per-file reading above is the stronger one and is the only figure that has ever
appeared in the manuscript. Both the original artifact and the re-aggregation
are retained in the repository.

What we supply is not another variant caller but a representation: calibrated
posteriors over genotype, phase and loss of heterozygosity, joined into the
per-variant probability that no wild-type copy remains (expected calibration
error 0.006). On synthetic truth of known genotype, presence-only
representations score at chance (~0.50) on whether any wild-type copy remains,
hard thresholds miss 9–17% of homozygous-alternate sites at depth ≥ 30, and the
posterior scores 0.98–1.00.

## Why this will inspire the field and drive research forward

**1. The question is recognised as important in another field, and answered
there with a threshold.** We state this against our own interest, because the
obvious novelty claim — that nobody asks this — is false outside fungal
genomics. ZygosityPredictor (Bioconductor v1.14.0) predicts whether any
wild-type copy of a gene remains in human tumours. It decides by threshold
(> 0.5 copies remaining), requires tumour purity and copy-number segments from
an external caller, assumes a fully clonal tumour, and addresses antimicrobial
resistance nowhere. So the contribution is sharper than an absence: **the
wild-type-copy question is important enough that oncology asks it, is answered
there crudely, and is not posed at all in the field where the answer selects a
drug for a patient.**

**2. Two independent groups now argue the same premise in human genomics.** A
diploid genomic foundation model (bioRxiv 2026.09.05.749576) and a
zygosity-aware DNA language model (bioRxiv 2025.11.19.689326, RECOMB 2026) both
hold that collapsing a diploid genotype to one sequence discards information
that matters. Neither is fungal and neither concerns resistance. We read this as
convergent support for the premise rather than competition, and cite it as such.

**3. A protein language model measures substitution severity where the nearest
comparator cannot.** ESM-2 masked-marginal scores track continuous
deep-mutational-scanning selection coefficients for *ERG11* at within-position
Spearman +0.356 to +0.397, exceeding a leave-one-out residue-identity baseline
in six of six azoles where four were required in advance. The nearest published
comparator (Harrison *et al.*, *PLoS Genet* 22(3):e1012091, 2026) predicts a
binarised endpoint for one drug from structural features, reports no baseline,
and performs no within-position analysis, so its site-level claim cannot
separate a site effect from a within-site one.

**4. The paper reports a negative-space finding that only this instrument could
produce.** Five pre-registered tests of whether the quantity improves
fluconazole MIC prediction returned four nulls and one not-evaluable verdict. We
supply a mechanism rather than a complaint: retained heterozygosity and varying
resistance phenotype are **anticorrelated** across the public archive. A
48-isolate resistance cohort spans ten MIC dilutions with 36 of 48 isolates
carrying zero reference reads at the target; a 101-isolate unselected
bloodstream survey retains heterozygosity throughout and places 100 of 101
isolates at a single MIC. The reason is the sampling process: an isolate enters
a resistance study for being resistant, by which point loss of heterozygosity
has usually completed, and enters a surveillance study regardless of phenotype,
by which point it is almost always susceptible. **The buffered state this
instrument measures is the state public sequencing structurally under-samples.**
That is a result about what the field's data can and cannot answer, it is
actionable — it specifies what a sufficient cohort must satisfy — and it was
only measurable because the quantity became measurable.

## On the registered nulls, stated plainly

Every cohort endpoint was registered with its decision rule and failure modes
fixed before it ran, and all of them are reported. One returned NOT EVALUABLE
because its registered floor of five heterozygous calls was missed by one; we
did not move the floor, and the manuscript says so. Following PLOS
Computational Biology's own "Ten simple rules for good research practice", we
did not report absence from a p-value: a power analysis and an equivalence
analysis against a pre-specified bound of one two-fold dilution step are both
reported, and the equivalence analysis is **unfavourable** — 0 of 5 arms
support equivalence — so the paper claims only that no improvement was detected
and that these cohorts could not have detected one of reportable size.

We would rather submit a narrower claim that holds than a broader one that does
not.

## Availability

MIT-licensed; public repository with the submitted version at tag v1.0.0;
published on PyPI. The archived Zenodo version predates this analysis and is
cited for permanence only, with that disclaimed explicitly in the manuscript's
availability section rather than left for a reader to discover.

The manuscript is not under consideration elsewhere, and all authors have
approved submission.

Sincerely,

Harshini Suresha, on behalf of the authors

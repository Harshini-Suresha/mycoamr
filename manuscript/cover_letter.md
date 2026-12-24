# Cover letter — PLOS Computational Biology, Software article

**Manuscript:** mycoamr: a ploidy-aware probabilistic library for annotating
antimicrobial-resistance variants in fungi

> DRAFTING NOTE, to be deleted before submission. Addressee, author list,
> affiliations and the data-availability DOI line are placeholders marked
> `[...]` and must be completed by the corresponding author. Every factual
> claim below is drawn from a committed artifact in the repository; no figure
> in this letter is stated that the manuscript does not support.

Dear Editors,

We submit **mycoamr** for consideration as a Software article.

## What the software does, and why it is missing

Fungal antimicrobial-resistance reporting inherits its genotype conventions
from haploid bacterial practice. *Candida albicans* is an obligately
heterozygous diploid, so a resistance allele carried on one homologue is
buffered by the wild-type copy on the other — a distinction that changes the
clinical reading of a variant and that current pipelines do not express.

We did not assume this gap; we measured it. snippy reports **zero
heterozygous genotypes across 27,355 calls** — every record in its reported
VCF is `1/1` — while the same run's unfiltered output carries **135,987
heterozygous calls out of 169,048 (80.4%)**. The heterozygosity is therefore
detected by the caller and discarded by the pipeline's filtering policy before
a user sees it. That is a stronger statement than an inability to represent
zygosity: the information exists inside the pipeline and is thrown away.
TheiaEuk wraps the same caller and inherits the behaviour.

mycoamr supplies what is missing, which is not another variant caller but a
*representation*: it consumes an ordinary VCF and returns calibrated
posteriors over genotype, phase and loss of heterozygosity, with the
clinically meaningful quantity — the probability that no wild-type copy
remains — as its headline output.

## Why this is a Software article rather than a methods report

The library is released, versioned and installable: v1.0.0 on PyPI, an R
interface, an archived release with a concept DOI, and [...] tests in
continuous integration. Following the standard for a software contribution we
demonstrate that its posteriors are *calibrated* rather than merely produced,
through simulation-based calibration and an orthogonal-caller comparison on
real data.

## A result we think will interest your readers, and its limit

Read-backed phasing answers within a sequencing fragment and is silent beyond
it, which is why the compound-heterozygote question is usually unanswerable.
We fitted a block-switch model to Illumina-range data and then tested its
extrapolation directly using Oxford Nanopore reads, which span far enough to
check it.

The model fails in a specific and useful direction. Across **six isolates**
the observed trans fraction flattens at 0.089–0.110 by 32 heterozygous-site
steps, where the model predicts **0.416** — an over-prediction of 3.8–4.7×.
The agreement between isolates (spread 0.021) is roughly fifteen times tighter
than their distance to the prediction (0.306). The library's own default of
P(trans) = 0.5 for an unresolved pair is wrong in the same direction and by
more. We report the discrepancy rather than refitting the model to conceal it,
and the switch parameter is left at its published value.

We also report, in the same section, that a **seventh isolate does not
replicate this**. Its per-pair counts exclude the obvious artifactual
explanation — ambiguous and insufficient phase verdicts barely move, while
confident trans calls rise roughly sevenfold — so we read it as a genuinely
different phase architecture rather than a failed measurement. It is the one
isolate drawn from outside the BioProject the other six come from. We
therefore state the finding at the width the evidence supports: the plateau
replicates across six isolates from a single BioProject and did not hold in
the one isolate from outside it, and we name that as the principal open
question attached to the result rather than leaving a reader to find it.

We would rather submit a narrower claim that holds than a broader one that
does not.

## Suitability

The work is computational throughout; no new wet-laboratory data were
generated. All sequencing data are public and accessioned, every quantitative
claim in the manuscript is backed by a committed artifact named beside it in
the text, and the analysis plan — including pre-registered endpoints, null
results, and two hypotheses of our own that the data refuted — is versioned in
the repository.

We confirm that this manuscript is not under consideration elsewhere and that
all authors have approved the submission. We declare no competing interests.

Thank you for your consideration.

Sincerely,

[...]

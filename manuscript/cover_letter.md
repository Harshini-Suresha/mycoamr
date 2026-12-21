# Cover letter — Bioinformatics (Oxford) submission

**Status:** content complete. Two actions remain with the author before
sending, because *Bioinformatics* requires the software to be freely
available at a stable URL and the submitted version archived (Zenodo/
Figshare/Software Heritage/CRAN/Bioconductor): make the repository public
and archive the submitted tag, then put that DOI in the Availability
section (procedure in `docs/SUBMISSION_FREEZE.md`).

---

Dear Editors,

We submit “mycoamr: ploidy-aware probabilistic annotation of fungal
antimicrobial-resistance variants” for consideration as an Original
Paper.

Fungal AMR interpretation tools are pipelines, workflows or web
portals whose outputs collapse diploid genotypes to hard calls or
mutation-presence lists. For obligately diploid pathogens such as
*Candida albicans* — a heterozygous SNP roughly every 267 bp — that
collapse discards the quantity that determines phenotype at documented
loci: whether a wild-type copy remains. mycoamr is an importable
Python library (with a parity-tested R interface) that annotates called
variants without collapsing genotype: allele fractions traced to their
source field, beta-binomial zygosity posteriors with extended
dosage/subclonal states, a coverage-aware HMM posterior for loss of
heterozygosity, phase-aware compound heterozygosity, and the joint
per-variant probability that no wild-type copy remains, matched against
FungAMR with full provenance. Alignment, calling and phenotype
prediction are explicitly out of scope; the bounded prior-art search
(supplementary) supports the narrow claim that no compared tool's
retained outputs report this joined quantity. We make no priority
claim beyond that search.

Validation is measured rather than asserted:

- **Calibration** on synthetic truth grids, empirical fits and
  orthogonal callers (bcftools, FreeBayes, GATK, DeepVariant smoke):
  pooled ECE 0.006 well-specified, ≤0.039 misspecified.
- **Derived-state comparative benchmark** — the state presence-only
  and hard-call tools can represent (any wild-type copy left?) scored
  against known truth: presence-only at chance on carried Aa/aa sites,
  hard thresholds insensitive to 9–17% of hom-alt sites and blind to
  trans pairs (accuracy 0.000), posterior/`P(no wild-type copy)` at
  0.96–1.00 phase-resolved and at the stated prior ceiling unresolved;
  plus FUNGAR-locus concordance on shared isolates, reported
  descriptively because FUNGAR does not emit zygosity.
- **Applications with pre-registered endpoints**: a 12-series serial
  cohort (Ford 2015 + independently registered McTaggart 2020) whose
  combined primary endpoint is null and is reported as such, and a
  90-run LOH atlas with frozen held-out replication (590/814, 72.5%)
  and negative controls, panel enrichment unsupported and reported so.

The manuscript suits *Bioinformatics* because the contribution is
software plus its measured validation, and the limitations are stated
as scope decisions (single FungAMR adapter in v1, no BCF, no
chromosome-level CNV, tolerance not modelled, phase limited to
fragment length) for reviewers to assess rather than discover.

Availability: MIT-licensed code and supplementary artifacts. The source
repository (https://github.com/Harshini-Suresha/mycoamr) is private
pending resolution of the open analysis items and will be made public at
acceptance, when the submitted version will be archived and its DOI
cited. I should be explicit that the existing record,
doi:10.5281/zenodo.25265236, is *not* that version: it archives v0.1.0 of
16 December 2026, deposited during a brief public window, and the
submitted analysis is well beyond it (dozens of commits, several of
them to the library; the submitted commit will be identified by an
immutable tag recorded here at submission rather than by a count, which
goes stale within hours — see `docs/SUBMISSION_FREEZE.md` for the
freeze procedure).
It is cited for permanence only and should not be used to reproduce the
results. I am glad to grant repository access at the submitted commit to
editors and reviewers on request.
Contact: Harshini Suresha, King's College London
harshinisuresha7@gmail.com.

Declarations: no specific funding was received for this work; the
authors declare no competing interests. H.S. conceived and designed the
study, developed the software, performed the analyses, interpreted the
results, and wrote the manuscript; K.S.H. and S.K.C. contributed to the
study design and revised the manuscript. All authors read and approved
the final manuscript.

Yours faithfully,

Harshini Suresha (corresponding author)
King's College London
harshinisuresha7@gmail.com
on behalf of all authors: Kavitha S H and Sunil K C, PES University, RR Campus

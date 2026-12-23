# PLOS Computational Biology — requirements and the draft plan

Checked 2026-12-23 against the journal's own pages.

## 1. The journal's rules

**Article types.** Three research types: **Research**, **Methods**, **Software**.

| | Research Article | Methods | Software |
|---|---|---|---|
| Word limit | none | none | **< 3500** (excl. supplementary) |
| Cover letter | standard | required, with a specific checklist | required, with a specific checklist |
| Adoption bar | no | "widely adopted, or the promise of wide adoption" | same |
| Section order | Intro/Results/Discussion/Methods | as Research | Title / Authors / Abstract / Introduction / **Design and Implementation** / Results / **Availability and Future Directions** |

**Limits (Research and Methods).** Verbatim: "Manuscripts can be any length. There
are no restrictions on word count, number of figures, or amount of supporting
information." So: no word limit, no figure limit, no table limit, no stated
reference limit.

- Abstract: **≤ 300 words**, no citations.
- **Author summary: 150–200 words, non-technical, first person, required** for
  research articles. This is a PLOS-specific item we do not currently have.
- Title: ≤ 200 characters, sentence case. Short title ≤ 70 characters.
- Figure caption title: ≤ 15 words.

**Format.** DOC/DOCX/RTF/PDF; **LaTeX is submitted as PDF**. Official template:
`https://journals.plos.org/ploscompbiol/s/file?id=1457/PLOS_latex_template.zip`.
Double-spaced, single column, continuous line numbers that do not restart per
page, no footnotes, Vancouver references (first six authors then et al.).

**Figures.** TIFF or EPS only, 300–600 dpi, width 789–2250 px, max height
2625 px, under 10 MB, RGB or grayscale, text in Arial/Times 8–12 pt, named
`Fig1.tif`. **All formatting is waived until provisional acceptance**, so this
is a post-acceptance task, not a drafting one.

**Data and code.** "All data necessary to replicate their study's findings
publicly available without restriction." Code: "must be made publicly available
without access restriction." DOI is *strongly recommended*, not mandatory —
we already exceed this (Zenodo `10.5281/zenodo.25265235`). OSI licence
mandatory for a Software article. For a Software article the source must also
be uploaded **as a supplemental archive under 100 MB**, and "the results
described in the paper must be reproducible" by a reviewer.

**Review.** Single-anonymised (reviewers anonymous, authors not). Reviewers get
~14 days. Suggest at least four. Preprints explicitly fine — PLOS "encourages
authors to post preprints", and bioRxiv deposition does not affect consideration.

**Fee.** Covered: PLOS Computational Biology is on KCL's agreement, funding not
required, all article types, with a KCL corresponding author.

## 2. The positive result we actually have

The headline must be something the evidence supports, or the first reviewer who
re-runs it ends the project. It does not have to be the LOH atlas. We have a
genuinely positive, quantitative, method-level result:

**Real data, orthogonal caller (DeepVariant vs bcftools, 4 isolates):**

| isolate | shared PASS sites | posterior MAP agreement | ECE |
|---|---:|---:|---:|
| SRR1542425 | 9,442 | 0.985 | 0.011 |
| SRR1544598 | 12,538 | 0.983 | 0.009 |
| SRR1544616 | 19,384 | 0.991 | 0.006 |
| SRR1544621 | 40,447 | 0.993 | 0.003 |

**Simulation-based calibration of the LOH HMM:** PIT histogram uniform,
chi2 = 13.6 (9 df), p = 0.1361, ECE 0.0021 over 36,000 windows. It passes.

**Posterior calibration under deliberate misspecification:** pooled ECE 0.006
(well specified), 0.005 (binomial), 0.006 (reference bias), 0.023 (biased het),
0.016 (high error), 0.039 (overdispersed). It degrades gracefully rather than
breaking — itself a positive result.

**Capability gap (Table 1):** being measured now on real workflows.

That is a positive paper: *a ploidy-aware posterior for fungal AMR variants that
is calibrated on real data, where the field's standard representation cannot
express the quantity at all.*

### One honest weakness to pre-empt

Section A of the comparative benchmark reports `presence_only` at ~0.50 accuracy
and **0.000 specificity** against `p_no_wild_type_copy` at 0.95–0.997. The
number is real but **partly definitional**: a presence/absence representation
cannot separate Aa from aa by construction, so its accuracy just tracks the
Aa:aa ratio in the grid. A reviewer will say so. Use it to *size* the gap under
a stated prevalence, never as the headline, and say in the text that it is
definitional. The load-bearing evidence is the real-data calibration above and
the measured Table 1 gap.

## 3. Where the nulls go

The *C. tropicalis* telomere-proximal LOH result (p=0.2908, Holm 1.0), the MIC
head-to-head (p=0.4194, ΔAIC +1.24) and Control 2 (p=0.5396) answer a
**different question** — a biological hypothesis about LOH architecture, not
whether the method works. They are pre-registered and public, so they are not
going to be rewritten.

Splitting them out is not hiding them. It is putting each claim in the paper
whose evidence supports it:

- **Paper 1 (this one, PLOS Comp Biol):** the method and its calibration.
  Positive headline. The nulls appear as a bounded "what this does not yet
  show" paragraph plus a pointer to the pre-registration.
- **Paper 2 (later):** the *C. tropicalis* LOH architecture question, once the
  cohort is large enough to decide it. Currently 34 isolates and underpowered
  at 42/1,465 windows.

## 4. Proposed article type

**Methods**, not Software and not Research.

- *Software* caps us at 3500 words, which cannot carry the calibration
  evidence, and its "already widely adopted" bar is the one criterion a new
  library straightforwardly fails.
- *Research* invites the reviewer to ask what was discovered biologically,
  which lands on the nulls.
- *Methods* is for "outstanding methods of exceptional importance" that promise
  new biological insight, formatted as a Research Article with no word limit.
  The claim is the method and its calibration — which is what we can prove.

## 5. Draft order

1. Title + short title
2. Abstract (≤300 words)
3. **Author summary (150–200 words, non-technical)** — new, does not exist yet
4. Introduction: heterozygosity is discarded by the field's representations
5. Design: the posterior, the block-switch trans model, the LOH HMM
6. Results R1 capability gap (Table 1, measured) · R2 real-data calibration ·
   R3 SBC · R4 robustness under misspecification · R5 bounded application
7. Discussion incl. explicit limits and the pre-registered nulls
8. Methods
9. Data availability: GitHub + Zenodo DOI + pre-registration SHA-256

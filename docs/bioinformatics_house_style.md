# What Bioinformatics papers actually look like

Read from two Original Papers in the current issue (Volume 42, Issue 12,
December 2026), both in the **Genome Analysis** section, on 2026-12-25. Read
rather than recalled, because the author guidelines and the published papers
disagree on structure and the published papers are what reviewers see.

- **ABAQS**, Liu R, Shabalov I, Salamov A, Grigoriev IV, Haridas S.
  Annotation-quality scoring across 1700+ fungal and algal genomes.
  doi:10.1093/bioinformatics/btag832 ·
  https://academic.oup.com/bioinformatics/article/42/12/btag832/9104164
- **REMAG**, Gómez-Pérez D, Raguideau S, Warring S, James R, Doré H, Marbouty M,
  Maignien L, Hildebrand F, Quince C. Eukaryotic MAG recovery.
  Associate Editor: Russell Schwartz.
  doi:10.1093/bioinformatics/btag901 ·
  https://academic.oup.com/bioinformatics/article/42/12/btag901/9166882

Two further Genome Analysis papers in the same issue, identified but not read in
detail, kept here as the next samples if more are wanted:

- **Fast genomic read alignment with minibwa**, btag856 ·
  https://academic.oup.com/bioinformatics/article/42/12/btag856/9121057
- **HiCInterpolate**, btag890 ·
  https://academic.oup.com/bioinformatics/article/42/12/btag890/9136461

Issue table of contents:
https://academic.oup.com/bioinformatics/issue/42/12 · author guidelines:
https://academic.oup.com/bioinformatics/pages/author-guidelines

## 1. The guidelines' section list is not what gets published

The author guidelines specify "Title page, Structured Abstract, Introduction,
System and methods, Algorithm, Implementation, Discussion, References." **Neither
published paper uses that.** Both use:

```
1 Introduction
2 Materials and methods   (5 numbered subsections each)
3 Results                 (7 and 11 numbered subsections)
4 Discussion
5 Conclusions
```

So a **Results section is standard**, and the earlier worry that the validation
programme would have to be dissolved into "Algorithm" and "Implementation" was
based on the guidelines rather than on practice. The conventional skeleton is
fine, and this correction removes a restructure from the plan.

## 2. Real length

| | body words | abstract words |
|---|---|---|
| ABAQS | **5,969** | 177 |
| REMAG | **6,387** | ~230 |

Body counted from "1 Introduction" to "Author contributions", excluding
references and front matter. So the practical target is **about 6,000 words of
body text**, not a literal 5,000, and both published papers sit at or slightly
above the nominal limit. The 20% desk-return rule still binds; these are inside
it.

**Updated 2026-12-30.** That last sentence read "The draft at 22,243 is not",
which has not been true for some time: the body now measures **7,516 words**
by the same counting rule (Introduction to the matter before the references,
tables and code spans excluded). That is still above both published papers and
roughly 18--26% over the ~6,000-word practical target, so it is worth another
pass, but it is no longer the outlier the old figure implied. A stale number in
a style note is worse than no number, because it gets quoted.

## 3. Results subsection headings are declarative claims

Every Results heading states its finding rather than naming a procedure:

- ABAQS: "3.3 ABAQS methodology is robust"; "3.4 ABAQS is more comprehensive
  than BUSCO in assessing overall genome annotation quality"; "3.5 ABAQS
  provides a more comprehensive metric than PSAURON"; "3.7 Targeted filtering
  can improve annotation quality".
- REMAG: "3.2 Benchmark on synthetic datasets"; "3.8 Ablation testing";
  "3.9 Benchmark on short-read real data".

**Named competitors get their own numbered subsection each.** This is how the
category's mandatory "compared to existing state-of-the-art methods" requirement
is discharged in practice: not as a paragraph, but as dedicated headed sections.

## 4. The benchmark order is fixed

REMAG's Results run: pipeline overview → **synthetic benchmarks** → component
filtering → simulated short-read → simulated long-read → **computation time** →
**ablation** → **real data** → application.

Synthetic truth first, real data after, with runtime and ablation treated as
expected rather than optional. Neither paper leads with biology; both lead with
the method and its validation, and the biological application comes last.

**This is the shape mycoamr's evidence is already in**, which was not obvious
before reading them.

## 5. The abstract

Two headings are enough. ABAQS used Motivation / Results / Availability and
implementation; REMAG used Summary / Availability and implementation. Target
**about 180–230 words**, not the 150 the guidelines "recommend" and not the
1,000 in the present draft.

REMAG's rhetorical order, which transfers almost directly:

1. field context, one sentence;
2. **the gap** ("Yet, despite ... recovery lags behind");
3. **why the gap exists** ("A major bottleneck is that most state-of-the-art
   pipelines exclusively rely on prokaryotic ... databases");
4. "To address this gap, we present X";
5. method, two or three sentences;
6. **benchmark claim against state of the art**;
7. one closing sentence on what it enables.

Step 3 is where mycoamr is unusually strong, because the equivalent sentence can
carry a measurement rather than an assertion: heterozygosity is detected by the
caller and discarded by the filtering policy, 0 of 27,355 reported against
135,987 of 169,048 raw.

## 6. The Availability sentence is a hard requirement with a template

REMAG: "REMAG is open source and available at https://github.com/... under the
MIT license. **An archived release (v0.6.2) is available at
https://doi.org/10.5281/zenodo.23942988.**"

**This is a blocker for us.** The archived Zenodo release is v0.1.0, which
predates this analysis and contains the phase defect that inverted the quantity
the library exists to measure. Publishing that DOI in the abstract would point
readers at broken code. **v1.0.0 must be archived before submission**, and the
abstract must cite the new version DOI, not the concept DOI and not v0.1.0.

## 7. What we have against the pattern

| house element | ours |
|---|---|
| synthetic-truth benchmark | yes, `comparative_benchmark.md` |
| real-data comparison vs named tools | yes, snippy and TheiaEuk, measured |
| calibration | yes, ECE 0.006 |
| ablation | yes, in `comparative_benchmark.md` |
| runtime / compute time | **partial** — appears in `learned_baseline_comparison.md` and `workflow_ploidy_verification.md`, not as a dedicated benchmark |
| archived release DOI | **no** — v0.1.0 only, and it is defective |

Two gaps, one small and one blocking: a runtime subsection is cheap to add and
is expected house style; the Zenodo archive of v1.0.0 is mandatory and must
happen before submission.

## 8. Figures

This section did not exist until 2026-12-30, which matters: the figure
generator's docstring claimed its conventions were "read from two Genome
Analysis papers", but there was nothing here to read them from. At least one
of those claimed conventions was wrong.

### What was verified

From the captions of **ABAQS** (btag832), read as text:

### Survey, 2026-12-30: how many papers this rests on

Asked to stop generalising from one paper, we went back for more. What was
actually achieved, so the evidence base is not overstated:

| paper | figure(s) seen rendered |
|---|---|
| REMAG, btag901 | Fig. 1 (workflow), Fig. 2 (six-panel grid) |
| scPriorDiff, btag865 | Fig. 1 (architecture) |
| HARP-RPA, btag859 | Fig. 1 (six-panel architecture) |
| pdb_cpp, btag872 | Fig. 1 (three-panel benchmark) |
| ABAQS, btag832 | **none** -- captions only, blocked |

Figure URLs were also captured for UniPanSurv (btag855). **Twelve further
articles in the same issue could not be read**: academic.oup.com answers
scripted fetches with HTTP 403 and challenges some navigations with a
Cloudflare bot check, which was not worked around. Europe PMC's full-text
service returned HTTP 500 for every PMCID tried, and PMC's PDF and OA
endpoints returned download interstitials. So the base is **four papers with
figures actually looked at**, not ten, and that is the honest number.

### The schematic idiom, consistent across the three architecture figures

All three of REMAG Fig. 1, scPriorDiff Fig. 1 and HARP-RPA Fig. 1 do the same
things, and our architecture figure now follows them:

- Every stage sits in a **rounded container with a coloured border and a bold
  title in that same colour**; each stage carries its own hue.
- Containers are **white or very pale inside**, never heavy.
- Each stage **draws the data at that point** -- matrices, tracks, ribbons,
  token strips, node-link graphs -- instead of naming it in a box. This is the
  single biggest difference between a figure that reads as published and one
  that reads as a slide, and the first version of our architecture figure was
  the latter.
- A **colour means the same thing throughout** the figure (scPriorDiff: blue
  is RNA and orange is ATAC in every panel).
- Text is small and dense; figures run the full text width.

Note also that these panels are drawn **boxed, with light gridlines**, rather
than in the two-spine minimal style our data figures use. That difference is
recorded but not acted on, because it would churn every figure for a
convention that varies.

- **Panel label case is NOT enforced by the journal**, and an earlier version
  of this section said it was. ABAQS's captions read "(A–D)", "(E and F)",
  "(G)" and its body cites "Fig. 2A–D". But REMAG's Figure 2, seen rendered,
  labels its six panels lowercase **(a)** through **(f)**. Both are published
  in the same issue and the same section. So calling our lowercase labels
  "wrong" was an overstatement drawn from captions alone, before any figure
  had actually been looked at. With rendered figures now in evidence the
  count runs the other way: **both multipanel figures seen rendered** (REMAG
  Fig. 2, HARP-RPA Fig. 1) label their panels lowercase, and uppercase
  appears only in one paper's caption text. Our figures, captions and the one
  in-text reference were moved to uppercase on the weaker evidence and have
  been **moved back to lowercase**.

  What does matter is **consistency between the figures and the text that
  cites them**, which we did not have: the figures said `(a)` while one text
  reference said `2c`, and the captions mixed with both. Ours are now
  uppercase throughout -- figures, captions and the single in-text reference
  -- which is a choice, not a correction.
- **Captions open with a short declarative title sentence**, then the detail:
  "Overview of ABAQS and datasets." / "Benchmarking PLD score." Ours already
  do this.
- **Captions are long** by general journal standards, roughly 75–170 words.
- **Four main figures** in each of the two papers; ours has five.
- **Colour carries categories or quality tiers**, not decoration.

### What could not be verified, and why

**This paragraph was true when written and is now out of date; see the
2026-12-30 sections below, where several of these were measured directly.**
At the time: fonts, font sizes, spines, gridlines, tick direction, the
palette, legend placement and whether figures run single- or double-column
**could not be observed**. The rendered figures were never seen: academic.oup.com answered
automated requests with a Cloudflare bot check, and **bot detection is not
something to work around**, so that route was abandoned rather than defeated.
The open-access copy in PMC (PMC13895446) was located but its PDF and
full-text endpoints returned download interstitials rather than the file.

Nothing in this section is inferred from those unseen figures. Where a
convention could not be read, ours stands on its own reasoning, and this
paragraph is here so that no future reader mistakes the one for the other.

### What was measured locally instead

Figure widths come from the template itself, not from the guidelines: compiling
the real `oup-authoring-template` documentclass and reading back
`\the\columnwidth` and `\the\textwidth` gives **244.6937 pt** and
**506.45905 pt**, which at TeX's 72.27 pt to the inch are **3.386 in** and
**7.008 in**.

This is not pedantry. The figures had been built at 7.1 in and 3.35 in, so
`\includegraphics[width=\textwidth]` rescaled each one by about 1.3%, and a
rescaled figure's 9 pt text does not arrive at 9 pt. Figures built at different
widths and then rescaled by different factors will not match each other on the
page however carefully their styles are matched in code.

### Defects this found in the committed figures

- **Panel letters printed on top of y-axis labels** in both single-column
  figures: "(a)" over "polymorphic windows" in Fig. 5 and "(b)" over
  "disagreement rate" in Fig. 4. The cause was a panel-label offset expressed
  as a fraction of each panel's own width and hand-tuned per call site, so the
  same number meant a different distance in every figure.
- **A clipped axis label**: Fig. 4's 45-character x-axis label ran off the
  right edge of a 3.386-inch column and reached the page as
  "...disagreement r".

Both are now guarded rather than fixed by eye. `check_no_overlap` asserts no
panel letter intersects a y-axis label, and `check_png_margins` reads the
saved PNG and fails if any ink touches its border, which is what clipping
looks like in the file that actually ships.

### Results figures, not just schematics (2026-12-30)

A second pass looked at published *results* figures, since the first only
settled the schematic idiom. scPriorDiff (btag865) Fig. 3 and pdb_cpp
(btag872) Fig. 1 were read in full. What they do, and what figures 2-5 now
do:

- **Boxed axes.** Both frame their panels. ~~The two-spine minimal style is
  not what the journal prints~~ -- **this was an overstatement and is
  corrected below.** Two figures is not a convention, and the claim that the
  two-spine style "is not what the journal prints" was not supported by
  them.
- **Faint gridlines.** pdb_cpp has them, scPriorDiff does not. Mixed, so
  ours are kept very light and behind the data.
- **A short descriptive title on each panel**, beside the letter, rather
  than a bare "(a)". scPriorDiff titles each panel and groups pairs under a
  shared heading.
- **Labelling on the plot.** scPriorDiff names every point in place with
  leader lines instead of a legend box. Figure 2 now labels the diagonal and
  the marker encoding where they are, not only in the caption.
- **Panel letter case varies.** scPriorDiff Fig. 3 is uppercase; REMAG
  Fig. 2 and HARP-RPA Fig. 1 are lowercase. Two of three rendered, so
  lowercase, used consistently -- but it is a house choice, not a rule.

Three defects were found in our own figures while doing this, and fixed:
panel (b) of figure 5 was about to be titled "enrichment over null" when
every value is **below** 1 and the result is depletion; figure 4's wrapped
two-line x-label ran into the panel beneath it; and the first two geometry
guards written for this work read ``ax.title``, which ``set_title(loc=
"left")`` never writes to, so they passed without checking anything.

## 9. Measured against a published figure, 2026-12-30 (second pass)

Section 8 claimed our figures now matched the journal's. They did not, and
the claim had never been tested the only way that settles it: **placing our
figure beside a published one scaled to the same width.** Doing that showed
the match was poor, and for a reason section 8 never mentioned.

### Type scale, which is the thing that actually differed

Glyph height as a fraction of figure width is the one scale-invariant
measure that can compare a web rendition with our 350 dpi PNG. Measured on
tick-label digits:

| figure | glyph height / figure width |
|---|---|
| ProReT (btag866) Fig. 5, published | **0.962%** |
| ours, before | **1.278%** |
| ours, after | **0.942%** |

Ours were **a third larger**, which is why they read as slides rather than
journal figures. The earlier eyeball estimate of "1.6x" was also wrong;
measuring corrected it. Tick labels are now 6.5 pt, axis labels 7.5 pt, which
lands within 2% of the published figure while staying above the 6 pt floor
typesetters generally treat as minimum legible size.

### Spines: a judgement call, recorded as one

Of the published **results** figures actually looked at, three are boxed
(pdb_cpp btag872 Fig. 1, scPriorDiff btag865 Fig. 3, CLASP btag875 Fig. 2)
and one is two-spine with faint gridlines (ProReT btag866 Fig. 5). Boxed is
the majority. But the three boxed figures are dense many-panel benchmark
grids, where a frame separates panels, while ProReT is three clean
statistical panels across the full width -- structurally what ours are. We
follow the analogue rather than the majority and have reverted to two
spines. **This is a choice between two published options, not a correction
of an error**, and it can be reversed on purpose.

### Panel furniture, copied from ProReT

- The **letter sits alone at the far left**, outside the plot; the **title is
  centred** above the panel. Running them together as "(a)  reliability" was
  ours, not theirs.
- A **small grey note under each title gives the sample size**
  ("10,000 permutations", "8,918,330 sites"). Every one is computed from data
  already loaded in that figure's own function. Where no such number was to
  hand, the panel gets **no note** rather than filler -- "3 window sizes"
  merely restated the x-axis and was removed.
- A shared legend centred below all panels, as ProReT uses, was **not**
  adopted: its two panels plot the same two series, and ours do not share
  series between panels, so copying it would be cargo-cult.

### Panel letter case, now a 3-3 split

scPriorDiff Fig. 3, ProReT Fig. 5 and CLASP Fig. 2 are uppercase; REMAG
Fig. 2, HARP-RPA Fig. 1 and Pathway-Transformer Fig. 2 are lowercase, the
last of these setting them at the **bottom** of each panel. There is no
convention to follow. Ours stay lowercase, which is what the manuscript and
its captions already use.

# Three close matches, read 2027-01-01

The four papers above were picked from one issue for *format*, and all four are
Genome Analysis papers about assembly, alignment, annotation scoring or Hi-C.
None of them does what this paper does. These three were picked for *subject
and method*, and all three are in *Bioinformatics* itself. Read as full text
through NCBI E-utilities, because academic.oup.com refuses automated clients.

- **MARDy**, Nash A, Sewell T, Farrer RA, Abdolrasouli A, Shelton JMG,
  Fisher MC, Rhodes J. Mycology Antifungal Resistance Database.
  *Bioinformatics* 2018, **Applications Note**, Databases and Ontologies.
  PMID 29897419, PMC6137992. *The domain twin: antifungal resistance
  mutations, the same literature this panel is built against.*
- **CAPG**, comprehensive allopolyploid genotyper. *Bioinformatics* 2023,
  **Original Paper**, Genetics and Population Analysis. PMID 36367243,
  PMC9825759. *The method twin: a probabilistic genotype model where ploidy
  is not two.*
- **Prediction of antimicrobial resistance based on whole-genome sequencing
  and machine learning.** *Bioinformatics* 2022, **Original Paper**, Genome
  Analysis. PMID 34613360, PMC8722762. *The claim twin: it makes the
  phenotype prediction this paper reports as a registered null.*

(nQuire was a candidate on subject — ploidy estimation from read data — and
was dropped because it is in *BMC Bioinformatics*, not here.)

## What they measure, against ours

| | MARDy | CAPG | AMR-pred | **ours** |
|---|---:|---:|---:|---:|
| article type | App. Note | Original | Original | Original |
| body words | 891 | **6,018** | **4,873** | **7,569** |
| abstract words | 146 | 168 | 225 | **266** |
| figures | 0 | 5 | 4 | 4 |
| **tables** | 0 | **4** | **12** | **0** |
| references | — | 36 | 56 | **25** |

Four things fall out of that table, and none of them is about science:

1. **Body length.** Both Original Papers land at 4,873–6,018 words. Ours is
   7,569 — between 26% and 55% longer than either. This is the gating problem.
2. **Tables.** Both have them; one has twelve. Ours has none.
3. **References.** 36 and 56 against our 25. We are under-cited for the venue.
4. **Figures are fine** at four; no change needed.

## Their skeletons

```
CAPG:      1 Introduction · 2 Approach · 3 Materials and methods
           · 4 Experimental results · 5 Discussion
AMR-pred:  1 Introduction · 2 Materials and methods · 3 Results
           · 4 Discussion · 5 Conclusion
ours:      1 Introduction · 2 Materials and methods · 3 Results
           · 4 Discussion · 5 Conclusion
```

Our skeleton is already AMR-pred's, exactly. So the structure is not the
problem and does not need changing.

CAPG's is worth noting for one reason: it inserts **2 Approach** — the model,
stated before the methods that implement it — which is where the guidelines'
unused "Algorithm" slot actually survives in practice. We state our model
inside Materials and methods (2.1 The annotation model, 2.2 Probabilistic
zygosity). Either is publishable here; CAPG is evidence that pulling the model
out as its own numbered section is accepted, if we ever want the estimator to
read as the contribution rather than as setup.

## The section to submit to

CAPG is the closest methodological match in the set, and it is in **Genetics
and Population Analysis**, not Genome Analysis. A ploidy-aware genotype
posterior was classified there rather than with the assembly and annotation
papers. That is worth weighing against the Genome Analysis assumption the
earlier sample was drawn from, because the handling editor follows the section.

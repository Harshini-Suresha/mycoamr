# Release checklist — verified state and remaining gated steps

Status as of 2026-12-15. Public release is **deferred by author
decision** (see `manuscript/bioinformatics_draft.md` §Data/code
availability); nothing below uploads or publishes anything. This file
records what was verified locally so the eventual release is mechanical.

## Verified locally (2026-12-15)

- [x] Wheel + sdist build from a clean tree (`python -m build`):
  `dist/mycoamr-0.1.0-py3-none-any.whl`, `dist/mycoamr-0.1.0.tar.gz`.
- [x] `twine check` passes on both distributions.
- [x] Clean-venv install of the wheel (`python3 -m venv`, pip install,
  `pip check` clean), import + `__all__` exports present.
- [x] Clean-venv end-to-end smoke: `annotate_vcf` on
  `data/batch4/vcf/SRR1542425.csq.vcf.gz` returns calls + provenance
  (database release `FungAMR_070425`).
- [x] Full test suite, ruff, mypy clean (counts in README badge).
- [x] R package: `R CMD check --no-manual` → `Status: OK`.
- [x] Version consistency: `pyproject.toml`, `src/mycoamr/__init__.py`
  (`__version__`), `CITATION.cff`, `.zenodo.json` all `0.1.0`;
  CHANGELOG `[Unreleased]` matches.

## Manual release steps (prepared 2026-12-16, author executes)

Credentials checked 2026-12-16: `gh` is authenticated (repo currently
PRIVATE), Kaggle is authenticated, but there is no PyPI token
(`~/.pypirc` absent) and no Zenodo token on this machine. The
Zenodo–GitHub integration must be enabled at zenodo.org (cannot be
done from `gh`).

```bash
# 1. Merge the working branch to main and push (verify CI green there)
git switch main && git merge copilot/ci-validation-2026-12-12
git push origin main

# 2. Make the repository public. NOTE: already done once, on 2026-12-10,
#    and reversed on 2026-12-18 (see "Visibility history" below). Going
#    public is effectively irreversible in the sense that matters: the
#    code can be copied and the DOI cannot be withdrawn.
gh repo edit Harshini-Suresha/mycoamr --visibility public

# 3. Enable Zenodo-GitHub integration at zenodo.org first, then tag:
#    ALREADY DONE — doi:10.5281/zenodo.25265236 was minted on 2026-12-16
#    and remains publicly resolvable. Do not re-run for the same version.
git tag v0.1.0 && git push origin v0.1.0   # mints the Zenodo DOI

# 4. TestPyPI, then PyPI (version numbers are permanent)
.venv/bin/python -m build
.venv/bin/twine upload --repository testpypi dist/*
.venv/bin/twine upload dist/*

# 5. R distribution from r/mycoamr (r-universe/CRAN), then fill the
#    manuscript Availability URL/DOI and contact email.
```

## Remaining gated steps (require the author, in order)

1. ~~Merge the working branch to `main` and push.~~ **Done 2026-12-21**
   (fast-forward to `5452757`).
2. ~~Decide the public-release version tag.~~ **Done 2026-12-21**:
   `v1.0.0`, the version reported in the manuscript; metadata bumped in
   `pyproject.toml`, `__init__.py`, `CITATION.cff` and `.zenodo.json`.
3. ~~Make the GitHub repository public.~~ **Done 2026-12-21** (see
   "Visibility history" below).
3b. **Open:** archive the `v1.0.0` tag on Zenodo. The tag is pushed
   (`refs/tags/v1.0.0` on origin) but no new version DOI has appeared on
   the Zenodo record; if it does not appear, re-enable the GitHub–Zenodo
   integration at zenodo.org. The concept DOI
   `10.5281/zenodo.25265235` resolves to the latest archived version either
   way.
4. ~~Enable Zenodo–GitHub integration, then push the tag to mint the
   DOI; cite the DOI in `CITATION.cff` before PyPI.~~ **Done
   2026-12-16**: doi:10.5281/zenodo.25265236, cited in `CITATION.cff`.

## Visibility history

| Date | Change |
|---|---|
| 2026-12-10 | Repository created public. |
| 2026-12-16 | Zenodo DOI `10.5281/zenodo.25265236` minted. |
| 2026-12-18 | Returned to **private**, pending the open analysis items. |
| 2026-12-21 | Made **public** again; `main` pushed and `v1.0.0` tagged. |

Two consequences of that sequence, both permanent:

- **The Zenodo record stays public.** Zenodo is independent of GitHub and
  a DOI is permanent by design, so returning the repository to private
  does not retract the archived snapshot; it still resolves (HTTP 200).
  Restricting the record itself is a request to Zenodo, not a GitHub
  setting. That snapshot predates the `[Unreleased]` changelog entries.
- **The code was publicly visible for eight days.** At the point of
  going private there were 0 forks, 0 stars and 0 watchers, so there is
  no evidence it was copied, but public visibility cannot be undone.

The repository is public again (2026-12-21), so the manuscript, cover
letter and `CITATION.cff` now cite the public URL and the concept DOI, and
no longer promise access on request. Keep those three in step with the
visibility.
5. TestPyPI upload + clean install from TestPyPI, then PyPI
   (`twine upload dist/*`). PyPI version numbers are permanent.
6. R distribution (r-universe/CRAN) from the verified source package.
7. Bioconda recipe (optional, not a blocker).

## Before tagging

- Re-read `CHANGELOG.md` "Known limits" against the tagged tree.
- Confirm test-count badge and STRATEGY/ROADMAP counts match the tree.
- Confirm no `first`-priority language remains (search: `first ever`,
  `no existing tool`, `none is an importable` — bounded contribution
  wording only, per `notes/prior-art-search.md`).

## Bioinformatics (Oxford) submission requirements

Checked against the current author guidelines (2026-12-15):

- **Article type decision needed:** Application Note (4 pages,
  ~2,600 words or 2,000 + 1 figure; structured abstract: Summary /
  Availability and Implementation / Contact / Supplementary
  Information; application name in title) vs Original Paper
  (7 pages, ~5,000 words). The validation programme (calibration +
  cohort + atlas) fits Original Paper better; an Application Note
  would push most results to supplementary data. Draft in
  `manuscript/bioinformatics_draft.md` is structured to convert
  either way.
- **Availability at submission (not after acceptance):** software
  freely available at a stable URL, and the submitted version
  archived at Zenodo/Figshare/Software Heritage/CRAN/Bioconductor
  with the URL in the abstract's Availability section. Deferring
  Zenodo therefore means choosing another archive (e.g. Figshare or
  Software Heritage) — one of them is journal-mandatory.
- **Cover letter required** (suitability for Bioinformatics);
  omission risks editorial rejection.
- **Figures:** embedded in text, alt-text descriptions under each
  caption (journal requirement), colour free of charge; generate at
  350 dpi with `examples/make_manuscript_figures.py`.
- **Declarations to complete at submission:** funding, competing
  interests, author contributions, data/code availability; check KCL
  Read-and-Publish eligibility for the APC before submitting.

## APC and King's College London agreements — checked 2026-12-25

Checked in a browser against the publishers' own calculators and KCL's own
publisher-agreements page, because the figures are behind JavaScript forms that
plain fetching cannot read, and a search summary is not evidence for a
four-figure charge.

### List price, if no agreement applied

| journal | article type | APC |
|---|---|---|
| Bioinformatics (OUP) | Original Paper | **USD 4,376** |
| Bioinformatics (OUP) | Applications Note | **USD 4,376** |

Both exclusive of VAT. The article type does not change the price. Bioinformatics
is **fully open access**, so there is no subscription route and no way to publish
in it without an APC being charged to someone. The UK is not on OUP's Low and
Middle Income Countries list, so that discount does not apply.

### What KCL's agreements actually cover

**Both candidate venues are covered, and the charge is zero for either.**

| | OUP (Bioinformatics) | PLOS (PLOS Comp Biol) |
|---|---|---|
| APC to the author | **none** | **none** |
| licence | CC BY | CC BY |
| external funding required | **no** | **no** |
| eligible authors | all KCL research staff, teaching staff **and students**, including emeritus | all KCL research staff, teaching staff and students |
| eligible article types | **original research and review articles only** | **all article types** |
| how it is claimed | KCL must be the **primary** affiliation in the submission system | select "King's College London" under Publication Fees in Editorial Manager |

PLOS Computational Biology is named explicitly on KCL's eligible-journal list.

### Two things that follow

1. **Cost is not a discriminator between the two venues.** The decision is
   editorial, on fit and likely acceptance, not financial.
2. **The OUP agreement covers "original research and review articles only".**
   Whether a Bioinformatics *Applications Note* counts as an original research
   article under that wording is not stated, and the list price it would
   otherwise attract is the same USD 4,376. The Original Paper route is
   unambiguously covered; the Applications Note route is not confirmed. If an
   Applications Note is ever preferred, confirm with openaccess@kcl.ac.uk before
   submitting rather than after acceptance.

Not confirmed here: that *Bioinformatics* specifically appears on OUP's
Jisc-affiliated eligible-journal list. OUP's agreement page sits behind a
Cloudflare challenge that was not worked around. KCL's page points to that list
rather than reproducing it, so this is one lookup short of complete and should be
settled from an institutional network or by asking openaccess@kcl.ac.uk.

Sources: OUP author guidelines and its APC calculator, operated directly
(academic.oup.com/bioinformatics/pages/author-guidelines); KCL publisher
agreements (kcl.ac.uk/researchsupport/open-access/pub-agreements).

## Scope fit at Bioinformatics — read from the journal, 2026-12-25

Venue decided: **Bioinformatics, Original Paper.** The scope text is more
favourable than expected, and in three places it asks for precisely what this
project has.

**Submission category: Genome analysis.** Its stated remit is "comparative
genomics, genome assembly, genome and chromosome annotation, identification of
genomic features". Variant annotation sits inside that.

**What the Original Paper definition allows.** "Original papers that describe
new research developments in computational molecular biology, for example:
models, algorithms, **software involving new methods**, biological databases and
network information services, and their impact on molecular biology or computer
science. **Actual biological data must be used and, in appropriate cases, can be
complemented with simulated data.**"

So software with a new method is an Original Paper at this journal, not a
lesser category, and the real-plus-simulated combination this project already
uses is the arrangement the guidelines describe rather than a compromise.

**The category's hard requirement is a strength here.** Genome analysis states:
"New methods **MUST** be compared to existing state-of-the-art methods, using
real biological data." Many submissions are rejected on that line. This one
already carries a comparison against snippy and TheiaEuk on real isolates, a
documented input-incompatibility for ChroQueTas with the assembly-level attempt
run and reported as failed, and a derived-state benchmark on synthetic truth
alongside the real cohorts.

**The clause to respect.** "Small improvements or modifications of existing
algorithms will generally not be suitable, unless novel biological results have
been predicted and verified." The paper must therefore not read as a better
filter on an existing caller. It is a different representation -- a posterior
over genotype, phase and LOH where the field emits a hard call -- and the
measured 0-of-27,355 against 135,987-of-169,048 is the evidence that the
existing representation discards the quantity rather than approximating it. The
framing matters more than the content here, because the content is already
there.

Against the same clause, note honestly that the registered cohort endpoints did
not verify a novel biological result: four nulls and one not evaluable. The
paper's claim to biological insight rests on the structural anticorrelation
between retained heterozygosity and varying phenotype across the public archive,
which is a result about the field's data rather than a predicted-and-verified
phenotype, and it should be presented as such.

**Fully open access**, 12 issues a year, Accepted Manuscript posted within a
week of the agreement being signed.

## The 5,000-word limit, read properly — 2026-12-25

Checked again because the first reading quoted only the journal-template figure
and left open whether Format-Free submission was more generous. **It is not, and
the limit is enforced harder than first reported.**

**Confirmed in both submission regimes.** Journal template: "Up to 7 pages; this
is approx. 5,000 words. excluding figures." Format-Free: "Original papers: up to
7 pages, this is approx. 5000 words, not including figures." The two routes
carry the same ceiling, so Format-Free is no escape from it.

**It is enforced before review.** "The journal strongly discourages authors from
exceeding stated page limits. Manuscripts exceeding the recommended limits may
be rejected without review -- for example manuscripts that **exceed the limit by
20% or more are usually returned by the Editorial Office immediately**."

So the hard ceiling is about **6,000 words**, and the draft at **22,243** is
roughly 345% over. At that length it is returned without ever reaching an
editor's judgement, let alone a reviewer's. This is not a formatting preference
to negotiate in a cover letter; it is a desk-return rule with a number attached.

**The only stated exclusion is figures.** References are listed as a manuscript
section and are not excluded anywhere in the text, so they should be assumed to
count until shown otherwise.

**The required section sequence is not the one the draft uses.** "Original
papers: Title page, Structured Abstract, Introduction, **System and methods,
Algorithm, Implementation**, Discussion, References." There is no Results
section in that sequence. The present draft is Abstract / Introduction / Methods
/ Results / Discussion / Limitations, so this is a restructure and not only a
cut: the validation programme has to be distributed into Algorithm and
Implementation, or carried in supplementary with the main text reporting
outcomes.

**Amended 30 December 2026: no published paper in the target issue follows
that sequence.** The quotation above is verbatim from OUP's instructions and
stands as written. It was then checked against practice: nine open-access
papers from *Bioinformatics* 42(12), parsed from PMC full-text XML, and not
one uses "System and methods / Algorithm / Implementation". Eight run
Introduction / Materials and methods / Results / Discussion. The ninth,
pdb_cpp (btag872) --- a library paper, and the closest analogue to this one
--- runs Introduction / Implementation and features / Performance benchmarks
/ Conclusion. Every one of them carries the Results-equivalent section the
template omits. The restructure this entry calls for is therefore not
required, and the draft's present sequence matches the majority of the issue
it is aimed at. Evidence, counts and full heading trees:
`docs/reference_paper_sections.md`.

**The abstract is 150 words, structured**, against the 1,000-word structured
abstract in the current draft and the 299-word one written for PLOS. "A maximum
of 150 words is recommended."

**Supplementary data is supported** and is where the cohort programme, the LOH
atlas, the equivalence and power analyses, and the registered-deviation record
will have to live.

**A cover letter is mandatory**, not optional: "Submissions omitting a cover
letter may be editorially rejected." It must explain suitability for
Bioinformatics, and any deviation from the author instructions must be explained
in it explicitly.

### What this means for the plan

The earlier note that roughly 17,000 words "move to supplementary" understates
the work. The main text has to be rebuilt to a different skeleton at about a
fifth of the length, with an abstract a sixth of its current size, and the
supplementary becomes the substantial document. That is a rewrite of the
front matter, not an edit of it.

## Every limit, measured against the current draft — 2026-12-30

**The live page could not be opened.** `academic.oup.com` served a Cloudflare
"Performing security verification" challenge (HTTP 403, Ray ID
a724da4cbc2ec4fe) to the in-app browser; the Chrome extension was not
connected; a scripted Wayback lookup and a page-fetch agent were both refused
by the sandbox. The challenge was not bypassed. The verbatim quotations in the
2026-12-25 entry above are therefore still the primary source, and the figures
below are measured against them. A web search returned only secondary
summaries, which agree with those quotations (7 pages, approx. 5,000 words,
excluding figures) and add nothing new.

**Do not import Bioinformatics Advances' numbers.** The sibling journal caps
original articles at 6 figures and 6 tables. *Bioinformatics* publishes no
figure or table cap, and the two journals' guidelines are separate pages.

| limit | stated | ours | verdict |
|---|---|---|---|
| pages, journal template | up to 7 | **10** | **43% over — desk-return territory** |
| body words, figures excluded | approx. 5,000 | 6,104 | 22% over |
| abstract | no number stated; must be structured | 252 words, structured | within |
| figures | no cap stated | 3 | within |
| tables | no cap stated | **0** | within, but 8 of 9 peers carry at least one |
| references | no cap stated | 27 | within |
| keywords | no number stated | 6 | within |

**Pages, not words, is the binding constraint, and it is worse than the word
count suggests.** The rule is stated as "Up to 7 pages"; the 5,000-word figure
is given only as an approximation of what 7 pages holds. At 10 pages we are
43% over, and the enforcement sentence is explicit that manuscripts exceeding
the limit by 20% or more "are usually returned by the Editorial Office
immediately". We are past that threshold on the primary measure. Cutting to
6,000 words would still not be enough on its own: the draft must reach 7
typeset pages, or 8 at the very outside.

**Figures do not cost pages under the stated rule but do occupy them in the
PDF.** The exclusion is for the word count, not the page count, so moving a
figure to supplementary reduces typeset pages even though it does not change
the word figure. Three main-text figures currently occupy roughly 1.2 pages
including captions.

### Correction, same day: the 7-page reading was wrong

Raised by the user, who pointed out that the reference papers run to ten or
twelve pages. They do, and the entry above is corrected rather than kept.

Article categories were checked first, because the comparison is only valid
within one. **Eight of the nine are "Original Paper"** — the same category as
this manuscript — and four of those are "Genome Analysis", our exact section.
The ninth, pdb_cpp (btag872), is an **Applications Note**, a different
category with its own shorter limit. Earlier notes called pdb_cpp "the closest
analogue to mycoamr" and drew a structural precedent from its missing Results
section. That was wrong and is withdrawn: it is not our article type, and
every Original Paper in the set has a Results section.

What the eight Original Papers actually are:

| paper | body words | typeset pages |
|---|---|---|
| btag855 UniPanSurv | 3,658 | — |
| btag856 minibwa | 3,890 | 8 |
| btag859 HARP-RPA | 5,770 | 13 |
| btag865 scPriorDiff | 5,200 | 13 |
| btag866 ProReT | 5,541 | — |
| btag875 CLASP | 8,052 | — |
| btag890 HiCInterpolate | 7,110 | 16 |
| btag901 REMAG | 6,097 | — |
| **median** | **~5,650** | |
| **mycoamr** | **6,104** | **10** |

Word counts are from the PMC full-text XML body; page counts are from the
published PDFs where seen.

**Every published Original Paper exceeds 7 typeset pages, by 14% to 129%.**
None was returned by the Editorial Office. The "43% over, past the
desk-return threshold" conclusion in the entry above is therefore wrong, and
the mechanism is already recorded further up this file: OUP states that the
template "cannot be used to estimate exactly how many published pages your
final typeset article will be." The 7 pages is a *submission-template*
measure, not the typeset length, and our 10 pages is a tectonic render of the
template rather than OUP's own typesetting.

**On words, which is the measure that compares across both, we are inside the
distribution.** At 6,104 we sit above the median but below CLASP (8,052) and
HiCInterpolate (7,110); five of eight are shorter than us. There is no
evidence here that our length triggers a desk return.

What stands from the earlier entry: the verbatim quotations, the 20%
enforcement sentence, the absence of any figure/table/reference cap, and the
warning not to import Bioinformatics Advances' 6-figure/6-table numbers. What
does not stand: the claim that we are past a desk-return threshold, and the
instruction to cut to 7 typeset pages.

# What would make this strongest

A standing record of where `mycoamr` is and what is actually load-bearing
from here. ROADMAP.md is the engineering checklist; this is the argument for
why the work matters and what is still missing from that argument.

Last updated 10 December 2026.

---

## 1. Where it stands today

**Built and verified**

- A working library: 472 tests, `mypy` and `ruff` clean, four species panels
  (*C. albicans*, *A. fumigatus*, *C. auris*, *N. glabratus*), 40,398
  FungAMR records indexed, CGD identifier resolution, SnpEff/VEP/bcftools
  annotation formats.
- Zygosity, LOH scanning, and cis/trans compound heterozygosity, each able
  to refuse with a stated reason rather than guess.
- Run end to end on real sequencing data from raw reads, twice, and it
  **reproduced a published LOH finding** — chr3R loss of heterozygosity with
  a homozygous MRR1 mutation inside the tract, in a resistant isolate from
  Ford et al. 2015, with ERG11 and TAC1 correctly outside any tract as the
  negative control.
- Finding bugs the tests had missed, including an LOH statistic that could
  never fire on a real VCF, and a substring rule that would have discarded
  `Cytochrome b`.

**Not done**

- **Nothing is published.** No GitHub repository, no PyPI release, no DOI,
  no users. The `[project.urls]` entry points at a repository that does not
  exist.
- Two of the three novel components are unbuilt (see §3).
- Validated on two isolates, which is enough to show the method works and
  not enough to support a claim about biology.

---

## 2. The honest gap

The library is careful engineering of known biology. "First importable
Python package for fungal AMR" is true, and it is a **packaging** claim, not
a scientific one. A reviewer can agree with it and still ask what was
discovered.

Two separate things would change that, and they need different work:

| Goal | What it needs | Why |
|---|---|---|
| **Novel** — a defensible first | A measured result nobody has published | A tool is infrastructure; a finding is a contribution |
| **Strong CV** — credit that is hers | Published, used, citable | Stars, issues from strangers, a DOI to cite |

Neither substitutes for the other. The second is cheap and nothing has been
done on it. The first is the real work.

---

## 3. The novel claim: three components

The unifying question the library is built to answer is **how protected is
the remaining wild-type copy?** Nothing else does this.

1. **Cis/trans compound heterozygosity — DONE.** Two heterozygous
   mutations in one gene are buffered if they sit in cis (one intact copy
   remains) and functionally homozygous if in trans (none does), though
   every call reads "heterozygous". The library resolves this from phase and
   says plainly when phase is absent.

2. **LOH proximity scoring — NOT BUILT.** A heterozygous resistance
   mutation sitting just inside, or just outside, an LOH tract boundary is
   not equally at risk of becoming homozygous. Distance to the nearest tract
   edge, and the local LOH rate, are computable from what the library
   already has. No tool reports this.

3. **An LOH-prone atlas — NOT BUILT.** 3,317 public *C. albicans* WGS runs
   exist on ENA; 2,031 are paired and in a workable size band, across 508
   studies. Scanning them all would produce a map of which genomic regions
   lose heterozygosity recurrently, and therefore which resistance genes are
   most exposed. **This is the component that is a resource nobody has.**

---

## 4. The single strongest addition

**Measure the buffering thesis, instead of asserting it.**

> **Design settled, 10 December 2026.** The feasibility question in this
> section has been answered, and the answer changed the design. See §4a.

The whole package rests on the claim that a heterozygous resistance mutation
is buffered by its wild-type homologue. The literature states this. Nobody
has measured, across many isolates with recorded MICs, whether heterozygous
resistance mutations are actually associated with lower MIC than the same
mutations homozygous.

That is:

- a first, and a narrow, checkable one;
- exactly what this library computes, so the library becomes the instrument
  of a finding rather than a convenience;
- answerable from public data, with no wet lab;
- a result that survives being wrong — if zygosity turns out not to predict
  MIC, that is also publishable and still makes the tool the thing that
  settled it.

What it needs: isolates with both sequencing data and MIC values. FungAMR
records MICs, and Ford et al., Scott et al. and other studies publish MICs
alongside deposited reads. The binding constraint is how many isolates can
be matched to both, which is the first thing to find out, and it is a
database question rather than a compute one.

**Do this before components 2 and 3.** It is the claim; they are support.

---

## 4a. The design, now that the data is known

### What the data actually allows

Two routes were sized against the real archives.

**The FungAMR route is too thin.** FungAMR holds 31,300 rows with a numeric
MIC and 6,031 that also carry a strain identifier, 1,093 of them
*C. albicans* across 49 papers and 290 distinct strains. Joined against all
4,729 *C. albicans* WGS runs on ENA, only 30 strains matched — and **1,259
of the archive's runs are SC5314**, the reference strain, so excluding it the
route yields roughly 29 isolates and 38 runs. Many of the 49 papers predate
routine whole-genome sequencing and only ever Sanger-sequenced ERG11. Not a
cohort.

**The study route works, because the archive carries the paper's own
labels.** Ford et al. 2015 is PRJNA257929, and each run's `strain` field
holds the isolate number used in the paper (1002, 3795, …), so runs join to
published MICs directly. Ford contributes 43 isolates from 11 patients;
Scott et al. 2026 contributes 101 isolates from 55 patients, 19 of them with
serial isolates. Together that is about 144 isolates and **roughly 30
patients with a clonal series and recorded MICs**.

### The design this makes possible, which is better than the original

The original plan was cross-sectional: compare MICs of heterozygous against
homozygous carriers of the same mutation. That design is confounded by
strain background, and *C. albicans* strain backgrounds differ enormously in
baseline susceptibility.

**Use the serial isolates instead.** Within one patient the isolates are
clonal, so for each consecutive pair ask two questions the library already
answers:

1. Did a resistance mutation change zygosity — heterozygous to homozygous,
   whether by loss of heterozygosity or by a second hit?
2. Did the MIC rise across that same interval?

If buffering is real, the zygosity transitions and the MIC rises should
coincide. Strain background is held constant **by the design**, not by
statistical adjustment, because both isolates came from the same patient and
the same lineage.

This is stronger than the original design on every axis: it controls the
largest confounder structurally, it uses a paired test rather than a
between-group comparison, and it asks about a *transition* rather than a
state, which is what the buffering claim is actually about.

### Why it is novel

Ford et al. report chr3R loss of heterozygosity and a homozygous MRR1
mutation in a resistant isolate. Scott et al. report aneuploidy, polyploidy
and LOH distinguishing serial isolates, and a heterozygous ERG251 variant
driving tolerance. **Neither asks whether the zygosity transition predicts
the MIC change across a cohort.** That question needs an instrument that
computes zygosity, LOH and compound-heterozygote phase uniformly over many
genomes — which is what this library is, and why nobody has asked it.

### What makes it hold either way

- If transitions and MIC rises coincide, the buffering thesis is measured
  rather than asserted, and the library is the instrument that measured it.
- If they do not, that is a more interesting result: it would mean zygosity
  is not the mechanism the field assumes, and the same instrument settles
  it.
- If the cohort proves too small for significance, the honest output is a
  method paper with an effect-size estimate and a power calculation saying
  what cohort would settle it — which is still a contribution, and is how
  the next grant gets written.

### The three predictions, registered before looking

Written down now so the analysis cannot be steered afterwards.

1. **Zygosity transition tracks MIC rise.** Among serial pairs, those where
   a resistance mutation became homozygous show larger MIC increases than
   those where it did not.
2. **Trans compound heterozygotes behave like homozygotes.** Two
   heterozygous mutations in trans leave no wild-type copy, so their MICs
   should resemble homozygous carriers, not heterozygous ones. This is the
   library's own novel capability making a falsifiable prediction, and no
   existing tool can even identify these cases.
3. **LOH tracts containing resistance genes are enriched** in isolates whose
   MIC rose, relative to tracts elsewhere in the same genomes — the genome
   itself providing the internal control.

### The cohort has an internal negative control

Of the five Ford patients whose MICs are transcribed so far, four show the
MIC rising across the series and one does not:

| patient | isolates | fluconazole MIC (µg/mL) | change |
|---|---|---|---|
| 9 | 1002, 3795 | 0.125 → 128 | 1024-fold |
| 14 | 2440, 580, 2501 | 1.5, 1.5 → 96 | 64-fold |
| 16 | 3107, 3119, 3120 | 4 → 96, 96 | 24-fold |
| 59 | 3917, 4617, 4639 | 2 → 64, 128 | 64-fold |
| **42** | **3731, 3733** | **256 → 256** | **none** |

Patient 42 is the control the design needs, and it comes from the same
cohort under the same conditions: a clonal series with no MIC change.
Prediction 1 therefore sharpens into something falsifiable in a single
figure — patients 9, 14, 16 and 59 should show a resistance mutation
becoming homozygous, and patient 42 should not. If patient 42 shows the same
zygosity transitions as the others, the thesis is wrong, and that is worth
knowing.

**The cohort is a gradient, which allows a stronger test.** Ford's Table 1
is now fully transcribed: 37 of 42 runs carry a verified MIC across 10
patients with serial isolates, and the fold-changes run 1x, 2x, 3x, 6x, 16x,
24x, 64x, 64x, 384x, 1024x. So the analysis need not split patients into two
groups at an arbitrary threshold — it can rank-correlate MIC fold-change
against the number of zygosity transitions across all 10 patients, which is
both more powerful and free of a threshold choice.

Patient 42 remains the cleanest single contrast (1x against patient 9's
1024x), and patients 30, 7 and 43 (2x, 3x, 6x) give three further
low-movement series rather than one.

Manifest: `data/ford2015_cohort.tsv`, with provenance columns recording the
five MICs that are blank in the source, the inferred `TWTC` mapping for
patient 1, and the one isolate whose MIC drug is unstated. See
`data/README.md`.

### Cost

Roughly 150 isolates at about 20 minutes each of download, alignment and
calling: a few days of wall-clock compute, unattended, no wet lab, no data
anyone has to grant access to. The analysis itself is a day once the VCFs
exist. The MICs must be transcribed from the two papers' tables by hand,
which is the only genuinely manual step.

---

## 5. Publishing, which costs nothing

All free. None done. In order:

1. **GitHub repository** — public, so the URL in `pyproject.toml` resolves.
2. **Zenodo DOI** — one switch once GitHub exists; makes it citable.
3. **PyPI release** — makes `pip install mycoamr` real. The thing that
   converts "I wrote a library" into "people can use it".
4. **Bioconda recipe** — how this field actually installs software.
5. **A thin R wrapper** via `reticulate` — roughly doubles the audience in
   clinical mycology, which skews R.
6. **JOSS** — a short software paper, reviewed on the code rather than on
   novelty. Citable, and not "another paper" in the sense of a results
   paper.

Items 1–3 are an afternoon and are the difference between a private folder
and a package with users.

---

## 6. Remaining risks, stated plainly

- **No users is the real risk**, not being scooped. An unpublished library
  cannot accumulate the evidence that makes it count on a CV.
- **Aneuploidy and copy number are not modelled.** For *C. neoformans* that
  is more than half of FungAMR's content for the species. Fine as a stated
  limit; a problem if a claim is made about those organisms.
- **Tolerance is not modelled**, only resistance. Scott et al. show a
  heterozygous ERG251 variant driving azole *tolerance*, which is adjacent
  to this package's thesis and currently outside it.
- **Phase is usually absent.** Short reads reach only as far as the
  fragment length, so component 1 often cannot resolve what it is built to
  resolve. Honest, and a ceiling on how often it applies.
- **A single reference is a single haplotype.** Mapping SC5314 reads to the
  SC5314 reference forces every variant onto one homologue, so a cis result
  there is an artefact of the design, not a finding. Clinical isolates
  against a reference they did not come from avoid this.

---

## 7. Order of work

1. Finish the paired comparison in flight — the progenitor/descendant
   control that separates strain background from acquired LOH.
2. Publish: GitHub, Zenodo, PyPI. Cheap, and everything else compounds on it.
3. Find out how many public isolates have both reads and an MIC. This
   decides whether §4 is feasible, and it is a day of database work.
4. If feasible, measure the buffering thesis. This is the contribution.
5. LOH proximity scoring, then the atlas.
6. R wrapper, Bioconda, JOSS.

Steps 2 and 3 are independent of each other and of step 1.

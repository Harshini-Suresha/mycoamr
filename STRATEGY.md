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

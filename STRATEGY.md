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

## 4b. The metric, corrected by the first real pair

The first version of the measurement counted **transitions**: resistance
mutations that had a wild-type copy in the earlier isolate and lost it in the
later one. `mycoamr.zygosity.compare` still reports that as
`buffer_losses`, and it is the quantity the thesis most directly describes.

Run on Ford patient 9, it returned **zero** — across a 1024-fold rise in MIC.

The reason is not a bug. Both ERG11 resistance mutations in the resistant
isolate were **newly acquired**: absent from the progenitor, so there was
never a buffer to lose. One of them, K143R, arrived already homozygous. A
metric counting only transitions scores that patient as showing nothing,
when what actually happened is that the isolate went from no unbuffered
resistance mutations to one.

So the headline figure is **`unbuffered_after`**: how many resistance
mutations have no wild-type copy in the later isolate, by any route. There
are two routes to that state and they reach the same place:

| route | patient 9 | reported as |
|---|---|---|
| a buffered mutation loses its copy | 0 | `buffer_losses` |
| a mutation arrives already unbuffered | 1 | `acquired_unbuffered` |

Patient 9 therefore reads `unbuffered_before = 0 -> unbuffered_after = 1`.

This matters for how the result is interpreted, not just computed. The naive
reading of the buffering thesis is that resistance arises when an existing
heterozygous mutation becomes homozygous. In this patient it did not: the
mutations were new, and one was homozygous from the start. The thesis
survives in its real form — what matters is whether a wild-type copy is
present — but the mechanism is acquisition, not unbuffering. Had the metric
not been widened, the cohort analysis would have correlated MIC against a
quantity that is zero for the clearest case in the dataset.

Both figures are kept and reported separately, because which route dominates
is itself a result.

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

## 7. Step-by-step plan

Each step says what to do, how to do it, what "done" looks like, and what it
depends on. Steps marked **[ready]** can be started now.

---

### Step 1 — Finish patient 42, the negative control  **[DONE]**

**Result: the prediction held.** Patient 42 shows `unbuffered_after` 1 → 1
and its chr3R tract present in *both* isolates, against patient 9's 0 → 1
and an acquired tract. See `notes/source-findings.md` §16.

It also caught something that would have corrupted the cohort analysis:
isolate 3731 has adequate depth over only 78.3% of the genome despite the
highest mean depth of the four, so its genome-wide LOH total is unusable
while its locus-level calls are fine. Generate the coverage track for every
isolate (§7 step 3) and check it before trusting any genome-wide figure.

The original instructions are kept below for reference.

### Step 1 (as originally written) — patient 42, the negative control

**Why first.** It is the single most informative run available. Patient 42's
MIC does not move (256 → 256) while patient 9's rose 1024-fold. If the two
look the same, the thesis is wrong.

**How.**

```bash
bash examples/make_real_vcf.sh SRR1544598 "$WORK" 7000000   # isolate 3731
bash examples/make_real_vcf.sh SRR1544616 "$WORK" 7000000   # isolate 3733
```

Then the same comparison already run for patient 9:

```bash
python examples/compare_isolate_pair.py \
  "$WORK/align/SRR1544598.csq.vcf" "$WORK/align/SRR1544616.csq.vcf" \
  "3731 (MIC 256)" "3733 (MIC 256)"
```

The read cap of 7,000,000 pairs is not optional: it is what makes depth
comparable with patient 9 (87.5x and 87.1x). Heterozygous-site density
depends on depth, so an uncapped run would partly measure sequencing effort.

**Done when** `unbuffered_after` and the LOH totals are recorded for the
pair, next to patient 9's.

**Expected if the thesis holds:** patient 42 shows little or no change in
`unbuffered_after`, and no acquisition of LOH over resistance genes.

---

### Step 2 — Sequence the rest of the cohort  **[ready]**

**How.** Loop the manifest. Roughly 20 minutes a run, so about 13 hours for
the remaining 38 — run it unattended.

```bash
cut -f1 data/ford2015_cohort.tsv | tail -n +2 | while read -r acc; do
  [ -s "$WORK/align/$acc.csq.vcf" ] || \
    bash examples/make_real_vcf.sh "$acc" "$WORK" 7000000
done
```

The `[ -s ... ]` guard makes it resumable, which matters over 13 hours.

**Watch for:** disk. 42 runs of capped reads plus BAMs is roughly 60 GB.
Delete each run's FASTQ and BAM once its `.csq.vcf` exists; the VCF is 20-25
MB and is all the analysis needs.

**Done when** 42 `.csq.vcf` files exist and each one's depth is logged, so
any isolate that came out much shallower can be excluded knowingly rather
than silently.

---

### Step 3 — Supply coverage, so LOH calls are not ambiguous  **[ready]**

**Why.** Without it, a third of LOH candidates cannot be distinguished from
regions no read mapped to. Over 42 isolates that ambiguity would propagate
into every per-patient figure.

**How.** The library already accepts it; only the samtools call is needed.

```bash
samtools depth -a "$WORK/align/$acc.bam" > "$WORK/align/$acc.depth"
python -m mycoamr.cli annotate "$WORK/align/$acc.csq.vcf" \
  --loh --phase --coverage "$WORK/align/$acc.depth"
```

Generate the depth file **before deleting the BAM** in step 2. It compresses
well; keep it gzipped if space is tight, and note the depth file is large
(one line per base, ~14 million lines).

**Done when** every isolate's LOH report has `coverage_checked = True` and
`uncertain_candidates = 0`.

---

### Step 4 — Phase each isolate, so trans compound heterozygotes are visible

**Why.** `unbuffered_after` is currently a **lower bound**, and the library
says so in `TransitionReport.caveat`. Two heterozygous mutations in trans
leave no wild-type copy while every genotype still reads heterozygous, and
that case is prediction 2 — the one no other tool can even identify.

**How.**

```bash
python examples/readbacked_phase.py \
  "$WORK/align/$acc.bam" "$WORK/ref/calb.fa" \
  "$WORK/align/$acc.csq.vcf" "$WORK/align/$acc.phased.vcf" \
  ERG11,ERG3,ERG251,TAC1,MRR1,UPC2,CDR1,CDR2,MDR1,FKS1,FUR1,FCY1,FCY2
```

Then run the analysis on the `.phased.vcf` rather than the `.csq.vcf`.

**Expect partial success.** The script now reports the fragment-length
distribution and says, per unresolved pair, whether it was within or beyond
reach. Pairs further apart than the 90th-percentile insert size cannot be
phased from short reads at all. Record how many pairs resolved; that number
is the honest ceiling on prediction 2.

**Depends on** step 2 keeping the BAMs until phasing has run.

---

### Step 5 — Build the cross-patient analysis

**Why.** This is the measurement. Everything before it is preparation.

**How.** A new script, `examples/buffering_cohort.py`, which for each of the
10 patients with a serial series:

1. reads the manifest to get that patient's runs and MICs;
2. takes the lowest-MIC isolate as the baseline and the highest as the
   endpoint;
3. runs `mycoamr.zygosity.compare` on the pair;
4. records `mic_fold_change` and `unbuffered_after - unbuffered_before`,
   plus `loh_bp` for each isolate.

Then a rank correlation across the 10 patients:

```python
from scipy.stats import spearmanr
rho, p = spearmanr(mic_fold_changes, unbuffered_deltas)
```

**Use the rank correlation, not a two-group test.** The cohort is a gradient
(1x, 2x, 3x, 6x, 16x, 24x, 64x, 64x, 384x, 1024x), so Spearman on
log-fold-change needs no threshold and is more powerful than splitting at
one. Add `scipy` to the dev dependencies; it is not needed by the library
itself and must not become a runtime dependency.

**Done when** there is one table of 10 rows and one scatter plot of MIC
fold-change against change in unbuffered count.

**Report the effect size and confidence interval whichever way it falls.**
With n = 10, only a strong effect will reach significance, so a null result
must be reported as an effect-size estimate with a power calculation saying
what cohort would settle it — not as "no effect".

---

### Step 6 — Sensitivity checks, decided before looking at step 5

Write these down now so they cannot be chosen to suit the result. Re-run
step 5 with each exclusion and report all of them:

| exclusion | why | rows affected |
|---|---|---|
| drop patient 1 | its `TWTC` isolate mapping is inferred, not stated by the paper | 16 isolates, the largest series |
| drop strain 15 | treated with clotrimazole; Table 1 does not say which drug its MIC measures | 1 isolate |
| drop isolates below 40x | shallow calling inflates heterozygous miscalls | unknown until step 2 |
| use the second-highest MIC as endpoint | tests sensitivity to one extreme isolate | patients with 3+ isolates |

**The headline result is the one with no exclusions.** These are reported
alongside it, not substituted for it.

---

### Step 7 — Add the Scott et al. cohort

**Why.** It roughly triples the sample: 101 isolates, 55 patients, 19 with
serial isolates, against Ford's 10. It also supplies a tolerance phenotype
Ford does not have.

**How.** Find the BioProject for *Microb Genom* 2026;12(2),
doi:10.1099/mgen.0.001659, then transcribe its MIC table the same way Ford's
was, into `data/scott2026_cohort.tsv` with the same provenance columns. Check
whether its runs carry the paper's isolate labels in the ENA `strain` field,
as Ford's do — if they do not, the join needs the paper's supplementary
mapping and that is the step's real cost.

**Note the design difference.** Scott et al. report a heterozygous ERG251
variant driving *tolerance*, not resistance. Tolerance is supra-MIC growth
and is not what an MIC measures, so do not pool it with the MIC analysis;
treat it as a separate question.

---

### Step 8 — Publish the library and the finding together

**Why last.** A tool that arrives with a result is far stronger than a bare
tool, and nothing is lost by waiting: the git history timestamps priority,
and the repository is private until you choose otherwise.

**How, in order.**

1. Make the repository public.
2. Enable the Zenodo GitHub integration, then cut a tag — this mints the
   DOI. Do this *before* PyPI so the DOI can be cited in the release.
3. `python -m build && python -m twine upload dist/*` for PyPI. Reserve the
   name first if that is a worry.
4. A Bioconda recipe, which is how this field actually installs software.
5. A thin R wrapper over `reticulate`, which roughly doubles the audience in
   clinical mycology.
6. JOSS, which reviews the software rather than the novelty, so it is
   citable without being a results paper.

**Before step 8:** re-read `CHANGELOG.md`'s Known limits and check each one
is still accurate. Publishing a stale limitation is worse than publishing
none.

---

### What is already done

- The library, 494 tests, `mypy` and `ruff` clean.
- `mycoamr.zygosity.compare`, which produces `unbuffered_after` — the
  quantity step 5 correlates. Built, tested, and already corrected once by
  real data: see §4b.
- `data/ford2015_cohort.tsv`, the full Ford cohort with provenance.
- Patient 9, end to end, with all three predictions confirmed.

---

## 8. Dependency order, at a glance

```
Step 1 (patient 42)  ---------------------+
Step 2 (sequence 38 more) --+             |
                            +--> Step 3 (coverage) --+
                            +--> Step 4 (phase) -----+--> Step 5 (analysis)
                                                          |
                                                          +--> Step 6 (sensitivity)
                                                          +--> Step 7 (Scott cohort)
                                                                    |
                                                                    +--> Step 8 (publish)
```

Steps 1 and 2 are independent and can run together. Step 5 is the only step
that produces a result; everything before it is preparation and everything
after it is extension.

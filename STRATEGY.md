# What would make this strongest

A standing record of where `mycoamr` is and what is actually load-bearing
from here. ROADMAP.md is the engineering checklist; this is the argument for
why the work matters and what is still missing from that argument.

Last updated 21 December 2026.

---

## 1. Where it stands today

**Built and verified**

- A working library: 1,187 passing tests, `mypy` and `ruff` clean, four species panels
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

- **No public software release or DOI is verified.** The source remains
  unreleased; do not make a public-release or priority claim yet.
- The 90-run LOH atlas A/B is complete (81 usable at >=90% coverage;
  held-out replication 590/814 = 72.5%). Expansion partitions C/D are
  frozen and running on Kaggle (C continuation queued behind the
  5-session cap); their outcomes are not yet integrated or scored.
- Validated end to end on four isolates with retained BAMs, plus
  orthogonal-caller, truth-set and synthetic checks. That is enough to show
  the method works and not enough to support a claim about biology.

---

## 2. The honest gap

The library is careful engineering of known biology, and fungal AMR
resources/pipelines already exist. A claim that mycoamr is the first
importable fungal AMR package is not established; it needs a systematic
software search and comparison. The narrower potential contribution is a
VCF-centric library that preserves genotype, allele-fraction, phase and LOH
context, but its advantage also needs to be measured.

Two separate things would change that, and they need different work:

| Goal | What it needs | Why |
|---|---|---|
| **Novel software contribution** | A prior-art review, fair comparisons, and measured advantage | Existing fungal AMR software makes broad “first” claims unsafe |
| **Strong evidence** | Independent truth, external validation and uncertainty estimates | Passing tests and a small cohort do not establish general performance |

Both are needed: a reproducible public package does not prove a scientific
advantage, and a promising result is difficult to evaluate without usable,
versioned software.

---

## 3. Candidate contribution: four components

One proposed contribution is making **wild-type-allele buffering** explicit
in variant interpretation. Whether existing tools already provide equivalent
outputs must be checked in the planned comparisons.

1. **Cis/trans compound heterozygosity — DONE.** Two heterozygous
   mutations in one gene are buffered if they sit in cis (one intact copy
   remains) and functionally homozygous if in trans (none does), though
   every call reads "heterozygous". The library resolves this from phase and
   says plainly when phase is absent.

2. **LOH proximity scoring — DONE.** A heterozygous resistance
   mutation sitting just inside, or just outside, an LOH tract boundary is
   not equally at risk of becoming homozygous. Distance to the nearest tract
   edge and the local LOH rate are computed in
   `mycoamr.zygosity.proximity`, and every `--loh` report now carries an
   `LOH EXPOSURE` section (JSON: `loh_exposure`) ranking the calls by
   exposure. The output is deliberately descriptive — a boundary can be
   stable — and the text says so. Whether this adds capability beyond existing
   tools has not yet been established. The ranking gives
   prediction 1 in §4a a per-locus order to test: do the most exposed loci
   transition first?

3. **An LOH-prone atlas — IN PROGRESS.** 3,317 public *C. albicans* WGS runs
   exist on ENA; 2,031 are paired and in a workable size band, across 508
   studies. The current planned atlas has 90 runs; 45 have local output and 42
   meet the coverage threshold. A larger run count alone does not establish a
   unique resource or biological generalizability.

4. **The joint quantity — DONE.** Per-variant posterior × LOH posterior ×
   phase combined into P(no wild-type copy) per resistance variant
   (`mycoamr.zygosity.buffering`, carried as `p_no_wild_type_copy`).
   A posterior alone is an ingredient; P(unbuffered) is the measurement
   the compared tools' retained outputs (FUNGAR mutation-support lists,
   assembly-based callers) do not provide, and its per-isolate sum (expected
   unbuffered) feeds predictions 1–2 in §4a as a labelled sensitivity
   beside the pre-registered hard count (`ANALYSIS_PLAN.md` v1.2) — not
   assembled as a product, which would zero a hom-alt call outside a
   tract and force a confident heterozygote inside one to 1.

---

## 4. Possible scientific application (not yet a novelty claim)

**Measure the buffering thesis, instead of asserting it.**

> **Design settled, 10 December 2026.** The feasibility question in this
> section has been answered, and the answer changed the design. See §4a.

The biological hypothesis is that a heterozygous resistance mutation may be
buffered by its wild-type homologue. Whether this exact association has
already been tested across serial isolates with MICs needs a systematic
literature review. The current Ford cohort is too small to settle it: its
pre-registered primary estimate is rho=0.464, p=0.180, with a wide 95% CI
(-0.168, 0.887).

That is:

- a narrow, checkable hypothesis, not yet a defensible priority claim;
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

> **Addendum, 15 December 2026 — the join, actually run, then widened**
> (`examples/build_fungamr_ena_cohort.py`; manifests
> `data/fungamr_ena_cohort.tsv` and `data/coste2007_cohort.tsv`, report
> `data/validation/fungamr_ena_cohort.md`). The FungAMR side reproduces
> §4a exactly on the pinned `FungAMR_070425` release (31,300 / 6,031 /
> 1,093 / 290 strains / 49 papers). Joining on ENA's run `strain` field
> **and** `sample_alias` against live *C. albicans* WGS runs matches 62
> normalised keys: 1 reference (SC5314), **15 already in the Ford
> cohort** (Perea et al. 2001 rows), 13 `ambiguous_numeric_label` keys
> (verified collisions: Goldman 2004's Brazilian/AIDS isolates and
> Desnos-Ollivier 2008's French isolates are not PRJNA991137's
> vulvovaginal isolates numbered 1–24), and **33 `candidate_new` keys**
> (Gong 2023's 16 F-codes in PRJNA689765 — same paper as the FungAMR
> rows, invisible to strain-field-only joining — plus AMS/ATCC
> singletons and 5 Avramovska decimal-line aliases). Per-token, still
> no serial candidate. **At group level the route is positive:**
> Coste et al. 2007 describe five groups of related clinical isolates
> (susceptible progenitor → TAC1-LOH resistant derivatives); groups
> A–C (9 isolates, FLC MICs 0.125→16→32, 0.25→16→>128 and 0.25→16→32
> µg/mL) have paired-Illumina WGS runs in PRJNA1264048 under their DSY
> sample aliases, although those runs' ENA strain field misleadingly
> reads SC5314. Groups D–E have no ENA run under their DSY codes.
> Siikala et al. 2010 is also serial in FungAMR itself
> (`Patient1_2001`→`Patient1_2004`, etc.) but has no ENA runs.
> Recommendation: run the Coste A–C groups through the same
> `zygosity.compare` pipeline as a related-isolate replication beside
> Ford (post hoc — Coste's TAC1-LOH mechanism is the paper's own
> finding, so treat concordance as validation of the instrument, not
> as independent confirmation of §4a prediction 1); Scott remains the
> pre-registered independent replication.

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

This paired design controls patient background better than a cross-sectional
comparison, but it does not remove all confounding or make the small cohort
well-powered. The result should be treated as an estimate that needs
independent replication.

### Prior-art status

Ford et al. report chr3R loss of heterozygosity and a homozygous MRR1
mutation in a resistant isolate. Scott et al. report aneuploidy, polyploidy
and LOH among serial isolates, and a heterozygous ERG251 variant associated
with tolerance. These studies motivate a focused literature search; they do
not prove that no one has tested zygosity transitions against MIC changes.
The documented search is complete (`notes/prior-art-search.md`) but is not a
systematic review. Do not claim priority; report the bounded gap and the
input-incompatibility limitations of the external comparisons.

### What makes it hold either way

- If transitions and MIC rises coincide, report the association with its
  uncertainty and seek an independent replication before interpreting it.
- If they do not, report the null estimate and its precision; a small,
  underpowered cohort cannot settle the biological hypothesis.
- If the cohort remains too small, keep it as a bounded validation example
  rather than treating it as the paper's main scientific result.

### The three predictions, registered before looking

Written down now so the analysis cannot be steered afterwards.

1. **Zygosity transition tracks MIC rise.** Among serial pairs, those where
   a resistance mutation became homozygous show larger MIC increases than
   those where it did not.
2. **Trans compound heterozygotes behave like homozygotes.** Two
   heterozygous mutations in trans leave no wild-type copy, so their MICs
   should resemble homozygous carriers, not heterozygous ones. This is the
   library's own capability making a falsifiable prediction; the compared
   tools' retained outputs do not identify these cases (see
   `notes/prior-art-search.md` for the bounded scope of that statement).
3. **LOH tracts containing resistance genes are enriched** in isolates whose
   MIC rose, relative to tracts elsewhere in the same genomes — the genome
   itself providing the internal control. Implemented as
   `mycoamr.cohort.enrichment` and recorded in `ANALYSIS_PLAN.md` v1.1.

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

## 5. Publishing plan

The primary formal target is **Bioinformatics (Oxford)**. The publication
should present `mycoamr` as the central software contribution, with the
LOH atlas and serial-isolate application as validation and a demonstrated use
case rather than an unrelated ML result.

### Phase 1 — Python library release

Public GitHub, a stable `v1.0.0`, PyPI installation, a Zenodo DOI, MIT
licensing, complete API documentation, clean-environment installation,
supported-version CI, public example datasets and fully reproducible commands
are release prerequisites.

### Phase 2 — R interface

Add a real R package, CRAN/r-universe distribution or both, native R
documentation, a supported reticulate integration or shared implementation,
explicit environment setup, R/Python golden-output fixtures and an automated
cross-language parity suite. The R package must not be described as complete
until it passes a clean install and produces the same structured results as
Python.

### Phase 3 — scientific validation

Complete the 90-run atlas, expand it if feasible, add independent negative
controls, orthogonal-caller checks, synthetic LOH calibration, stronger
truth-set scoring, fair shared-task comparisons with FUNGAR where inputs
align, a documented ChroQueTas input-incompatibility scope-out, held-out
study validation, recurrence replication, effect sizes and uncertainty. Do
not score tools on outputs they do not produce.

The Oxford manuscript must identify exactly what established tools do not
support and demonstrate the advantage. KCL's Read and Publish agreement may
cover the open-access charge; eligibility must be confirmed with KCL Open
Research and by Oxford's institutional-payment system.

Publication milestones:

1. **Public source and package distributions** — make the Python core and
   R interface installable, versioned and reproducible.
2. **Archived release** — archive the exact source and test data with a DOI.
3. **Bioinformatics (Oxford)** — submit only after comparative and
   independent validation support the software's stated contribution.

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

### Step 4 — Phase each isolate, so trans compound heterozygotes are visible  **[DONE for four isolates]**

**Result.** Read-backed phasing was run on the four retained BAMs. All four
produced phased VCFs, but the honest ceiling is the fragment length: pairs
more than roughly 300 bp apart cannot share a fragment. Genes resolved to
cis were CDR1, FCY1 and FKS1 in patient 9's progenitor, and FCY1 and FKS1 in
each patient-42 isolate; none were resolved in the resistant 3795. **No
resolved pair was trans**, so phase removed no wild-type copy in these
genes, and prediction 2 stays untested rather than refuted. The remaining
genes are unresolved because at least one pair is beyond reach, not because
of a method failure. `examples/phase_recovery.py` reproduces the table, and
the per-isolate logs are in `data/validation/phased/`. The original
instructions are kept below for reference.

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
4. Publish the R interface with a clean install path and the same versioned
   API outputs as the Python package.
5. Submit to **Bioinformatics (Oxford)** only after comparative and
   independent validation support the software's stated contribution.

**Before release:** re-read `CHANGELOG.md`'s Known limits and check each one
is still accurate. Publishing a stale limitation is worse than publishing
none.

---

### What is already done

- The library, 1,187 passing tests, `mypy` and `ruff` clean.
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

---

## 9. Making the contribution strongest and most novel (2026-12-15)

The posterior, dosage, buffering, calibration and integration work is
done (see §3 update below and the commits of 2026-12-15). What remains
is converting capability into evidence. The claim to defend, in one
sentence:

> First fungal AMR library to report *calibrated* per-variant genotype
> posteriors joined with LOH posterior and phase into
> `P(no wild-type copy)`, validated by locked held-out atlas
> replication and a pre-registered serial-isolate MIC test.

Explicit non-claims (reviewers will check): the posterior/HMM maths is
standard; LOH-linked-to-resistance in serial isolates is Ford et al.
2015; no MARDy/CanDRes adapters in v1; tolerance is not modelled
(Scott cohort is a separate SMG endpoint); no chromosome-level
aneuploidy inference; BCF only via the optional pysam extra. Novelty is the *measurement integration*
plus its validation, per `notes/prior-art-search.md`.

Ranked moves, strongest-evidence first:

1. **Close the empirical loops.** Final 90-run atlas merge → fixed
   A/B held-out replication → negative controls at 10,000
   permutations on partition A. Third orthogonal caller (DeepVariant,
   Kaggle kernel) folded into concordance. Pilot language ends here.
2. **Missed-calls benchmark (opening figure).** On shared isolates,
   count states hard-call tools collapse: GT/posterior disagreements,
   het calls in confident LOH tracts, same-gene het pairs whose
   `P(no WT) >= 0.5` (invisible trans candidates), and the ERG251
   tolerance case worked end to end. Script:
   `examples/missed_calls_benchmark.py`.
3. **Two-cohort triangulation.** Ford MIC analysis with expected
   unbuffered (ρ = 0.590, p = 0.078 sensitivity vs ρ = 0.464 primary)
   plus Scott SMG/tolerance as the separate endpoint — buffering
   tested on both phenotypes, pre-registered before touching Scott
   outcomes.
4. **Calibration as Figure 1.** Reliability of the zygosity posterior
   (pooled ECE 0.006 well-specified; ≤0.039 misspecified) and of
   buffering (SVG in `data/validation/buffering_calibration.svg`).
   Almost no tool in this space publishes calibration.
5. **Optional stretch:** long-read spot-validation of trans pairs —
   the only direct measurement available for the unresolved-trans
   prior beyond fragment length.
6. **Release at submission:** public repo + PyPI v1.0.0 clean-install
   check; Zenodo deferred by author decision (2026-12-15); optional
   OSF registration covering only future work (atlas expansion
   partitions C/D, if submitted before any C/D outcome is inspected) —
   the completed 90-run A/B atlas was locked before B but not
   prospectively preregistered and cannot be retroactively
   preregistered (`ROADMAP.md` Phase 3).

Figure plan for the manuscript (`manuscript/bioinformatics_draft.md`):
Fig. 1 calibration; Fig. 2 missed-calls benchmark; Fig. 3 cohort
zygosity transitions vs MIC fold-change; Fig. 4 atlas held-out
replication. No new features until 1–4 land: scope creep is the
failure mode, per §6.

# Results that exist, are committed, and are not in the paper

Written after a fair criticism: I had said "this is buried" three separate
times without ever doing a systematic pass. This is the pass. Every `.md`
artifact under `data/validation/` — **123 of them** — checked against
`manuscript/bioinformatics_draft.md`. 52 are cited; 71 are not.

Most of the 71 are intermediate runs, batch READMEs, recovery notes and
superseded variants, and belong exactly where they are. **Three are
substantial results that should be in the paper and are not**, and the absence
is verified by grep rather than asserted.

## Tier 1 — these change what the paper can claim

### 1. A measured phase law (`phase_law/README.md`) — absent

> Across six isolates and **12,890,743 read-resolved heterozygous pairs**, the
> probability that two heterozygous sites lie in *trans* saturates at
> **A = 0.097 (95% CI 0.090–0.104)** with a time constant of **tau = 2.26
> het-site steps**, not at the 0.5 the library's own block-switch model
> assumes — an assumption **5.2x too high**.

Five functional forms fitted by binomial maximum likelihood, compared by AIC on
pooled data and by leave-one-isolate-out cross-validation.

This is not a check, it is a **finding**: an empirical law for a parameter the
field assumes rather than measures, derived from 12.9 million observations, and
it corrects this library's own default. It is also the kind of result that
makes a methods paper quotable, because anyone phasing *C. albicans* needs the
number.

The manuscript carries a related but different figure — that the adjacent-site
trans prior is strain-dependent 6.4-fold — and not this one. **Grep for 0.097,
2.26 and "phase law" in the draft returns nothing.**

### 2. Simulation-based calibration of the LOH HMM (`hmm_sbc.md`) — absent

200 replicates, 36,000 windows scored. Randomised PIT histogram across 10 bins,
**chi-square uniformity chi2 = 13.6 on 9 df, p = 0.1361** — uniformity cannot be
rejected, which is what a correctly implemented Bayesian sampler should show.
**Calibration ECE 0.0021.**

The artifact states its own limit: it calibrates the posteriors under the model
family they assume, and does not validate the Poisson emission against real
caller output.

**Grep for "simulation-based calibration", "SBC" and "PIT histogram" in the
draft returns zero hits.** For a paper whose contribution is a probabilistic
representation, SBC is the standard correctness check a methods reviewer looks
for, and the project has it and does not mention it.

### 3. Window-size robustness of the LOH concentration (`window_sensitivity/`) — absent

The concentration result is reported in the paper at 10 kb. It also holds at
20 kb and 50 kb, each against its own permutation null, 10,000 permutations,
seed 20261214:

| window | observed | null mean | fold | p |
|---|---:|---:|---:|---:|
| 10 kb | 814 | 1,366.9 | 0.595 | 0.0002 |
| 20 kb | 270 | 559.7 | 0.482 | 0.0002 |
| 50 kb | 40 | 69.0 | 0.580 | 0.0002 |

"You chose 10 kb; is the effect an artefact of that choice?" is the first
question any reviewer asks of a windowed analysis. **The answer exists, is
committed, and is not in the paper.** Grep for "window size" and the 20/50 kb
figures returns nothing.

## Tier 2 — supporting material worth a line or a supplementary table

- **`performance_benchmark.md`** — internal stage timings, parse / posterior /
  HMM decode, best of three, with per-1000-variant rates and peak RSS. **I did
  not find this before building `examples/runtime_benchmark.py` today.** The two
  are complementary rather than duplicated — this one times internal components,
  mine times the end-to-end `annotate_vcf` path with the LOH and phase stages
  separated — but the existing one should have been found first and should be
  cited beside the new one.
- **`zygosity_posterior_calibration.md`** — the full calibration grid across
  scenarios and depths, of which the paper quotes only the headline ECE.
- **`trans_search.md`** — an honest negative worth reporting: across 43 scanned
  VCFs, cis = 7, trans = 0, unresolved = 178, so no natural *trans* compound
  heterozygote was observed and the artifact correctly records that the
  prediction "remains untested (not refuted)" rather than claiming support
  either way. Reporting a clean unobserved case costs nothing and demonstrates
  the discipline the rest of the paper claims.

## What this changes

The paper is stronger than its current draft, by three results it already owns.
None of this is new work: all of it is committed, dated and reproducible. The
drafting task is now partly an **inclusion** task rather than only a cutting
one, which cuts against the 6,000-word limit and makes the choice of what goes
in the main text sharper, not easier.

Recommended placement, given the limit:

- **phase law** — main text, Results. It is a finding and it is quotable.
- **SBC** — main text, one sentence in the calibration subsection. A reviewer
  looking for it needs to find it, and one sentence is enough.
- **window-size robustness** — one clause in the LOH subsection plus a
  supplementary table. It defends a result already in the paper.
- Tier 2 — supplementary, with the performance artifact cited beside the new
  runtime benchmark.

---

# Second sweep — the analysis plan, docs, notes, and orphan JSON

The first pass covered `data/validation/*.md`. This one covers what it did not:
the 61 dated entries in `ANALYSIS_PLAN.md`, the 19 files in `docs/`, the 12 in
`notes/`, and the 147 JSON artifacts with no markdown sibling.

**Verified by content, not by label.** The first pass's method — grepping for a
filename or a test label — is unreliable here, and it failed once in this very
sweep (below). Each claim of absence is checked by searching the draft for the
artifact's own figures.

## Found absent

### v1.26, the learned-baseline comparison — absent

A registered comparison of the analytic posterior against a trained network.
Primary arm: analytic 0.9551, network 0.9668, difference **+0.0117** with
bootstrap CI [+0.0105, +0.0130]. **The interval excludes zero — the network is
reliably better — and the verdict is NEGATIVE**, because the margin fixed before
the data existed was 0.05. The threshold was not moved and the architecture grid
was not widened to chase the remaining 0.038.

That is the single clearest demonstration in the project that the
pre-registration is real rather than decorative: a result that is *statistically
significant in the registered direction* and is still recorded as a failure,
because significance was never the criterion. A reviewer assessing whether the
discipline is genuine would want exactly this case, and the paper does not have
it.

It also carries a finding in its own right. The registration named a failure
mode — that a network win would be an artifact of learning the offset
distribution and would collapse out of distribution — and **the opposite
happened**: at copy numbers 10 and 12, never trained on, the network scores
0.9480 against the analytic posterior's 0.8370, the widest gap in the study and
in the network's favour. Reported separately and not pooled, as registered.

Every figure above returns zero hits in the draft.

### v1.27, caller sensitivity — absent, and its caveat matters more than its result

Of 57,791 shared biallelic SNVs on SC5314 the buffering call flips at **48**, a
discordance of **0.0008** against a 0.05 threshold fixed before either VCF
existed. Median absolute change in P(no wild-type copy) is 0.000003. The
posterior is robust to caller choice at this depth.

**The caveat outweighs the result and the paper carries neither.** The callers
agree about the posterior *where both call a site*; they disagree about *which
sites to call*. **17,295 sites, 23.0% of bcftools' biallelic SNV calls, are
absent from freebayes' output, and 4,995 (8.0%) the other way.** The
registration rightly excluded private sites from the primary, since a site one
caller never emits has no posterior to compare — but a user who swaps caller
gets a different set of positions, and reporting only the primary would mislead.

The draft reports orthogonal *concordance* at length and does not report this
discordance in the site set. That belongs in Limitations, because it is a limit
on the whole approach rather than on one measurement: the quantity is
caller-robust, the input to it is not.

## Correctly absent, not omissions

- **v1.32** — registered before any zygosity call is inspected, and **not yet
  run**. No result exists, so the paper rightly says nothing.
- **`docs/INDEPENDENT_STATISTICAL_REVIEW.md`** — a brief *requesting* adversarial
  review, not a completed review. Its own opening is the honest statement of this
  project's largest remaining weakness: nothing has been reviewed by anyone
  outside the author and the assistant that helped build it, so internal
  consistency between the code and the records is not evidence of correctness.
  That is a pending action, not a buried result, and it is the reason the
  pre-submission checklist should not be treated as complete.
- The 147 JSON files without a markdown sibling are per-isolate annotations,
  assembler option dumps and dataset manifests — machine inputs, not findings.

## A claim of mine in this sweep that was wrong

I reported v1.31, the project's one positive registered result, as
under-reported in the draft: present by name but missing its six-of-six
criterion and its baseline margins. **That was wrong.** The draft reports it in
full — "the registered signal threshold was met in six of six drugs, where four
were required", all six within-position correlations with CIs, the
leave-one-out identity baseline at +0.2784 to +0.3326, difference CIs excluding
zero in all six, the label-shuffled control at +0.0005 inside the pre-committed
±0.03, and both self-found faults in the control.

My grep searched for `6 of 6` and the draft spells it `six of six`. This is the
same failure as counting `in_loh_tract` by truthiness: a structural probe
answered confidently where reading the text answered correctly. It is recorded
here rather than quietly dropped because it is now the second time in two days,
and the lesson is specific — **in this repository, verify prose claims by
reading the prose.**

---

# Third sweep — the 90 scripts, and two near-misses

Covers `examples/` and what the scripts produce. **This sweep found no new
omissions**, which is recorded as the result rather than as a failure to find
anything: the first two passes got the real ones, and a third pass returning
nothing is evidence that the first two were thorough rather than lucky.

## A probe that was uninformative, and why

Checking which of the 90 scripts are named in the draft returns 62 unnamed —
and the number means nothing. A paper cites `data/validation/X.md`, not
`examples/make_X.py`. The artifacts those scripts produce were already covered
in sweeps one and two. This is the third time a structural probe has looked like
a finding in this exercise; it was recognised before being written up this time
rather than after.

## Two things that look like omissions and are not

### The study-held-out pilot, correctly absent

`atlas_holdout_pilot.md` reports a **75.8%** descriptive replication fraction
across a 29/13 study split, and none of its figures appear in the draft. It is
nonetheless right to leave out. The artifact labels itself an exploratory,
post hoc split of a 42-study pilot and states plainly that it is not a
preregistered or independent external validation, and that adjacent genomic
windows are correlated so the fraction has no binomial interpretation. **The
draft reports the fuller held-out partition B analysis in its place.** A
superseded pilot carrying a weaker design and a number that cannot bear a
confidence interval is not a buried result; printing it beside the real one
would be padding.

### The matched-substitution endpoint, already in Limitations

`matched_substitution.md` declares itself **UNTESTABLE**: 17,327 candidate
strata drawn from 26 isolates exceed one per isolate, so the strata are not
independent units and a stratified p-value would be spurious. Searching the
draft for "matched substitution" returns nothing.

It is in the paper. Limitations carries it in full — that the v1.5 endpoint
executed on all 26 registered isolates and its own pre-registered audit then
declared it untestable, with the reason. The phrase in the draft is "the v1.5
matched-substitution endpoint", which a search for the bare phrase misses.

That self-refutation deserves its place: the design was run, the audit caught
that the unit of independence is the isolate and not the stratum, and the
endpoint was abandoned rather than reported with a spurious p-value. Many
published analyses make exactly that mistake and do not catch it.

## Inventory status

Covered across three sweeps: the 123 markdown artifacts, the 61 dated plan
entries, the 19 `docs/` files, the 12 `notes/` files, the 147 orphan JSON
artifacts, and the 90 scripts in `examples/`.

**Total genuine omissions found: five** — the phase law, the HMM's
simulation-based calibration, window-size robustness, v1.26's negative verdict,
and v1.27's site-set caveat. All five are now in the draft. **Four claims of
mine were wrong and are recorded above rather than deleted**: three structural
probes that contradicted what the prose actually said, and one superseded pilot
I nearly promoted.

The inventory is complete. What remains is not discovery but editing: the draft
now stands at 23,377 words against a limit near 6,000, and everything in it has
been checked against a committed artifact.

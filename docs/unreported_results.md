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

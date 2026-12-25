# Allele dosage in the CHIF-NET cohort (v1.24)

Registered as **v1.24** in `ANALYSIS_PLAN.md` before any read was fetched. Run
once, on all 48 isolates, with the registered seed 20261224 and 10,000
permutations / 10,000 bootstrap resamples.

## Verdict: NOT EVALUABLE

**By one isolate.** The registration set a floor of **5** calls with
P(no wild-type copy) < 0.95. The cohort produced **4**.

```
isolates called : 48 of 48
usable          : 48   strata {'R': 20, 'SDD': 17, 'S': 11}
discordant calls: 4
not evaluable   : fewer than 5 calls with P(no WT) < 0.95 (4)
```

Every other floor was cleared: 48 of 48 called against a minimum of 30, and all
three MIC strata populated well past the minimum of 3.

## The threshold is not being moved

Four against a required five is the most tempting result this project has
produced. Moving the floor to 4, or the probability cut from 0.95 to 0.96, would
convert this into a running test in one edit, and the edit would be invisible in
the output. **Both numbers were fixed before any genotype in this cohort was
seen and both stand.** The test is not evaluable, the hypothesis is neither
supported nor refuted, and that is the whole of the result.

## The saturation is real, not a calling artefact

This matters, because a null caused by a broken pipeline is a different claim
from a null caused by biology. The calls were inspected after the verdict, never
before:

| allele fraction at the call used | isolates |
|---|---|
| >= 0.98 (clean homozygous alt) | 42 |
| 0.85 - 0.98 | 2 |
| **0.15 - 0.85 (heterozygous)** | **4** |

- **36 of 48 isolates have exactly zero reference reads** at the *ERG11* call.
- Depth at the call is not the problem: minimum 87, median 116, maximum 155.
- The four heterozygous calls are unambiguous, not marginal, with allele
  fractions 0.287 to 0.562 at depths of 89 to 112, and P(no wild-type copy) of
  0.0000 rather than merely below the cut.

So the cohort genuinely consists of isolates that have already lost the
wild-type copy. The predictor has almost no variance to offer.

## The four heterozygotes, reported because they exist and not as a result

| strain | substitution | ref | alt | AF | fluconazole MIC | interpretation |
|---|---|---|---|---|---|---|
| F0236 | K143E | 39 | 50 | 0.562 | 2.0 | S |
| F0263 | T123I | 72 | 29 | 0.287 | 0.5 | S |
| F0366 | L301S | 49 | 63 | 0.562 | 128.0 | **R** |
| F3192 | K143R | 49 | 61 | 0.555 | 0.25 | S |

Three of four are susceptible while carrying a functionally-supported resistance
substitution, which is the configuration the buffering hypothesis predicts. The
fourth is resistant at 128 µg/mL and is not explained by it. **Four points, one
of them contrary, is not evidence and is not offered as any.** It is recorded so
that nobody has to re-derive it, and because a registered floor of five exists
precisely so that four cannot be written up as a trend.

## This is the fourth cohort to fail the same way

v1.18, v1.19 and v1.23 each died because the cohort either saturated with
homozygous calls or held too few resistance calls at all. v1.24 was registered
on the explicit argument that `data/gong2023/` was "the first cohort found that
is neither". On the outcome side that was right -- ten dilutions of MIC spread,
11 susceptible isolates carrying functional substitutions. On the predictor side
it was wrong, and could not have been known to be wrong, because no zygosity
call existed for any of these isolates when the section was written.

**The recurring obstacle is not the statistics, it is that published *C.
albicans* resistance cohorts are composed of isolates that have already
completed loss of heterozygosity.** By the time an isolate is sequenced and
deposited for being resistant, the buffered intermediate state this library
models is typically gone. That is a real and reportable property of the
available data, and it is a sharper statement of the problem than any of the
four individual nulls.

## What this does not establish

- It does not show that allele dosage fails to explain MIC. The test did not run.
- It does not license re-running on a subset, a different threshold, or a
  pooled cohort assembled after seeing this.
- v1.32, registered before this ran, tests a different term and is now also
  unevaluable on this cohort for the same reason: a composite needs variance in
  both factors, and the zygosity factor has almost none here.

## Reproduction

```
python examples/gong_allele_dosage.py --out-dir <dir-of-48-called-isolates>
python examples/gong_allele_dosage.py --out-dir <same> --check
```

Result as written: `data/validation/gong_allele_dosage.json`.

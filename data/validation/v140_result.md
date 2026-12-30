# v1.40 result — the posterior against an allele-fraction rule

*Plan SHA-256 immediately before this line was added:* `b2d32f2278bd191a488a9665c723e0cff1f4eef783489aaad7659d16cf7d78fa`

Scored 2026-12-30, after all 28 pinned isolates had DeepVariant calls.
`data/validation/v140_af_rule.json` is the machine-readable result;
two independent runs of the scorer produced byte-identical output.

## Verdict: POSITIVE

Both pre-committed criteria were met as registered, neither moved.

| criterion | required | observed | met |
|---|---|---|---|
| 95% bootstrap CI lower bound on mean delta | strictly > 0 | **+0.016845** | yes |
| isolates with delta > 0 | >= 24 of 28 | **28 of 28** | yes |

- n_isolates 28 of 28 expected; `failures: []`; the NOT EVALUABLE floor of
  24 was never approached.
- mean delta **+0.017176**, CI95 **[+0.016845, +0.017569]**, 10,000
  isolate resamples, seed 20261228.
- The scored set is exactly the 28 accessions pinned in the plan: no isolate
  missing, none extra.
- Per-isolate deltas range +0.015499 (SRR23915240) to +0.021037
  (SRR12823723). **No isolate favours the AF rule.**

## The effect is smaller than the exploratory margin, and that is reported

The v1.39 audit's exploratory comparison put the posterior ahead by mean
**+0.0563 on 27 of 28**. The confirmatory estimate here is **+0.0172**, about
a third of that, though on 28 of 28 rather than 27. The shrinkage is the
ordinary behaviour of an effect first measured on the data that suggested it;
it is recorded here rather than left for a reader to notice. What survived
confirmation is the **sign and its consistency**, not the magnitude. The
plan's own warning that "the two predictors agree far more than they differ"
stands: both score roughly +0.92 BSS against climatology, and this endpoint
resolves only which of two already-good predictors is better.

## What this does and does not license

Licensed: the probabilistic treatment beats fixed allele-fraction
thresholding on a species it was not tuned for, consistently across every
isolate tested, by a small margin whose interval excludes zero.

Not licensed: any claim about the size of that advantage mattering clinically,
any claim beyond *C. tropicalis* at these depths, and any restatement of
v1.39, whose verdict is untouched by this result.

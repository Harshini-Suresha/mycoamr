# A measured phase law for *C. albicans*

**One sentence.** Across six isolates and 12.9 million read-resolved
heterozygous pairs, the probability that two heterozygous sites lie in trans
saturates at **A = 0.097 (95% CI 0.090-0.104)** with a time constant of
**tau = 2.26 het-site steps**, not at the 0.5 the library's block-switch model
assumes -- an assumption 5.2x too high.

## What was done

Earlier work established that the published block-switch model over-predicts
the trans fraction at long range, and reported that as a discrepancy. This
analysis replaces the discrepancy with a fitted law.

Per-step `cis`/`trans` counts were aggregated from the full per-pair artifacts
of all six isolates (276k records each), giving 12,890,743 resolved pairs.
Five functional forms were fitted by binomial maximum likelihood and compared
two ways: AIC on the pooled data, and leave-one-isolate-out cross-validation
scoring held-out negative log-likelihood per resolved pair.

## Result

| model | params | pooled AIC | held-out negLL/pair |
|---|---|---|---|
| floor + switch | 3 | **7,846,818** | **0.304445** |
| saturating exponential | 2 | 7,848,484 | 0.304509 |
| block-switch, asymptote fitted | 2 | 7,848,484 | 0.304509 |
| power law | 2 | 7,850,456 | 0.304586 |
| block-switch, asymptote fixed 0.5 | 1 | 8,166,224.5 | 0.316836 |

The ordering is identical for every one of the six held-out isolates.

The saturating exponential and the free-asymptote block-switch agree to six
decimal places because they are the same function reparameterised, which is a
useful internal check on the fitting.

**Recommended form: `p(s) = A * (1 - exp(-s/tau))`.** AIC prefers the
three-parameter floor+switch model, but its out-of-sample advantage is
0.000065 negLL per pair -- 190 times smaller than the 0.012391 gap to the
published fixed-asymptote model. On 12.9M observations AIC over-selects;
cross-validation shows the third parameter buys essentially nothing, so
parsimony takes the two-parameter form.

### Per-isolate parameters

| isolate | A | tau | resolved pairs |
|---|---|---|---|
| SC5314 | 0.0842 | 2.152 | 2,208,551 |
| SAMN53807988 | 0.1038 | 2.331 | 1,891,437 |
| SAMN53807987 | 0.0991 | 2.324 | 2,264,190 |
| SAMN53807991 | 0.0996 | 2.296 | 2,267,030 |
| SAMN53807995 | 0.0999 | 2.345 | 2,266,028 |
| SAMN53807993 | 0.0952 | 2.096 | 1,993,507 |

A: mean 0.0970, sd 0.0068. tau: mean 2.257, sd 0.106.

## What the asymptote means

Phase here is measured against a single reference haplotype. A heterozygous
call marks a position where the non-reference homologue differs, and two
variants on the same homologue are mutually cis. An asymptote near 0.10 is
therefore consistent with roughly 90% of heterozygous variants lying on the
non-reference haplotype. This is an interpretation of the fitted number, not
an independent measurement of haplotype structure.

It has a direct consequence for the question the library exists to answer. If
two heterozygous variants are in trans only about 10% of the time even at
unlimited separation, then a pair of heterozygous resistance mutations removes
both wild-type copies far less often than the 0.5 default implies. The
buffering argument is strengthened, and quantified.

## What this does not establish

- All six isolates come from one BioProject. The single isolate measured from
  outside it (SAMN17317142) did not reproduce the plateau; its unresolved
  fraction at step 1 was 0.272 against ~0.042 elsewhere, which marks it as a
  phasing-input failure rather than a contradicting replication. Generality
  beyond this BioProject is untested.
- Every fit uses ONT coverage subsampled to 35.4x, so isolates are compared at
  matched depth, but the asymptote has not been shown to be depth-independent.
- `DEFAULT_TRANS_SWITCH_Q` in the library is **unchanged**. Adopting this law
  would alter published behaviour and is a separate decision.

## Reproducing

```
python3 agg.py     # aggregate per-step counts from the full artifacts
python3 fit.py     # five models, pooled AIC
python3 loo.py     # leave-one-isolate-out cross-validation
python3 per.py     # per-isolate parameters
python3 figfit.py  # fig_phase_law.png and .pdf
```

Run them from this directory; `phaselaw.py` holds the models and helpers so
every step fits the same five functional forms.

Numeric results are in `phase_law_fit.json`.

## counts cache (fixed 2026-12-24)

`load_counts()` used to read `counts.pkl`, a file that was **never
committed**. A clean clone therefore could not run `fit.py`, `figfit.py`,
`loo.py`, `per.py` or `agg.py` at all — every entry point in this directory
imports `phaselaw` and every one of them calls `load_counts()`.

The cache is derived data: every count in it comes from the artifacts in
`data/validation/trans_prior/`, which are tracked. So the fix is not to
commit the pickle but to make the cache reproducible:

- the cache is now `counts.json` — inspectable, diffable, and safe to load,
  which a pickle is not, since unpickling executes arbitrary code and this
  directory ships to anyone who clones the repository;
- `load_counts()` rebuilds it from `data/validation/trans_prior/` when it is
  absent, so a clone no longer depends on a file someone forgot to add.

Verified by deleting the cache and running `fit.py`: it rebuilds, and the
rebuilt `counts.json` is byte-identical to the one converted from the
original pickle. The fit is unchanged — floor+switch best, the
asymptote-fixed-0.5 block switch at dAIC 319406.5.

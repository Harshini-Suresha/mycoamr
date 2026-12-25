# Within-position discrimination at mixed ERG11 positions: the result

**POST HOC.** Registered as ANALYSIS_PLAN.md v1.30 before either arm was
computed, with the expected outcome stated in advance as **negative**. It is
negative. This does not revise v1.28, which ran once and returned UNINFORMATIVE,
and a post hoc arm could not revise it in any case.

## Verdict: NEGATIVE, as predicted

93 mixed positions, 1,373 substitutions, 473 resistance against 900 sensitivity.

| | AUROC |
|---|---|
| **Arm 2: ESM-2 embeddings, position-grouped CV** | **0.5543** |
| registered margin | 0.60 |
| control: shuffled labels | 0.5139 |
| control: residue identity alone | **0.5542** |
| control: non-mixed positions (harness check) | **0.9320** |

Primary 95% CI [0.5223, 0.5853]. Arm 1, the zero-shot LLRs from v1.28 read on
this same subset with no rescoring, gives 0.6332 [0.6034, 0.6630].

## The two numbers that matter are the last two

**Residue identity alone scores 0.5542. The model scores 0.5543.** A difference
of one part in ten thousand. The 650-million-parameter embeddings added nothing
measurable over simply knowing which amino acid replaced which. Technically that
is a hair above the threshold at which the registration would have called the
primary *uninformative* rather than negative -- `0.0543` against `0.0542` -- and
the honest reading is that the two are indistinguishable and the branch was
decided by noise. Either label means the same thing in practice.

**The harness works.** The identical pipeline, on non-mixed positions, scores
**0.9320**. So this is not a null result from a broken apparatus: the same
features, same model, same grouped cross-validation find signal easily where
signal exists, and find almost none at mixed positions. That control is what
turns a disappointing number into an informative one.

## What it means

At a given ERG11 position, **which substitution you make barely matters to
resistance; that the position was hit is nearly the whole story.** Position was
already known to carry the signal -- it reached 0.9415 in v1.28 -- and the
remaining question was whether anything distinguished substitutions within a
position. On this evidence, very little does, and a protein language model does
not recover what little there is.

Arm 1's 0.6332 against 0.6108 on the full set is a mild hint that zero-shot
scoring does relatively better where position is useless. It is not a result:
Arm 1 had no pre-committed margin, is descriptive, and 0.63 would not support a
claim even if it had one.

## What this closes

The composite this whole line existed to reach -- predicted severity combined
with zygosity and copy number -- needed a severity score carrying signal at the
substitution level. Across v1.28 and v1.30, on the full set and on the stratum
where the question was open, with zero-shot scoring and with supervised
embeddings under honest grouping, that signal is not there. **The composite is
not worth building on this foundation**, and establishing that cost about four
minutes of GPU time in total.

That is a real finding about where not to spend effort, and it is the kind that
only shows up if the baselines are honest.

## Limits

One protein, one model, one database tier, one definition of the mixed stratum.
Logistic regression on concatenated embeddings is a simple head; a stronger one
might do better, and the registration's margin was fixed before that was known.
Masked-marginal and single-position embeddings both ignore epistasis entirely.

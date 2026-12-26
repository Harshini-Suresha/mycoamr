# Numbers audit of the draft — 2026-12-25

Run before drafting, on the principle that a figure in a paper that cannot be
traced to a committed artifact is the thing that ends badly in review.

## Method

Every distinctive numeric token in `manuscript/bioinformatics_draft.md` —
decimals to three places, integers with thousands separators, percentages, and
`n/m` fractions — extracted and searched against the whole artifact corpus:
**365 files, 54.2 million characters** under `data/validation/`.

**519 distinct tokens, 862 occurrences.** 460 matched directly. 59 did not.

## The 59 apparent misses were almost all formatting

Checked individually rather than counted. The pattern:

- **Percent versus proportion.** The draft writes `86.0%` and `97.5%` for
  DeepVariant GT agreement; the artifact writes `0.860` and `0.975` in
  `comparative_benchmark.md`, with `9442` and `40447` shared sites present
  exactly. Traces correctly.
- **Markdown versus JSON.** The evidence-strength gradient is absent from
  `buffered_prevalence.md` but present in `buffered_prevalence.json` under
  `by_evidence_strength` and `evidence_trend`. The renderer does not write those
  sections into the markdown; the data is committed.
- **Literature, not ours.** `741,793` is Gong *et al.*'s filtered site matrix,
  cited. `25265235` and `25265236` are Zenodo DOIs. `1,309` was the test count when this audit ran; it is 1,315 as of 2026-12-26, when the LaTeX sync test gained the submission markdown (three further parametrized cases). The paper quotes the current figure.

## Every load-bearing figure verified against its artifact

| manuscript | artifact | |
|---|---|---|
| rho = 0.301 | 0.30059479710878473 | matches |
| CI 0.195–0.404 | [0.19517422930303244, 0.4035760109807907] | matches |
| p = 0.0002 | 0.0001999600079984003 | matches |
| 2/31 at strength 1 | 2 of 27+2+2 | matches |
| 10/51 at strength 2 | 10 of 2+10+39 | matches |
| 38/69 at strength 3 | 38 of 10+38+21 | matches |
| 71/134 at strength 8 | 71 of 71+33+30 | matches |
| 12/82, 14.6% | 12 of 82, share 0.14634146341463414 | matches |
| DeepVariant 86.0–97.5% | 0.860–0.975 | matches |
| ECE 0.003–0.011 | 0.003, 0.011 | matches |

**No discrepancy was found between the draft and the artifacts.**

## What the audit did find

Not an error in the numbers, but a caveat attached to one of them that I had
been quoting without. `evidence_trend.reading` in the artifact says, in full:

> Positive rho means a wild-type copy remains MORE often where the FungAMR
> evidence is WEAKER (strength 8 = weakest). **Confound, stated because it
> cannot be removed with these data:** evidence strength is not independent of
> study design — strongly evidenced mutations were largely characterised in
> resistant clinical isolates, which are selected for homozygosity, while weakly
> evidenced ones are common polymorphisms seen in carriage surveys. **Part of
> the gradient therefore reflects which isolates each class was discovered in,
> not biology alone.**

I cited this gradient in the bar assessment as a substantive finding
strengthening the paper, and did so without that caveat. **It is weaker than I
represented it.** The direction is also the opposite of the naive reading: a
wild-type copy survives more often where the evidence is *weaker*, which is
consistent with discovery context rather than with a biological gradient.

The confound is not fatal and it was not hidden — the project wrote it into the
artifact itself, unprompted, at the time the number was produced. But it means
the gradient cannot be presented as evidence that zygosity tracks resistance
biology. It is, at most, a description of the corpus with a known selection
effect running through it, and the manuscript must carry the confound sentence
wherever it carries the rho.

## Status

Numbers: clean. One citation of mine was overstated, corrected here and in
`bar_assessment.md`. The gradient stays in the paper, with its confound
attached.

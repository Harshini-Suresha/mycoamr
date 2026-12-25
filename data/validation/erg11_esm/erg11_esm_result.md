# Does a protein language model predict ERG11 azole resistance? The registered result

**Registered as ANALYSIS_PLAN.md v1.28 before any residue was scored.** Run once,
on GPU, and reported as it came out. Raw report in `erg11_esm_result.json`.

The scoring job never saw the labels: it emitted a label-free
log-likelihood-ratio matrix for all 528 positions, and the FungAMR labels joined
afterwards.

## Verdict: UNINFORMATIVE. Not merely negative — beaten by its own baseline.

| | AUROC |
|---|---|
| **ESM-2 650M, zero-shot masked-marginal LLR** | **0.6108** |
| registered control: shuffled labels | 0.5064 |
| registered control: wild-type residue alone | **0.6220** |
| registered control: residue position alone | **0.9415** |

Primary bootstrap 95% CI [0.5893, 0.6317], 10,000 replicates. 3,263
substitutions, 712 resistance against 2,551 sensitivity, all matched, none
missing.

The confidence interval excludes chance, so the model does carry *some* signal.
It is 0.1108 from chance against a margin of 0.15 fixed before any residue was
scored, so it fails the primary. And it is beaten by both registered baselines,
which is the stronger statement: **knowing only which position was hit predicts
resistance at 0.9415, while a 651-million-parameter protein language model
manages 0.6108.** Simply knowing the identity of the wild-type residue does
better too.

By the rule fixed in advance, a baseline matching or beating the model renders
the primary uninformative whatever its value. That is the verdict.

## Why this is the right answer rather than a disappointing one

Azole resistance in ERG11 is a property of **specific structural positions** --
the catalytic site, the heme environment, the substrate channel -- and the data
say so loudly: position alone reaches 0.94. A protein language model scores
*evolutionary plausibility*, which is a different quantity. It was always
possible that the two coincided. They do not, and the experiment was built to
find that out.

**The direction was also opposite to what the registration guessed.** v1.28
speculated that resistance substitutions might score as *implausible*, since
several sit at conserved catalytic positions. In fact resistance variants score
**higher** -- more plausible -- than sensitivity variants. The registration made
the test two-sided precisely because the direction was unknown, and recording
the guess as wrong is part of the point.

## Two faults in my own analysis, both found before reporting

**The baselines leaked.** As first written, both baselines were fitted on the
same labels they were then scored against, so each partly read its own answer
back. That inflated the wild-type baseline from **0.6220 to 0.6702**. Both are
now leave-one-out: each point is scored from the other points only.

**The position baseline was badly encoded and understated itself.** The first
version scored by the raw residue coordinate, which assumes resistance rises or
falls monotonically along the chain -- not a claim anyone would make. It reported
**0.5537**. The faithful reading of "the residue position alone" is the
per-position resistance rate, which leave-one-out gives **0.9415**.

Both corrections push in the same direction: they make the model look worse
relative to its baselines, and the verdict firmer. That is the comfortable
direction to have been wrong in, and the errors were still errors.

## The GPU actually ran

Tesla T4, 15.6 GB, 651M parameters, 528 masked forward passes in **122
seconds**. The coordinate frame was verified at all 528 positions rather than a
sample, which is how the first attempt's failure was caught: ChroQueTas writes a
trailing `*` for the translation stop, making the FASTA 529 characters for a
528-residue protein, and that character reached the model as an unknown token.
All 3,819 FungAMR substitutions sit at or below position 511, so every one of
them validated against the sequence regardless -- only the end-of-sequence probe
caught it.

## What this does and does not license

It does **not** license the composite question v1.28 named as the prize --
whether predicted severity combined with zygosity and copy number beats either
alone. That composite needed a severity score carrying signal, and this one does
not carry enough to be worth combining. **The composite is not tested here and is
now less attractive than it looked**, which is a real finding about where not to
spend effort.

It says nothing about other genes, other drugs, other species, larger ESM
variants, or supervised models trained on these labels. It tests one zero-shot
score on one protein against one database's phenotype-backed tier.

Circularity never became the threat it would normally be: FungAMR strength 3
means *quantified by bulk competition assay*, so the labels are measured fitness
under drug rather than inference from alignments. A language model cannot
recapitulate a phenotype it was never shown, and in the event it did not come
close.

## Limits

One protein, one model size, one scoring formulation, one database tier, zero
fine-tuning. The 556 sign-ambiguous substitutions and the 43 at other confidence
strengths were excluded by registration. Masked-marginal scoring at a single
position ignores epistasis between substitutions entirely.

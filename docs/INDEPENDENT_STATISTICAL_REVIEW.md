# Brief for an independent statistical review

This is a request for adversarial statistical review before submission,
and the package needed to do it. It is written to be attacked. Sections 3
and 4 list what we already believe is weak, so a reviewer spends their
time on what we have missed rather than rediscovering what we know.

Nothing here has been reviewed by anyone outside the author and the
assistant that helped build it. That is the gap this document exists to
close. The analysis code and the records were produced by the same two
parties, so internal consistency between them is not evidence of
correctness.

## 1. Scope and what we are asking

**We are asking:** are the inferential claims in the manuscript supported
by the data and the analysis as performed, and is the pre-registration
discipline real rather than decorative?

**We are not asking** for code review, help with wording, or an opinion on
whether the biology is interesting. Those are covered elsewhere.

**Time required:** we estimate 4-8 hours for sections 2-4 without
re-running anything, and a further 2-4 hours if the reviewer chooses to
reproduce (section 5). A reviewer who only has time for one thing should
read section 3, question Q1.

**Who is suitable:** a statistician or quantitative methodologist with no
involvement in this work. Familiarity with rank statistics, permutation
tests and multiplicity control matters more than fungal genomics; where
domain context is needed it is given inline. Suggested routes: a
departmental or institutional biostatistics consulting service; the
journal's own statistical review, if offered, which should be requested
explicitly rather than relied upon; or a methods-focused colleague with no
stake in the result.

## 2. The claims that carry inferential weight

Descriptive and benchmark claims (calibration, truth-set error rates,
synthetic grids) are not in scope. These five are.

| # | Claim | Figure | Status as reported |
|---|---|---|---|
| C1 | Serial-cohort primary endpoint | rho = 0.053, p = 0.873, n = 12, CI -0.570 to 0.688 | **Null**, reported as such |
| C2 | Cross-sectional secondary: unbuffered count vs log2 MIC | rho = 0.587, 95% CI 0.295 to 0.806, adjusted p = 0.0012 | Positive |
| C3 | LOH is more spatially concentrated than chance | 814 recurrent windows observed vs null means 1,160-1,309 (fold 0.595-0.601), below every null's 10,000-permutation minimum | Positive, **post hoc** |
| C4 | The concentration replicates out of sample | held-out partition B | Positive |
| C5 | Telomere-proximal gradient, peaking 40-50 kb | 13.8% within 10 kb, 29.7% at 40-50 kb | Positive, **post hoc** |

C3 is a *deficit* of distinct windows relative to the null: the same LOH
observations fall into fewer windows than chance allows. Net of the
unmappable rDNA arm it is 787 observed against the same nulls, fold 0.601
against 0.595, so the arm did not create the concentration -- but it
contributed a disproportionate share of observations (1.9% of the universe
carrying 11.6% of all LOH observations), which the manuscript states.

C1 is the pre-registered primary. C2 is a secondary. C3-C5 were not
predicted and are labelled post hoc in the manuscript.

## 3. What we already think is weak

Please do not spend time confirming these. Spend it on whether they are
worse than we think, or whether there are others.

**W1. The primary is null and the secondaries are positive.** This is the
pattern a sceptical reader should distrust most, and the one we are least
able to assess from inside. The abstract leads with the null. We believe
the multiplicity handling is honest
(`data/validation/multiplicity_table.tsv`, BH within families, sensitivities
held outside BH). We cannot certify that the family definitions were not
chosen, however unconsciously, to be favourable.

**W2. n = 12 series for the primary.** Underpowered for the registered
effect. A design-sensitivity analysis is recorded rather than a post-hoc
power calculation. Whether the registered effect size was plausible at
registration is a fair question.

**W3. The registration order around C2 deserves direct scrutiny.** On
2026-12-19 at 01:06 UTC, plan v1.10 was registered stating that the
cross-sectional endpoint had **no** public replication. rho = 0.587 was
already known at that point. At 17:36 UTC the same day, a replication
cohort was found (Keighley et al., J Fungi 2022;8:896, PRJNA865384, 83
*C. tropicalis* isolates) and the commit concedes that v1.10 "was sound
about what it searched and wrong about what it claimed" -- the sweep had
covered *C. albicans* only, at >=40 isolates, excluding supplementary
tables. We believe the sequence is defensible: the candidate was
registered without computing its endpoint, and **that replication has not
yet been run**. A reviewer should nonetheless check this themselves. The
sequence is fully reconstructable from git history; commits `b2abdd7` and
`c086b5f`.

**W4. 26 recorded analysis deviations.** Every one is in
`data/validation/ANALYSIS_DEVIATIONS.md` with its date and whether it
preceded or followed execution. Two were endpoint-affecting and were
recomputed before and after, with both results recorded. The volume is
itself a fair criticism.

**W5. The Scott replication is reported as untestable, not as
contradictory.** Its exposure variable has almost no variation: median
|delta| = 5.24e-06, and 14 of 17 cases are within 1e-3 of zero. Leave-one-out
is stable (rho -0.70 to -0.54), but collapsing ties at a 1e-6 floor moves
rho to -0.424 and p to 0.091. We concluded the endpoint cannot address the
predicted direction. A reviewer may reasonably disagree with that call,
and it is the call we would most like challenged after Q1.
`data/validation/scott_primary_diagnostics.md`.

**W6. C3-C5 are post hoc.** They are labelled as such. The repeat-aware
null and the held-out replication (C4) were run because the result was not
predicted. The reviewer should judge whether the labelling is sufficient
or whether the Results section still reads as though they were hypotheses.

## 4. Questions we want answered

Ranked. Q1 matters most.

**Q1.** Given W1 and W3, is the balance of emphasis between the null
primary and the positive secondaries defensible as written, or does the
manuscript read as having found its result elsewhere after the primary
failed? This is a judgement we cannot make about our own work.

**Q2.** Are the multiplicity families in
`data/validation/multiplicity_table.tsv` defensible, in particular the
decision to hold sensitivity analyses outside BH correction?

**Q3.** Is the Spearman rho with a label-permutation p-value, computed as
`(exceedances + 1) / (B + 1)` with B = 10,000, the right test for C1 and
C2? If not, what would you have used, and does it change the conclusion?

**Q4.** Is W5 the right call -- untestable rather than contradictory?

**Q5.** For C3-C5, is a repeat-aware permutation null an adequate control
for genomic autocorrelation, or does window non-independence remain a
live threat?

**Q6.** Anything in the 26 deviations that should have been a protocol
amendment rather than a deviation.

## 5. Reproducing, if you choose to

The repository is public and CI is green on all 10 jobs, including a
clean-clone provenance job that verifies every claimed artifact exists and
is tracked (18 claims, 43 artifacts).

```
git clone https://github.com/Harshini-Suresha/mycoamr
cd mycoamr && python -m pip install ".[dev,stats]"
python -m pytest -q
python examples/atlas_provenance.py --check
```

Entry points for the claims above:

| Claim | Code | Recorded output |
|---|---|---|
| C1 | `python -m mycoamr.cohort` | `data/validation/cohort_combined_v16.json` |
| C2 | `examples/cross_sectional_candidate_ctropicalis.py` | `data/validation/ctropicalis_candidate.json` |
| C3-C5 | `examples/atlas_feature_coincidence.py` | `data/validation/atlas_feature_coincidence*.{json,md}` |
| W5 | `examples/scott_primary_diagnostics.py` | `data/validation/scott_primary_diagnostics.{json,md}` |

Statistical primitives are in `src/mycoamr/cohort/stats.py`. The rank
correlation and permutation code is small and self-contained and is the
first thing worth reading.

## 6. What would change the conclusions

Stated now, so that it is on record before the review rather than
negotiated after it.

- If Q1 is answered unfavourably, the Results and Abstract are restructured
  so the null is not merely first but framed as the finding, with C2-C5
  explicitly secondary and exploratory.
- If Q3 identifies a better-specified test that removes C2, C2 comes out of
  the abstract.
- If Q5 finds window non-independence unaddressed, C3-C5 are reported as
  descriptive, without inferential claims.
- If Q4 concludes the Scott endpoint is contradictory rather than
  untestable, it is reported as a contradicted prediction.

A review that changes nothing is a possible outcome. A review that cannot
change anything would not have been worth requesting.

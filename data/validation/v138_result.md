# v1.38 result: allele dosage at *ERG11*, Fan 2023 global cohort

**Verdict: NEGATIVE.** Run 2026-12-29 on the complete cohort, the first and
only run of this endpoint.

## The cohort was complete and nothing was dropped

| | |
|---|---|
| registered | 119 |
| called | **119** |
| calling failures | **0** |
| not-evaluable floors triggered | **none** |

Every registered floor was cleared, so this is an evaluable negative, not a
`NOT EVALUABLE`. The 119 VCFs were assembled from the pinned cohort file by
accession, one source file each, with the v1.38 tail hedge's output excluded
by construction -- under `data/validation/v138_tail_hedge.md` the parent
retries are authoritative and all six hedge copies were discarded unread.

## Primary analysis

| statistic | value | registered threshold | met |
|---|---|---|---|
| β for P(no wild-type copy) | **+0.379** | — | — |
| 95% CI (isolate bootstrap) | **[−0.266, +1.011]** | excludes 0 | **no** |
| Freedman–Lane *p* | **0.282** | < 0.05 | **no** |
| ΔAIC | **+0.786** | ≤ −2.0 | **no** |

None of the three registered conditions is met, so the verdict is NEGATIVE
and `direction` is `none`.

Note what the sign does and does not say. β is **positive**, which is
nominally the direction buffering predicts, but the confidence interval
crosses zero and *p* is 0.28, so the estimate is indistinguishable from no
effect. The script's `contradicts_buffering` flag is `false`: this is a null,
not evidence against the thesis. Reading the positive sign as weak support
would be reading noise, and the registered rule is what forbids it.

## Registered sensitivity

Excluding censored MICs rather than entering them at their boundary value:
n = 111, β = +0.232, CI [−0.418, +0.871], *p* = 0.531, ΔAIC = +1.589 --
**NEGATIVE, agreeing with the primary.** `sensitivity_agrees: true`.

## Reproducibility

Seed 20261228, 10,000 permutations, 10,000 bootstraps. Two independent runs
produced byte-identical JSON. Artefact: `data/validation/v138_result/`.

## A defect found and fixed on the first real run

The script died at its first contact with cohort data:
`TypeError: float() argument must be ... not 'BufferingEstimate'`.
`p_no_wild_type_copy` returns a `BufferingEstimate`; the headline metric is
its `.probability` field. The self-test had passed because its statistics
cases inject `p_no_wt` values directly and so never called the function.

Fixed by unwrapping `.probability`, and the self-test now exercises the
package call on three depth patterns and asserts the ordering
hom-alt > het > hom-ref. **This is a plumbing fix: no threshold, floor,
cohort, filter or statistical method changed, and the result above is from
the corrected code's first and only run on the cohort.** No earlier number
exists for this endpoint, so there is nothing this fix could have been tuned
against.

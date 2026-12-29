# Does the Fan 2023 cohort actually have both kinds of variance?

Run 2026-12-29, **after** v1.38's verdict was recorded and **changing no part
of it**. Descriptive audit, no threshold, no test.

## Why this was checked

Section 3.13 argues the registered nulls are explained upstream of the model:
no public cohort combines retained heterozygosity with phenotype variance. If
that holds, v1.38's null is uninformative about the biology. But v1.38's own
predictor spans the full range of P(no wild-type copy), which would make it a
real test rather than an untestable one. A posterior can span that range for a
trivial reason -- thin coverage makes it uncertain -- so before any claim rests
on the spread, it has to be shown to be biology.

## What the reads say

`examples/audit_v138_predictor_spread.py`, from the same VCFs and the same
`erg11_missense` extraction the verdict used:

| group | n | median total depth | median reference reads |
|---|---|---|---|
| P(no WT) > 0.95 — wild-type copy lost | **41** | 100 (min 49) | **0** |
| P(no WT) < 0.05 — wild-type copy retained | **29** | 77 (min 17) | **36** |
| intermediate | 49 | 213 (min 96) | 32 |

**Only 1 of 119 isolates is below 20x.** The high group is not uncertain: its
median reference count is zero at a median 100x, which is homozygous
alternate, not thin data. The low group is not uncertain either: it is made of
balanced heterozygotes read deeply -- 30/23, 32/24, 32/29, 34/31, 29/36 --
which is a retained wild-type copy, not a wide posterior.

**The spread is biological.** The cohort contains 41 isolates that have lost
the wild-type copy and 29 that retain it, called at 49-213x, across 8 MIC
doublings.

## What this does to the structural argument

Section 3.13's claim is true of the two cohorts it names -- one with 36 of 48
isolates at zero reference reads, the other with 100 of 101 at a single MIC.
It is **not** true of the Fan 2023 cohort, where the split is 41 lost / 29
retained / 49 intermediate with eight doublings of phenotype.

So v1.38 is not an instance of "the cohort that would test this does not
exist". It is a test, on a cohort that has the contrast the thesis is about,
and it returned a null. The paper's explanation of its nulls has to narrow
accordingly: the archive-level argument still describes why such cohorts are
rare, but it can no longer be offered as the reason *this* arm found nothing.

How much of an effect the arm could have seen is a separate question, fixed in
advance by `data/validation/mde_protocol.md` and answered by the power curve;
this file establishes only that the predictor carries real signal rather than
noise. **Nothing here revises v1.38's verdict, which stands as recorded.**

# v1.21 — telomere-proximal LOH in *C. tropicalis*: NOT CONFIRMED

**The registered prediction's direction held. Its significance test did not.**
Single attempt, run 2026-12-23 on the frozen cohort.

`ANALYSIS_PLAN.md` v1.21, registered 2026-12-21T21:00:30Z, before these data
existed. Artifacts: `ctropicalis_telomere_v1_21.{md,json}`.

## The numbers

| quantity | value |
|---|---|
| LOH rate inside terminal 50 kb | **7.42%** |
| LOH rate outside | **2.98%** |
| `loh_burden` (primary statistic) | **+0.04443** |
| fold over rotation-null mean | 1.895 |
| primary (rotation) null p | 0.2908 |
| **primary Holm p** | **1.0** |
| matched (mappability/GC) null p | 0.4462 |
| **matched Holm p** | **1.0** |
| per-run median delta | +0.0338 |
| isolates with positive delta | **25 of 34 (73.5%)** |

## The verdict, against the rule as written

The registered decision rule has four branches. Checked in order:

- **Confirmed** requires burden > 0 *and* primary Holm p < 0.05. Burden is
  positive; Holm p is 1.0. **Not met.**
- **Consistent but not confirmed** requires burden > 0 *and* both matched-null
  Holm p < 0.05 while the primary does not reach it. Matched Holm p is 1.0.
  **Not met.**
- **Contradicted** requires burden <= 0. Burden is +0.044. **Not met.**
- **Not evaluable** requires fewer than 25 class windows with >= 10 assessed
  runs, or fewer than 20 usable runs. There are **42 of 42** class windows at
  >= 10 assessed runs and **34** usable runs. **Not met — the test is
  evaluable and no verdict may be withheld.**

**The result therefore falls in a gap the rule did not anticipate: a positive
direction that reaches no significance threshold.** The rule's drafting
assumed a positive burden would either clear the primary or at least clear
both matched nulls. It did neither. Reported here as **not confirmed**, which
is the only honest reading: the prediction's direction replicated across
species, and the test registered to decide it returned nothing significant.
The gap is recorded as a drafting defect in v1.21 rather than resolved by
choosing whichever adjacent label reads better.

## Why it is not significant

The class is small and the test is underpowered, which the registration did
not foresee. The terminal 50 kb of 8 ends is **42 windows of 1,465**, a
2.87% window share carrying a 6.91% LOH share. With so few windows the
rotation null is wide: its range runs from -0.0124 to +0.0863 against an
observed +0.0444, so a burden nearly twice the null mean still sits well
inside the null's own spread. Holm across the classes tested then takes
p = 0.2908 to 1.0.

This is a power problem, not a contradiction. **It should not be read as
evidence against telomere-proximal LOH**, and equally must not be read as
support: 73.5% of isolates positive is suggestive and nothing more.

## What this does and does not do to the *C. albicans* observation

Nothing. The *C. albicans* subtelomeric result (22.1% against 9.9%, positive
in all 42 isolates) stands on its own data and was never contingent on this.
What v1.21 was built to supply was *independent pre-registered confirmation
in a second species*, and it has not supplied it. The manuscript must not
claim cross-species confirmation on this evidence.

## Caveats a reader needs

- The `parameters.post_hoc: true` flag inside
  `ctropicalis_telomere_v1_21.json` is the script's own, inherited from its
  original *C. albicans* post-hoc use. For *this* class in *this* species the
  prediction was registered in advance. The flag is misleading here and is
  left uncorrected in the artifact rather than edited after the fact.
- ASM633v3 annotates none of the four GFF feature classes
  (no centromere, repeat_region, long_terminal_repeat or
  mobile_genetic_element), so the comparison classes that exist for
  *C. albicans* are absent and `any_annotated_feature` is not computed. Two
  crashes from that absence were fixed before the statistic was produced; see
  the commit. No LOH quantity was read before those fixes.
- Terminal ends were classified before any LOH quantity was read and match
  the registration exactly: 8 terminal, 15 interior, 25 unmapped, the 8 on
  7 contigs.

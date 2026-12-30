# Why no external utility endpoint was registered

*Plan SHA-256 immediately before this line was added:* `b2d32f2278bd191a488a9665c723e0cff1f4eef783489aaad7659d16cf7d78fa`

Written 2026-12-31, **before any such endpoint was registered or any scorer
written**, and recording why none was. The proposal was to test whether
P(no wild-type copy) changes which variants a user would report, and whether
that change is an improvement -- a utility claim rather than a phenotype claim.

**It cannot be posed without either presupposing its conclusion or repeating a
test already run.** That is the finding, and it is recorded rather than worked
around.

## The problem

"Does the posterior change what gets reported" is answerable and already
answered descriptively. "Is the change an improvement" needs a standard for
which report is right. Every candidate standard available to this work fails,
and the reasons are structural rather than matters of effort:

| candidate standard | why it does not serve |
|---|---|
| **Resistance phenotype (MIC)** | The endpoint already registered and run. v1.38, 119 isolates powered to 1.125 doublings, no effect; the effect is bounded below that. Re-posing a utility endpoint against MIC is the same test. |
| **Curated per-isolate labels** | The truth ablation rests on **18 observations** (11 TP, 1 FP, 2 FN, 4 TN). The 95% interval on precision runs 0.34--1.00. More computation does not create labels. |
| **Long reads as zygosity truth** | One sample (SAMN17317142). Clair3 against Illumina gives F1 **0.890**, and its models are trained on human data while *C. albicans* heterozygosity density is far above human. Already recorded as "not a drop-in substitute for Illumina sites". One isolate at that error rate cannot adjudicate anything. |
| **A second short-read caller** | Explicitly not a reference standard, as the manuscript states. Both callers read the same reads, so scoring the posterior against either is agreement, not accuracy -- and v1.36, v1.39 and v1.40 already measure that agreement. |
| **Assembly-based zygosity** | `chroqueta_assembly_comparison.json`: 44 of 44 protein-isolate combinations blocked by the insertion guard, **0 scored**. No comparison exists to build on. |
| **"Buffered calls are wrong"** | Circular. It is true only if buffering changes phenotype, which is the quantity v1.38 bounded. Assuming it to demonstrate utility assumes what the paper's best test could not establish. |

## The circularity, stated plainly

The tool's utility rests on buffering mattering. The paper's own strongest test
bounds that effect below 1.125 MIC doublings. **Any utility endpoint therefore
either assumes buffering matters -- which this work has not established -- or
tests whether it does, which is v1.38 again.** There is no third option
available from the public archive.

This is the cohort-scarcity finding applied to validation instead of to
phenotype: the same sampling that fails to produce cohorts with both retained
heterozygosity and phenotype variance also fails to produce a scalable standard
for whether a buffered call should be reported.

## What is legitimate instead

Two things, neither of them a new test:

1. **The divergence is reportable as a characterisation**, not as an
   improvement: how often presence-only annotation and
   P(no wild-type copy) disagree about buffering status, stated without any
   claim about which is right. This tells a reader whether the choice of method
   changes their output in practice. The supplement already carries the figures
   and the warning that the pooled 42.5% should not be quoted, because the
   spectrum is dominated by common polymorphisms graded in the weak tail.

2. **The parameter corrections already carry the external claim.** The
   unresolved-phase *trans* asymptote of 0.097 against an assumed 0.5, and the
   100 kb tract length against an assumed 1 Mb, change the inferences of anyone
   performing phase or loss-of-heterozygosity inference **whether or not
   buffering affects MIC**. They do not depend on the central prediction and
   are the paper's strongest externally consequential results.

## Record of the reasoning

This file exists so the absence of a utility endpoint is a documented decision
rather than a gap. Registering one that presupposes buffering matters would
have produced a positive result by construction, which is the failure mode this
project's registration discipline exists to prevent.

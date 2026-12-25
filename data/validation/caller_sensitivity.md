# Does the choice of variant caller change the posterior? The registered result

**Registered as ANALYSIS_PLAN.md v1.27 before either caller was run**, plan
SHA-256 `5746aac82bc263d207cb20cef73b2b0ba041e4f222c0608d64fcc6a1b96ae385` at
registration. Produced by `examples/compare_caller_sensitivity.py`; raw report in
`caller_sensitivity.json`.

SC5314 (SRR1635038), about 26x, is a **methods control**. It is not a clinical
isolate and carries no resistance claim here. This arm touches neither the Coste
2007 cohort nor the v1.24 CHIF-NET set, which remains unrun.

## Verdict on the primary: NEGATIVE. The posterior is robust to caller choice.

`bcftools mpileup`/`call` and `freebayes` on the identical BAM, identical
reference, same session.

| | |
|---|---|
| shared biallelic SNVs, nuclear chromosomes | 57,791 |
| sites where the buffering call flips | **48** |
| **discordance** | **0.0008** |
| registered threshold, fixed in advance | material above **0.05** |

Median absolute difference in P(no wild-type copy): **0.000003**. 95th
percentile: **0.0012**. Median absolute difference in alt fraction: **0.0196**.

Substituting an independently implemented caller moves the posterior by about
three parts in a million at the median, and flips the binary buffering call at
eight sites in ten thousand. That is sixty times below the margin declared
material before either VCF existed.

## The caveat that matters more than the primary

The two callers agree about the posterior **where both call a site**. They
disagree substantially about **which sites to call**.

| | total biallelic SNVs | private to it | share of its own calls |
|---|---|---|---|
| bcftools | 75,086 | 17,295 | 23.0% |
| freebayes | 62,786 | 4,995 | 8.0% |
| shared | 57,791 | — | — |

The registration says private sites are not evidence about the posterior, and
that is correct as written: a site one caller never emits has no posterior to
compare, so these sites cannot enter the primary. But stating only the primary
would mislead. **A user who swaps caller gets a different set of sites**, and
nearly a quarter of bcftools' biallelic SNV calls are not in freebayes' output
at all. Whatever the posterior does on the shared set, the answer to "which
positions am I reporting on?" is caller-dependent, and that is practically
material.

This arm was not designed to resolve that, and does not. It is flagged rather
than buried.

## What the 48 flips are, checked rather than assumed

The first few flips examined looked like a systematic bias: bcftools reporting
zero reference reads where freebayes saw several, which would mean bcftools
calling "no wild-type copy" where freebayes did not. **Checking all 48 rather
than the first five showed that reading was wrong**, and the correction is worth
keeping.

- Direction is **balanced**: bcftools gave the higher posterior at 22 of 48
  (46%), freebayes at the other 26. Neither caller is systematically more prone
  to declaring a locus unbuffered.
- Zero-reference-depth is **not** the driver. It appears in 17% of flips, and
  across all 57,791 shared sites the two callers report `ref_depth == 0` at
  essentially the same rate -- 0.66% for bcftools, 0.64% for freebayes.
- Flips concentrate at **low depth**: median total depth 11 at flipped sites
  against 20 across all shared sites.

So the residual disagreement is a low-depth phenomenon without a preferred
direction, which is what a sampling difference looks like and not what a model
difference looks like.

## What this cannot say

**Accuracy.** There is no truth set for SC5314's heterozygous sites in this
study. Every number above measures agreement between two callers, and none of
them says which caller is right. The 48 flips are 48 sites where the two
disagree; this arm cannot tell you that either answer is correct, and the phrase
"more accurate" does not apply to anything here.

It also says nothing about DeepVariant, which was the question that prompted it.
Two CPU callers agreeing is evidence that the posterior is not fragile to
implementation details of this kind; it is not evidence about a learned caller
carrying a trained prior on heterozygosity, which is a different objection
recorded in `docs/gpu_acceleration_assessment.md`.

## Limits

One isolate, one depth (~26x), one reference, biallelic SNVs only. Indels were
excluded by registration because the two callers represent them differently and
a representation difference is not a depth difference. `p_loh = 0.0` throughout.
Both callers were run with `--min-mapping-quality 20 --min-base-quality 20` or
the `bcftools` equivalent; neither was tuned, and no filtering beyond that was
applied.

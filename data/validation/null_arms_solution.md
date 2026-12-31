# Solving the uninformative-null problem — what was wrong, and the design that fixes it

*Descriptive follow-up. It carries no threshold, returns no verdict, and
revises no registered verdict (v1.18, v1.38, or the MDE extension in
`mde_extension_result.md`). Code: `examples/null_arms_solution.py`.
Machine-readable output: `null_arms_solution.json`. Literature extraction:
`allele_replacement_synthesis.tsv`.*

The MDE extension showed four refittable MIC arms could reach 80% power only
at 12.0, 25.5, 4.5 and 5.0 doublings, and that under the full three-condition
rule none reached it at any effect tested. This document identifies the
mechanical cause in each arm separately, shows that reanalysis of the same
isolates cannot rescue them, sizes the effect from the isogenic
allele-replacement literature instead, and specifies the prospective design
that can detect an effect of that size.

## A. Identification audit: each arm fails differently

| arm | n | carriers | carriers with a buffered call | VIF of `p_no_wt` (binary / af_sum) | bootstrap designs rank-deficient | residual SD |
|---|---:|---:|---:|---|---:|---:|
| albicans matched substitution | 25 | 25 | **2** | **8.8 / 36.3** | 0.000 | 2.04 |
| *C. tropicalis* national survey | 50 | **2** | 1 | 1.9 / 2.3 | **0.599** | 1.08 |
| *C. tropicalis* all-83 (secondary frame) | 80 | 10 | 7 | 1.9 / 2.6 | 0.001 | 1.00 |

- **Albicans n=25** fails by collinearity: 23 of 25 isolates have unbuffered
  fraction ≥ 0.9, so `p_no_wt` ≈ `binary` and the increment is identified by
  the 2 buffered carriers. The registered interval [0.116, 2.21e6] is the
  signature. Rank is never lost; variance is simply absent.
- ***C. tropicalis* n=50** fails by absence: 48 isolates are (0, 0). Two
  carriers carry the whole increment, and 59.9% of bootstrap resamples drop
  one of the three covariate patterns — reproducing the MDE extension's
  1,196/2,000 (59.8%) from independent code, which validates this audit.
- ***C. tropicalis* n=80** is the only estimable design of the three
  (10 carriers, 7 buffered, rank-deficiency 0.1%), but 10 carriers spread
  over different mutations is not a matched contrast.

## B. Carrier-only contrast on existing data: deconfounded, still uninformative

Restricting to carriers and regressing log2 MIC on the unbuffered fraction
`p_no_wt / binary` holds presence constant by construction (exploratory;
does not revise v1.18):

- albicans n=25: slope +2.50 per unit fraction, bootstrap CI [−4.50, 4.79e6],
  Spearman rho = 0.03, permutation p = 0.88. Two buffered points cannot
  identify a slope, however the model is written.
- *C. tropicalis* n=80: slope **−1.72**, CI [−4.46, +1.19], rho = −0.33,
  p = 0.35. The point estimate is in the wrong direction: the buffered
  carriers in this cohort carry the highest MICs. Because those 10 carriers
  have *different* mutations, severity confounding and a true absence of
  effect are indistinguishable here. That confound — not presence — is what
  the prospective design must remove.
- *C. tropicalis* n=50: not estimable (2 carriers); the script refuses
  rather than emit a slope.

**Conclusion of A+B: no reanalysis of these isolates can settle the
question.** The variation needed (same mutation, both zygosities, same
assay) is not in any of them.

## C. How big is the effect? The isogenic literature, extracted

`allele_replacement_synthesis.tsv` extracts every text-stated
heterozygote/homozygote MIC fold-change from the allele-replacement series
(Sasse 2012, and the studies it reports from the same experiments):

| mechanism | het vs WT | hom vs het | assay |
|---|---:|---:|---|
| MRR1 P683S | +3 doublings (8×) | +2 (further 4×) | SD medium |
| MRR1 P683S | +1 (2×) | +3 (further 8×) | HR medium |
| UPC2 G648D | +2 (4×) | +1 (further 2×) | both assays agree |
| ERG11 G464S (introduced) | +1 (2×) | +1 | SC5314 |
| ERG11 G464S (reverse replacement) | +3 | +1 | clinical background |

Pool of hom-vs-het increments: {2, 3, 1, 1, 1} doublings — median **1**,
mean 1.6, range 1–3. Two lessons follow. First, the effect to detect is
**1–2 doublings per unbuffered copy**, an order of magnitude below the
4.5–25.5 the registered arms required. Second, the same mutation in the
same strain gives +2 or +3 hom-vs-het doublings depending on assay medium,
so the estimand is only defined relative to a fixed assay — the prospective
design must fix one.

Excluded from the pool, with reasons in the TSV: TAC1 G980E (heterozygote
value is figure-only; homozygote total +4 doublings is text-stated),
Kakeya 2000's single-copy Darlington *ERG11* replacement (qualitative in
text; the homozygous Darlington strain is confounded by further mutations),
and the homozygous-only ERG11 substitution series (no heterozygous arm).

## D. The design that detects it

**Carrier-only, mutation-stratified, balanced.** Enrol carriers of a single
matched resistance mutation; within each mutation stratum enrol equal
numbers heterozygous-buffered and homozygous/unbuffered; one species, one
drug, one assay medium fixed in the registration. Presence is constant
within stratum, so the collinearity of §A cannot arise; single-mutation
carriers need no phase prior; copy-number-amplified loci are excluded at
eligibility (or recorded and handled by a registered sensitivity, since
amplification changes dosage independently of zygosity). The estimand is
the within-stratum hom-vs-het difference in log2 MIC, estimated with a
right-censored (Tobit) model because MICs pile up at the assay ceiling.

Simulated under the *registered* three-condition rule (Freedman–Lane p,
bootstrap CI excluding 0, ΔAIC ≤ −2), 300 simulations per cell:

| N (carriers) | δ=1, σ=1 | δ=1, σ=2 | δ=2, σ=1 | δ=2, σ=2 |
|---:|---:|---:|---:|---:|
| 40 | 0.84 | 0.32 | 1.00 | 0.89 |
| 80 | 1.00 | 0.55 | 1.00 | 1.00 |
| 120 | 1.00 | 0.73 | 1.00 | 1.00 |
| 160 | 1.00 | 0.88 | 1.00 | 1.00 |

(δ = hom-vs-het doublings; σ = residual SD. Existing cohorts' residual SDs
are 1.0–2.04, so σ=1 is a matched-assay cohort and σ=2 an unmatched clinical
one.) Three properties distinguish this from the failed arms:

1. **The full rule is satisfiable.** Power under all three conditions tracks
   p-only power (0.84 vs 0.84 at N=40, δ=1, σ=1) — where the *C. tropicalis*
   arm's rule power was 0.000 at every effect size. The CI condition stops
   plateauing because no bootstrap resample can lose a cell that the design
   guarantees is populated.
2. **Rank deficiency is impossible by construction** (within-cell resampling
   of a balanced design), replacing the 59.9% of §A.
3. **Censoring is handled, not entered at the boundary:** at a true δ=2 with
   8.7% of MICs at the ceiling, OLS-at-ceiling is biased by −0.12 doublings;
   the Tobit estimate is biased by −0.006. The Tobit model is therefore the
   registered primary, with OLS-at-boundary as the sensitivity.

Analytic cross-check (80% power, two-sided α=0.05, per group): σ=1/δ=1 → 16;
σ=1.5/δ=1 → 36; σ=2/δ=1 → 63; δ=2 requires a quarter of those. A registration
target of **N=160 carriers (20 per arm × 4 mutation strata)** detects
δ=1 doubling even at the pessimistic σ=2 (simulated power 0.88), and δ=2
already at N=40.

## E. Where do buffered carriers come from?

Not from the archive as it stands: `new_cohort_screen.md` shows resistant
clinical isolates are almost always already homozygous (42/48 in CHIF-NET),
and the two candidate cohorts found have no per-lineage MIC. The sampling
routes that catch the buffered state are the ones that sample *during*
selection rather than after it: experimental evolution with per-lineage MIC
under a fixed assay, and serial isolates through therapy. Either is a new
registration — inclusion criteria, strata, fixed assay, Tobit primary model,
MDE = 1 doubling, and the three-condition rule above — written **before**
any isolate is called, per the sequence in `new_cohort_screen.md`.

## What this does not claim

- No registered verdict changes. The v1.18 arms remain null *and*
  uninformative; this document explains why and specifies the design that
  could have answered.
- Part B is exploratory and its negative *C. tropicalis* slope is not
  evidence against buffering; it is evidence that mutation severity was
  uncontrolled in that carrier set.
- The literature pool is assay-conditional (MRR1: +2 vs +3 across media).
  It sizes the effect; it does not predict clinical MICs.

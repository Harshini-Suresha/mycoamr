# ESM-2 against the continuous DMS selection coefficient

Registered as **v1.31** in `ANALYSIS_PLAN.md` before any correlation was
computed. Plan SHA-256 at registration:
`f5af842df5aa6dc58f191cf2c86608d543a166498933ee230798381fcf00311c`.

## Verdict: POSITIVE

Within-position Spearman correlation at or above the pre-committed 0.20 in
**6 of 6 drugs**, and significantly ahead of residue identity in **6 of 6**.
The registration required four of six.

## Why this run exists

v1.28 and v1.30 asked a weaker question than the data supported, and that was an
error in how I posed them rather than a property of the question. FungAMR's
confidence-strength-3 rows for *C. albicans* ERG11 are a deep-mutational-scanning
panel: 3,819 substitutions against six azoles, each carrying a continuous
selection coefficient, parseable in 22,914 of 22,914 rows, spanning
-1.122 to +0.645. The binary label both earlier arms used is essentially the
**sign** of that number -- 95.0% sign agreement, median +0.145 for the resistance
label against -0.351 for sensitivity.

So both earlier arms thresholded a quantitative measurement and collapsed six
drugs into one label. Neither verdict is withdrawn; each answered what it asked.

**No new GPU work.** The ESM-2 650M masked-marginal LLRs from v1.28 are reused
unchanged. Nothing was re-scored, no model was swapped, no filtering revisited.
Only the response variable changed, from a sign to the number the sign came from.

## Primary, position-controlled

v1.30 established that position carries nearly all of the binarised signal
(0.9415) and substitution identity almost none. The open question was whether
ESM tracks the coefficient **beyond what position explains**, so per-position
means are removed from both variables and the residuals correlated.

| drug | n | raw rho | within-position rho | 95% CI |
|---|---|---|---|---|
| Clotrimazole | 3,819 | +0.3821 | **+0.3968** | [+0.3677, +0.4244] |
| Fluconazole | 3,819 | +0.3352 | **+0.3857** | [+0.3571, +0.4138] |
| Isavuconazole | 3,819 | +0.3574 | **+0.3825** | [+0.3532, +0.4108] |
| Itraconazole | 3,819 | +0.3532 | **+0.3843** | [+0.3557, +0.4132] |
| Posaconazole | 3,819 | +0.3527 | **+0.3616** | [+0.3315, +0.3899] |
| Voriconazole | 3,819 | +0.3165 | **+0.3562** | [+0.3259, +0.3858] |

Note that the within-position correlation is **higher** than the raw one in
every drug. Position is not inflating this number; it was slightly masking it,
which is the opposite of what the registration predicted.

## Controls

| drug | ESM | identity (leave-one-out) | difference | 95% CI of difference |
|---|---|---|---|---|
| Clotrimazole | +0.3968 | +0.3326 | +0.0642 | [+0.0288, +0.0964] |
| Fluconazole | +0.3857 | +0.3150 | +0.0707 | [+0.0365, +0.1029] |
| Isavuconazole | +0.3825 | +0.3017 | +0.0808 | [+0.0506, +0.1112] |
| Itraconazole | +0.3843 | +0.3100 | +0.0743 | [+0.0399, +0.1061] |
| Posaconazole | +0.3616 | +0.2784 | +0.0832 | [+0.0493, +0.1165] |
| Voriconazole | +0.3562 | +0.2950 | +0.0612 | [+0.0263, +0.0961] |

Shuffled coefficients within position: all six inside the +/- 0.03 tolerance.

**Two faults in my first version of these controls, both found before reporting,
both of which had favoured ESM.** The identity baseline was first fitted on the
coefficients it was then correlated against, so every point carried its own
value -- the identical leak that inflated v1.28's baseline, made a second time.
It read +0.4871 and beat ESM, which would have returned UNINFORMATIVE. Corrected
to leave-one-out it reads +0.2784 to +0.3326. Separately, identity was computed
on one drug and compared against ESM's **best** drug, the comparison most
favourable to ESM, with no test of whether the gap exceeded noise. Each drug is
now compared against itself, and the difference bootstrapped by resampling
positions so the two predictors stay paired on identical rows.

## What this does and does not establish

**Does:** ESM-2 650M tracks quantitative azole fitness within a position,
consistently across six azoles, beyond both position and residue identity. The
margin over identity is small -- +0.061 to +0.083 -- but it is in the same
direction in all six drugs with every CI excluding zero.

**Does not:** rescue the binary task. v1.30's negative stands; within-position
discrimination of the thresholded label remains at chance. What the continuous
response recovers is magnitude, not class.

The absolute values, 0.36 to 0.40, sit in the ordinary range for ESM-2 650M on
deep-mutational-scanning benchmarks. The registration set the bar below typical
published performance and said in advance that clearing it should read as
unremarkable. It should. This is a competent zero-shot predictor behaving as
expected on a gene where that had not been checked, not an unexpected result.

**The registration's stated expectation was wrong in both directions**, and
that is recorded rather than smoothed: it predicted a negative primary and an
inflated secondary, and the primary passed while the secondary came in lower
than the primary.

## Reproducibility

Two independent runs give identical point estimates for every drug, every
identity comparison and the verdict. The difference CIs advance between runs
because they draw from a shared RNG stream by construction; the estimates they
bracket do not move.

```
python examples/analyse_erg11_selection_coefficient.py \
  --llr data/validation/erg11_esm/erg11_esm_llr.tsv \
  --out data/validation/erg11_esm/selection_coefficient_result.json
```

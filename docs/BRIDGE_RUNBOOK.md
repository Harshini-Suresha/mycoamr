# Bridge runbook: from landed kernels to the finding

Written 2026-12-21 while the calling kernels run. It records the exact
commands and the rules for each bridge, so nothing is decided when the
data lands and nothing is lost to improvised choices.

## Where things stand (2026-12-21 00:21 UTC)

| | state |
|---|---|
| cohort batches 2, 5, 6 | RUNNING since 2026-12-20 17:54 UTC (~17 GB each) |
| Kaggle 12 h cap | ~05:54 UTC. A timeout loses only the in-flight run: the kernel skips runs whose `windows/<run>.windows.tsv` and `<run>.qc.json` already exist, so a re-push resumes. |
| atlas kernels | 1 landed; 2 of 4 running; 3 errored (re-push queued behind the 5-session cap) |
| cohort VCFs | 0 of 83 |

## The rules (all registered before these data existed)

1. **Run each test once and report whatever it says.** v1.16's architecture
   test, v1.18's isolate-level head-to-head and v1.19's call-level test are
   pre-registered; re-running after a look, retuning after a look, or adding
   a cohort after a look turns a registration into a search.
2. **Bridge A is run by the integrator, not by hand.**
   `kaggle/integrate_ctropicalis_atlas.py` merges the four kernels and, when
   the merge is complete, invokes `examples/loh_architecture_predicts_loss.py`
   once with the registered arguments and records the verdict. Do not run
   that script separately, and do not touch the kernels or merge while they
   run.
3. **Partition B has answered its questions and is not reused.**
4. **"Not evaluable" is declared, never reported as a null** (v1.16
   thresholds: fewer than 3 distinct atlas windows or fewer than 10 locus
   observations).

## Bridge B on cohort 1 (needs only the cohort VCFs)

When the cohort batches land and the VCFs are integrated into
`data/ctropicalis/vcf/` (one `{run}.csq.vcf.gz` plus `{run}.cov.bed` per
isolate):

```sh
# 1. Primary frame (national survey) and the per-call rows for v1.19.
python examples/build_p_no_wt_input.py \
    --results data/ctropicalis/vcf --frame national_survey \
    --out data/validation/bridge_b/ctp_primary.tsv \
    --calls-out data/validation/bridge_b/ctp_calls.tsv

# 2. The labelled enrichment-affected secondary frame (own file, own family).
python examples/build_p_no_wt_input.py \
    --results data/ctropicalis/vcf --frame all \
    --out data/validation/bridge_b/ctp_secondary.tsv

# 3. v1.18 isolate level (primary), with the registered censored-MIC sensitivity.
python examples/p_no_wt_predicts_mic.py --input data/validation/bridge_b/ctp_primary.tsv \
    --out data/validation/p_no_wt_predicts_mic_ctp.md \
    --json data/validation/p_no_wt_predicts_mic_ctp.json
python examples/p_no_wt_predicts_mic.py --input data/validation/bridge_b/ctp_primary.tsv \
    --exclude-censored --out data/validation/p_no_wt_predicts_mic_ctp_nocensored.md \
    --json data/validation/p_no_wt_predicts_mic_ctp_nocensored.json

# 4. v1.19 call level.
python examples/p_no_wt_predicts_mic_calls.py \
    --calls data/validation/bridge_b/ctp_calls.tsv \
    --isolates data/validation/bridge_b/ctp_primary.tsv \
    --out data/validation/p_no_wt_predicts_mic_calls.md \
    --json data/validation/p_no_wt_predicts_mic_calls.json
```

Then update the manuscript and the provenance table, and commit the outputs
with the plan SHA each file records.

## What each outcome can honestly say

| outcome | finding |
|---|---|
| v1.18/v1.19 positive on cohort 1 | P(no WT) is clinically meaningful at n≈83: finding ~9.0 |
| architecture test *supported* | the concentration result becomes mechanistically consequential: ~9.0 on its own |
| both positive | ~9.5 |
| either null | report it; finding stays ~7.0-7.5 |
| *not evaluable* | declared; finding unchanged, resistance link untested |

## What no further work in this repository can fix

- **Prediction 3's clustering concern**: settling it needs more *patients*,
  i.e. a different cohort, not more isolates.
- **5 kb window sensitivity**: possible only by re-calling from reads
  (`workflow/`), competing for the same compute.
- **Bridge C** (C. auris generality): weeks of calling.
- **Independent statistical review**: a second human statistician.

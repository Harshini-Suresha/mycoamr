
## All eight ONT het-calling benchmarks settled — 2027-01-02

All eight kernels (`mycoamr-ont-het-calling-benchmark-i` through `-p`) report
COMPLETE on Kaggle. Benchmark `m` is the version 2 re-push, after the first
attempt died on an ENA filereport SSL failure that was fixed by baking both
accessions into `PRERESOLVED`. The outputs for `m`, `o` and `p` had never been
retrieved and are added here; `l` had already been pulled to
`data/validation/ont_het_benchmark_SAMN17317142.json` and is byte-identical.

Eight distinct samples, best F1 per sample (the `matched_model` reruns are
listed in the directory and score at or below the primary run in every case):

| sample | F1 | precision | recall | verdict |
|---|---:|---:|---:|---|
| SAMN53807987 | 0.9304 | 0.9309 | 0.9299 | UNLOCK |
| SAMN53807991 | 0.9296 | 0.9365 | 0.9227 | UNLOCK |
| SAMN53807993 | 0.9253 | 0.9324 | 0.9182 | UNLOCK |
| SAMN53807995 | 0.9253 | 0.9321 | 0.9185 | UNLOCK |
| SAMN53807994 | 0.9192 | 0.9205 | 0.9180 | UNLOCK |
| SAMN53807997 | 0.9156 | 0.9280 | 0.9035 | UNLOCK |
| SAMN17317142 | 0.8904 | 0.9530 | 0.8355 | PARTIAL |
| SAMN53807988 | 0.8634 | 0.9130 | 0.8189 | PARTIAL |

**Six of eight clear the F1 >= 0.90 bar; two do not.**

### This is not yet an unlock, and saying so would be post hoc

`UNLOCK_F1 = 0.90` is defined in
`kaggle/make_ont_het_calling_benchmark_kernel.py:65` and is a **per-sample**
verdict. Neither `ANALYSIS_PLAN.md` nor `docs/LONGREAD_VALIDATION_PLAN.md`
states how many samples must clear it before the phase measurement may be
extended to the 40 ONT-only isolates. There is no registered aggregation rule.

Choosing one now, with 6 of 8 passing already visible, is exactly the move the
analysis discipline here exists to prevent. So the extension stays blocked
until a rule is written down and the reason for that particular rule is
recorded. Two candidate rules, neither yet adopted:

- every benchmarked sample clears 0.90 — **fails now**, 2 of 8 below;
- a pre-stated majority or a pooled F1 across samples — **would pass**, but
  picking it after seeing which rule passes is the fallacy itself.

The two failures are also not random: SAMN17317142 has precision 0.953 against
recall 0.8355, and SAMN53807988 precision 0.913 against recall 0.8189. Both
fail on **recall**, not precision — ONT is missing true heterozygous sites
rather than inventing them. That direction matters for the phase estimate,
because missing het sites thin the pairs that the trans measurement is built
from, and it is the thing any aggregation rule has to take a position on.

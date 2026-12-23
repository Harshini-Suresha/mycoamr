# v1.16 architecture test — NOT EVALUABLE, declared not reported as a null

**The test could not be run. It did not fail.** Single attempt, 2026-12-23,
on the completed *C. tropicalis* atlas. The distinction is the whole point of
this file, and v1.16 fixed it in advance.

Artifact: `ctropicalis_architecture_v1_16.json`.

## Why it is not evaluable

v1.16's rule: *not evaluable* when the cohort's covered resistance loci fall
in **fewer than three distinct atlas windows**, or fewer than 10 locus
observations survive coverage filtering.

| quantity | value | threshold |
|---|---|---|
| distinct atlas windows the loci fall in | **1** | **< 3 → not evaluable** |
| locus observations surviving coverage | 10 | >= 10, met |
| distinct genomic positions | 2 | — |
| patients contributing | 10 of 83 | — |
| in LOH / not in LOH | 1 / 9 | — |

**One window.** The predictor is the atlas LOH frequency of the window a
locus falls in; with every locus in one window the predictor has no variance
and the comparison is empty.

## The primary number is an artifact and must not be quoted

`primary.difference` is 0.0, with mean atlas frequency 0.0294 both inside and
outside LOH and a cluster interval of (-3.5e-18, 0.0). That is not a null
result. It is what a comparison returns when both arms are the same single
window, and the interval's width is floating-point noise. The script carries
its own guard in `testable.note` — *"a difference of zero then means the test
could not be run, not that the prediction failed. Read this field before the
primary."*

## This is the second attempt to hit the same wall

v1.16 was registered precisely because the *C. albicans* attempt met this
outcome at one window, and it says the outcome *"must be declared rather than
reported as a null."* The *C. tropicalis* attempt, on a different species, a
different assembly and a cohort five times larger, has met it again.

The cause is the cohort, not the atlas. The atlas is adequate: 34 runs, 1,469
windows carrying a frequency. Across **83 isolates the cohort carries covered
resistance loci at just 2 distinct positions**, and those sit in one 10-kb
window. The manuscript's stated requirement — a cohort carrying resistance
variants in several genes at once, on the same assembly as an atlas — is met
on the atlas side and not on the cohort side.

## Independence, verified rather than assumed

- `design.overlap` is **empty**: no atlas run appears in the cohort.
- The 34 usable atlas runs span **34 distinct studies**, one run per study as
  registered, and `PRJNA865384` — the cohort's study — is excluded in full.

So the test was set up correctly. It simply has nothing to measure.

## What this means for the claims

The architecture-to-resistance link is **undecided**, now on two cohorts. No
claim that LOH architecture predicts resistance-locus homozygosity may be
made in the manuscript, and no null may be claimed either. On present public
data the question is not answerable: it needs a cohort whose isolates carry
resistance variants across several genes, which neither the Ford serial
cohort nor the Keighley survey supplies.

## Derived input, recorded

`data/keighley2022_architecture_manifest.tsv` was derived from
`data/keighley2022_ctropicalis_mic.tsv` to supply the columns the cohort
loader requires. `patient` is set equal to `isolate`: the survey has 83
distinct isolate IDs, run accessions and biosamples, so it carries one
isolate per patient and the patient-cluster bootstrap correctly degenerates
to an isolate bootstrap. No phenotype value was altered.

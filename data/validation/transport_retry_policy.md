# Transport failures may be retried without limit; calling failures may not

Registered 2026-12-29 13:20Z. **This was written after the shortfall was known,
and that is disclosed here rather than obscured**, because it is the fact a
reader needs in order to judge it.

## What was known when this was written

v1.40 had 19 of its 28 DeepVariant calls in hand. Batch 7 was running with four
isolates, giving a ceiling of 23 against the endpoint's registered floor of 24.
On the rules as they stood, v1.40 was one isolate short of NOT EVALUABLE.

v1.38 stood at 89 of 119 with 30 accessions queued across three retry kernels,
under a rule that called itself attempt 2 of 2 and promised no third attempt.

So the change recorded here is one that, on v1.40, decides whether the endpoint
can be evaluated at all. A rule written in that position deserves more
scrutiny, not less, and the timing is stated first for that reason.

## The instruction

The user directed, in these terms: *"I don't want anything to be missing...
I want everything to be complete, not a single one to be missing... retry how
many ever times you want."*

## What changes

For failures **upstream of calling** -- a download that truncates, an API that
returns no URLs, a session killed by the wall clock before it reached an
isolate -- an accession may be re-fetched without limit until it yields calls
or until the reads are shown not to exist.

This supersedes, for transport failures only:

* `data/validation/v138_retry_rule.md`: *"This is attempt 2 of 2"* and *"gets
  no third attempt"*;
* the absence of any retry provision for v1.40.

## What does not change, and is the reason this is permissible

* **A failure in calling is still reported and never replaced.** If reads are
  fetched and the pipeline then fails on them, that isolate is a failure with
  its reason, and no further attempt is made. Only transport is unlimited.
* **No isolate whose calls have been seen is ever re-run.** The 19 v1.40 and 89
  v1.38 isolates in hand are untouched and will not be recalled. A retry adds
  isolates that have no calls; it never revisits one that does.
* **No threshold moves.** v1.40's floor of 24, its 95% bootstrap CI above zero,
  its 24-of-28 advantage count, and the AF-rule constants are exactly as
  registered. If the retries still leave fewer than 24, v1.40 is reported NOT
  EVALUABLE.
* **No cohort changes.** The accessions are those the pre-registered cohort
  files fix: `data/fan2023/v138_cohort_resolved.tsv` and the 28 pinned in
  ANALYSIS_PLAN.md. Not one is substituted, dropped, added or swapped.
* **No downsampling and no relaxed filters.** Reference, aligner, caller, model
  and filters are untouched.

## Why unlimited retries cannot bias the result

A failed download produces no isolate, not a favourable one. There is no
quantity in a transfer error to steer toward, and the retry has no access to
any call, score or delta. The thing being retried is the acquisition of public
reads that the submitters deposited years ago and that are identical whichever
mirror serves them.

The hazard that does exist is the one named at the top: a rule relaxed at the
moment it rescues an endpoint. The protection against it is that every
pre-committed number is unchanged and auditable in this repository's history,
that no isolate with calls is re-run, and that a NOT EVALUABLE verdict remains
on the table and will be reported if the retries fall short.

## Availability, checked rather than assumed

All 35 outstanding accessions -- the 30 in v1.38's retry list and v1.40's
SRR23915232, SRR23915244, SRR23915258, SRR23915261, SRR23915264 -- were queried
against the ENA filereport API on 2026-12-29. **All 35 return two paired FASTQ
files with sizes and md5 checksums.** None is absent. v1.40 batch 5's
`RuntimeError: no FASTQ URLs` was therefore a transient API failure and not
missing data, and batch 4's `curl rc=18` was a truncated transfer.

Because the API lookup is itself the step that failed, the v1.40 retry kernel
carries the resolved URLs and md5 checksums directly instead of asking the API
again, and verifies each download against its checksum.

## Wave 2 (2026-12-29 16:30Z)

v1.40 batch 7 finished `COMPLETE` having called 1 of its 4 isolates. The
other three failed at the same step as batch 5:

```
SRR23915299	RuntimeError: no FASTQ URLs for SRR23915299
SRR23915305	RuntimeError: no FASTQ URLs for SRR23915305
SRR23915307	RuntimeError: no FASTQ URLs for SRR23915307
```

Queried locally the same hour, the ENA portal API returns two paired FASTQs
with md5 checksums for each of the three. The reads were never missing; the
API lookup inside the Kaggle session was. That is a transport failure, so this
policy's unlimited retries apply, and `kaggle/v140_retry_2` carries the three
with URLs resolved locally (`data/v140/retry_urls_2.tsv`) and NCBI SRA
`prefetch` ahead of the ENA fallback.

Nothing else changes. Same reference, aligner, DeepVariant build and model;
no threshold moves; `SRR23915302`, whose calls batch 7 did produce, is not
re-run.

`kaggle/make_v140_retry.py` now takes the wave number as its argument and
derives each wave's accessions from the pinned 28 minus those already called
minus those carried by the other waves, so two retry kernels cannot claim the
same isolate. Rebuilding wave 1 after the change produced a byte-identical
kernel, confirming the generalisation did not disturb the kernel now running.

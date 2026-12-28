# v1.36: batch 1 is the only MiSeq batch, and that is a confound

Recorded 2026-12-27, while batch 1 was still running, before any verdict
existed. Nothing here changes the registration or its thresholds.

## Why batch 1 ran long

It is not stuck. Its four isolates carry roughly 470-530 bp per read against
~300 bp everywhere else in the 28:

| isolate | instrument | read length | coverage |
|---|---|---:|---:|
| SRR11235415 | Illumina MiSeq | 530 bp | 124x |
| SRR11235420 | Illumina MiSeq | ~510 bp | 114x |
| SRR11235431 | Illumina MiSeq | ~489 bp | 118x |
| SRR11235432 | Illumina MiSeq | 470 bp | 124x |
| SRR11347407 | NextSeq 500 | 298 bp | 42x |
| SRR13587587 | Illumina HiSeq 2500 | 300 bp | 159x |
| SRR12969466 | Illumina NovaSeq 6000 | 300 bp | 300x-ish |

Coverage does not explain the runtime: a completed isolate (SRR13587587) is
deeper than any of batch 1. Read length does. bwa mem and DeepVariant's
make_examples both do more work per base on long reads, and DeepVariant's WGS
model is trained on ~2x150 Illumina, so 2x250/2x300 MiSeq data is off the
distribution the model was fitted to.

## Why this matters for the result, not just the schedule

The registration anticipated exactly this class of problem: it asks for
per-study spread alongside the pooled slope because "a slope below 1 could
track library preparation rather than the representation".

That worry now has a specific shape. The 28 isolates split 24 / 4, and the 4
are not merely a different study -- they are the only MiSeq isolates, the only
long-read isolates, and the only isolates off the DeepVariant model's training
distribution. Those three differences are perfectly confounded with each other
and with the study.

So if batch 1's isolates behave differently from the other 24, that difference
cannot be attributed to difficulty, to the posterior, or to the study
separately. Whichever way the registered test lands, the per-study breakdown it
already reports should be read with this in mind, and the paper should say so
rather than report a pooled slope alone.

This also bears on the 4 prior isolates: three are Coste 2007, a cohort the
user asked not be used as validation and which is included here only because
they chose to score as registered. The 28 therefore contain two separate
provenance caveats, not one.

## GPU quota, tested 2026-12-28 00:20 UTC

Checked rather than assumed, on the thought that a new week might have reset
it: a GPU-flagged push still returns "Maximum weekly GPU quota of 30.00 hours
reached". The window had not rolled over on 28 December, so the 30 hours spent
by v1.38 batches 1-4 (batches 3 and 4 alone ran ~11 h each) still bind. The
test kernel was reverted to CPU immediately.

Consequence: the two GPU session slots stay unusable, and all remaining work
-- v1.37 b13 and v1.38 b7-10 -- runs through the five CPU slots.

## GPU quota retested 2026-12-28 13:20 UTC

Still "Maximum weekly GPU quota of 30.00 hours reached", nine hours after the
previous test and two days after the hours were spent. The window is not a
calendar-week reset on the 1st or on Monday; the last completions were dated
Saturday 26 December, which fits a Saturday boundary, so the next opening is
most likely Saturday 2 January. Retest then rather than assume.

The test kernel (v1.38 batch 10) was reverted to CPU immediately both times.

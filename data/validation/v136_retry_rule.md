# v1.36: what may be retried, fixed before any verdict exists

Written 2026-12-27 22:55 UTC, while batch 1 was still RUNNING and before
`v136_slope.json` existed. No verdict has been seen by anyone. That is what
makes this a rule rather than a reaction.

## The distinction that matters

The registration forbids one thing precisely: "Any isolate whose kernel fails
is reported as a failure with its reason and is **not** replaced by another,
because replacing failures with successes is how a curated set is built by
accident."

That prohibits **substitution** -- swapping a failed isolate for a different
one. It does not prohibit **re-running the same accession**. Re-running
SRR11235415, SRR11235420, SRR11235431 and SRR11235432 cannot curate the set,
because they are the same four isolates the plan fixed in advance and no
result for them has been seen.

Hitting Kaggle's 12-hour session ceiling is a platform limit, not a property
of the data. The reads are fine; the clock ran out, and it ran out because
these are the only MiSeq long-read isolates in the 28 (see
v136_platform_note.md), which makes them slower per base.

## The rule, fixed now

1. **Scoring happens once, on the final set.** The scorer must NOT be run on
   24 isolates while a retry of the same four is still possible. Scoring a
   short set, seeing NEGATIVE, then retrying to improve it is precisely the
   forbidden move, and it is forbidden even though each step would look
   defensible on its own.
2. **At most two further attempts** at those four accessions. Fixed here, in
   advance, so "try again" cannot become unbounded.
3. **Attempts must not change the pipeline**, the reference, or the isolates.
   The only permitted change is how many isolates share one kernel, which is
   scheduling, not method.
4. **After the attempts are spent, score whatever exists**, with every
   incomplete isolate reported as a failure and not replaced, and the
   24-of-28 bar unmoved.

## Why splitting, not "more time"

Kaggle's 12 h ceiling cannot be extended. But batch 1 packs four isolates into
one session, and at MiSeq read lengths four do not fit. One isolate per kernel
gives each roughly 3-4 h of the 12 h, with ample margin.

This changes no registered quantity. Which accessions are called, how they are
called, and what is tested are untouched; only the number of isolates per
session differs, and that is invisible to the result.

## Slot priority, decided 2026-12-27 23:02 UTC

The retries compete with v1.37 and v1.38 for freed CPU slots -- an earlier
commit message said they "cannot displace" those batches, which was true only
in the narrow sense that nothing running is killed, and glossed the fact that
nine kernels now wait for slots that free one at a time.

The v1.37 and v1.38 queue runners are therefore paused until the four retries
are pushed. The reason is priority, not convenience: v1.36 cannot be scored at
all until those four isolates resolve, whereas v1.37 and v1.38 only progress
more slowly. Their remaining batches lose queue position, nothing else.

This is a scheduling decision and touches no registered quantity.

## Amendment, 2026-12-28 12:10 UTC: the download mirror is not the method

Attempt 1 failed on the fetch, not the pipeline. ENA's FTP truncated the
transfer for SRR11235432 twelve times over ~75 minutes (curl rc=18), leaving a
66 MB .part file. No reads were obtained, so nothing was aligned or called and
no result for this isolate has been seen by anyone.

Attempt 2 will fetch the same accession from NCBI SRA (prefetch/fasterq-dump)
instead of EBI. Rule 3 above says attempts "must not change the pipeline, the
reference, or the isolates", and I am naming this amendment rather than
reading that clause loosely, because quietly widening one's own rule after a
setback is exactly the failure the rule exists to prevent.

The reasoning for allowing it:

* the accession is unchanged -- SRR11235432, as the registration fixes it;
* ENA and SRA serve the same submitted reads, so this is a mirror, not a
  different dataset;
* alignment, calling, filtering and the registered test are untouched;
* the change cannot bias the result, because the failure was a transport
  error: there is no number here to steer towards. A mis-fetch produces no
  isolate, not a favourable one.

What would NOT be permitted, and is not being done: downsampling further,
relaxing a depth or quality filter, substituting a different isolate, or
re-running after seeing this isolate's calls.

This is attempt 2 of 2. If it fails, SRR11235432 is reported as a failure, is
not replaced, and v1.36 scores on 27 with the 24-of-28 bar unmoved.

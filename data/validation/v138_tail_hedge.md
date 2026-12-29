# v1.38 tail hedge: pre-emptive cover for the 12-hour ceiling

*Plan SHA-256 immediately before this line was added:* `b2d32f2278bd191a488a9665c723e0cff1f4eef783489aaad7659d16cf7d78fa`

Registered 2026-12-29 17:05Z, **before the kernel was built and before any of
its results existed**.

## Why

v1.38's two running retries carry 12 isolates each. The measured per-isolate
cost for this pipeline is about 1.04 h: batch 9 reached isolate `[11/12]` at
41,144 s (11.42 h) before Kaggle's 12-hour session ceiling ended it. Twelve
isolates therefore cost roughly 12.5 h, which is over the ceiling, so the last
one or two isolates of each retry are expected to be cut off mid-run.

A fifth concurrent CPU slot is free and has nothing else to do: v1.40's 28 and
v1.38's 119 are already fully covered by the four running kernels, so there is
no uncovered isolate to put in it. Rather than leave it idle through a failure
that is predictable from measured timings, it carries the isolates most likely
to be cut off.

## What it carries

The last three isolates of each running retry, in the order those kernels
process them -- six in all:

| source | isolates |
|---|---|
| `v138-sra-retry-1` tail | `SRR23915401` `SRR23915425` `SRR23915426` |
| `v138-sra-retry-2` tail | `SRR23915464` `SRR23915467` `SRR23915671` |

Six isolates cost about 6.3 h, comfortably inside the ceiling.

## The rule for duplicate results, fixed in advance

These six may be produced twice: once by the parent retry if it does reach
them, once here. **The parent retry's result is authoritative in every case.**
The hedge's copy is used only for an isolate the parent did not produce, and
is otherwise discarded unread.

This is deliberately not a rule about which result looks better, and it does
not rest on the pipeline being bit-for-bit deterministic. Whichever result the
parent produced is the one that counts, so there is no choice to make after
seeing the data, and no way for this hedge to improve a number. If both copies
exist and disagree, the disagreement is reported in this file and in the
manuscript rather than resolved silently.

## What does not change

Same reference, aligner, caller, annotator and tool versions as every other
v1.38 batch; the cohort stays at 119; no isolate whose calls have already been
seen is re-run; no threshold moves. Governed also by
`data/validation/transport_retry_policy.md`.

## Outcome: the prediction this hedge rested on was wrong (2026-12-29 18:4xZ)

`v138-sra-retry-1` finished **12 of 12** in 19,119 s, which is 5.31 h, or
**0.44 h per isolate** -- not the 1.04 h this file predicted from batch 9. The
estimate was drawn from an ENA-fed batch, and NCBI SRA `prefetch` turns out to
be roughly two and a half times faster at the fetch step, so twelve isolates
fit inside the ceiling with hours to spare.

The ceiling therefore never bit, and the hedge was unnecessary. Three of its
six isolates (`SRR23915401`, `SRR23915425`, `SRR23915426`) were produced by
retry 1, so under the rule fixed above those three are settled by the parent
and the hedge's copies are discarded unread. The other three are retry 2's
tail, which on the same measured rate retry 2 is expected to reach as well.

This is recorded rather than quietly dropped because the hedge was justified
here on a number, and that number was wrong by a factor of 2.4. It cost an
otherwise idle slot and changed no result: the rule gave the parent authority
in advance, so no hedge output can enter the cohort while its parent has a
call. The per-isolate cost for SRA-fed v1.38 runs is 0.44 h, and that is the
figure any later capacity decision should use.

## Final outcome: the hedge contributed nothing, as intended

`v138-sra-retry-2` also returned **12 of 12**, in 20,607 s (5.72 h, 0.48 h per
isolate), confirming the corrected rate. **v1.38 is complete at 119 of 119**,
119 files, 119 unique isolates, 0 corrupt, 0 duplicates.

All six of this hedge's isolates were produced by their parent retries, so
under the rule fixed before it was built, **all six hedge copies are discarded
unread and none enters the cohort.** The hedge changed nothing about the
result, which is the outcome the rule was written to guarantee.

## The hedge finished, and it bought one thing after all (2026-12-29)

`v138-tail-hedge` completed and produced all six of its isolates. All six
parents had already produced calls, so under the rule fixed before this
kernel was built **none of its output enters the cohort**; v1.38 remains the
119 files recorded above. Its output was pulled outside the cohort tree, to a
scratch directory, so it cannot be picked up by the flat-directory assembly
the scorer reads.

The rule also requires that a disagreement between the two copies be reported
rather than resolved silently. There is none:

| isolate | parent records | hedge records | content |
|---|---|---|---|
| `SRR23915401` | 87,454 | 87,454 | **identical** |
| `SRR23915425` | 92,912 | 92,912 | **identical** |
| `SRR23915426` | 89,861 | 89,861 | **identical** |
| `SRR23915464` | 95,668 | 95,668 | **identical** |
| `SRR23915467` | 92,997 | 92,997 | **identical** |
| `SRR23915671` | 94,965 | 94,965 | **identical** |

md5 of the data records, parent against hedge, agrees in all six.

**Six of six isolates reproduced byte-for-byte in a separate Kaggle session,
fetched independently from NCBI SRA, aligned and called from scratch.** That
is an unplanned but real reproducibility demonstration for the v1.38 calling
path: same reads from the archive, same pipeline, same bytes out, on
different machines at different times.

It does not rescue the decision to build the hedge -- that rested on a
per-isolate cost which was wrong by 2.4x, as recorded above -- and it changes
no result. It is reported because it is evidence worth having, not because it
justifies the kernel after the fact.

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

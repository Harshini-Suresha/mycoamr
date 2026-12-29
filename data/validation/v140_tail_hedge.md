# v1.40 tail hedge: the isolates retry 1 may not reach

*Plan SHA-256 immediately before this line was added:* `b2d32f2278bd191a488a9665c723e0cff1f4eef783489aaad7659d16cf7d78fa`

Registered 2026-12-29, **before the kernel was built and before any of its
results existed**.

## Why, and how confident this is

v1.40's per-isolate cost, measured across the four batches that called all
four of their isolates:

| batch | total | per isolate |
|---|---|---|
| 1 | 7.82 h | 1.95 h |
| 2 | 8.72 h | 2.18 h |
| 3 | 10.18 h | 2.54 h |
| 6 | 9.01 h | 2.25 h |

DeepVariant, not the download, dominates that figure, so unlike v1.38 the
switch to NCBI SRA does not shorten it.

`v140-retry-1` carries five isolates. At the mean 2.23 h that is 11.2 h
against a 12-hour ceiling, and the spread matters more than the mean: on
batch 1's rate a fifth isolate lands at about 9.8 h and finishes, on batch 3's
at about 12.7 h and is cut. **This is a marginal call, not a confident
prediction, and it is recorded as marginal.**

The previous hedge, `data/validation/v138_tail_hedge.md`, was justified on a
single batch's rate and that rate was wrong by a factor of 2.4. This one rests
on four batches that agree within ±0.3 h, which is why it is being made at
all; it would not be worth making on one.

## What it carries

The last two isolates of `v140-retry-1`'s run order:

| | |
|---|---|
| `v140-retry-1` order | `SRR23915232` `SRR23915244` `SRR23915258` **`SRR23915261`** **`SRR23915264`** |
| hedge carries | `SRR23915261` `SRR23915264` |

Two isolates cost about 4.5 h plus setup, comfortably inside the ceiling.

`v140-retry-2` carries three isolates, about 6.7 h, and is not at risk, so
nothing of its is hedged.

## The rule for duplicate results, fixed in advance

**`v140-retry-1`'s result is authoritative in every case.** The hedge's copy
is used only for an isolate retry 1 did not produce, and is otherwise
discarded unread. This is not a rule about which result looks better and does
not rest on the pipeline being bit-for-bit deterministic, so there is no
choice to make after seeing the data and no way for this hedge to move a
number. If both copies exist and disagree, the disagreement is reported here
and in the manuscript rather than resolved silently.

## What does not change

Same reference (`ab3ff7d089c5089d`), aligner, DeepVariant build and model as
every other v1.40 batch; the cohort stays at the pinned 28; no isolate whose
calls have already been seen is re-run; no threshold moves. The AF-rule
constants and the floor of 24 scorable isolates are untouched. Governed also
by `data/validation/transport_retry_policy.md`.

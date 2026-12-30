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

## Amendment: extending the hedge to retry 1's whole payload (2026-12-29)

Registered **before the second hedge kernel was built**.

`v140-retry-2` returned 3 of 3 with no failure, putting v1.40 at **23 of 28**
— one short of the registered floor of 24 scorable isolates. Every one of the
five still outstanding sits in `v140-retry-1`, so a single kernel failing now
takes the endpoint below its floor and makes it NOT EVALUABLE.

Two of those five are already hedged above. This amendment adds a second
hedge carrying the other three, `SRR23915232` `SRR23915244` `SRR23915258`,
in the slot `v140-retry-2` has just freed. Together the two hedges then cover
retry 1's entire payload, so v1.40 reaches 28 even if retry 1 produces
nothing at all.

These three are retry 1's *first* three in run order and so are the least
likely to be cut by the ceiling. The justification here is therefore not the
ceiling but single-point-of-failure: v1.40 has already lost isolates in
batches 4, 5 and 7, three of its seven batches, so a kernel returning less
than its full payload is this endpoint's normal case rather than its worst
case. Three isolates cost about 6.7 h plus setup.

**The rule is unchanged and still fixed in advance: `v140-retry-1` is
authoritative in every case, and a hedge copy is used only for an isolate
retry 1 did not produce.** No threshold moves — the floor of 24, the AF-rule
constants and the pinned 28 are untouched, and this changes only how many
kernels are trying, not what counts as a result.

## The hedge delivered, and v1.40 cleared its floor (2026-12-29)

`v140-tail-hedge` completed with both isolates called, 108,263 and 107,658
records, no failures. `v140-retry-1` had not reached them, so under the rule
fixed above these two copies are the ones in use **for now**, and v1.40 stands
at **25 of 28 — above the registered floor of 24.** The endpoint is evaluable.

| | |
|---|---|
| from a parent batch or retry | 23 |
| from `tail_hedge`, parent still running | `SRR23915261` `SRR23915264` |
| still outstanding | `SRR23915232` `SRR23915244` `SRR23915258` |

**Both copies can now exist on disk, so the rule needed enforcing in code
rather than in prose.** `examples/make_v140_isolates.py` selected the
alphabetically first match, under which `retry_1` happens to sort before
`tail_hedge` and the parent would have won by accident of naming. It now
chooses explicitly: any directory whose name does not contain `hedge` is
preferred, and a hedge copy is used only when no parent copy exists. The
script reports which isolates came from a hedge on every run, so this cannot
become invisible.

If `retry-1` later produces `SRR23915261` or `SRR23915264`, its calls replace
these without any decision being taken, which is what the rule was for. The
two copies are not compared first and the better-looking one is not chosen;
the parent simply wins.

## Amendment 3 — final outcome of hedge h2 (2026-12-30)

Retry 1 completed with **5 of 5 called and zero failures**, including all
three accessions hedge h2 carried (SRR23915232, SRR23915244, SRR23915258) and
both that hedge h fed in earlier (SRR23915261, SRR23915264). Under the rule
fixed above, the parent retry is authoritative in every case, so:

- **No hedge copy was used.** `data/v140/isolates.json` sources all 28
  orthogonal calls from parent batches and retry 1; a check for any path
  containing `hedge` returns nothing.
- Hedge h's two copies, pulled and verified earlier, were **discarded
  unread** for scoring purposes, exactly as hedge h's own copies were in the
  v1.38 hedge.
- Hedge h2 was **still RUNNING when retry 1 landed** and is therefore
  redundant. It was not cancelled: stopping a session is the user's action
  through the web UI, and leaving it to finish costs nothing but a slot.
  Whatever it produces cannot enter the scored set.

The marginal call recorded above — hedging on 2.23 h/isolate against a
12-hour ceiling, with retry 1 predicted at 11.2 h — resolved in the parent's
favour. As with the v1.38 hedge, the hedge turned out not to be needed. That
is recorded as the outcome, not as a reason the hedge was wrong to register:
the prediction was marginal when made and the cost of being wrong was the
endpoint.

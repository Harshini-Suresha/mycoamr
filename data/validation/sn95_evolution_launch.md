# SN95 evolution calling — Kaggle launch record

*Protocol: `sn95_evolution_protocol.md` (registered before pushing).
Generator: `kaggle/sn95_evolution_calling/make_push_dirs.py` (clones the Ford
genome-wide notebook; push dirs are git-ignored and regenerable).*

## Smoke kernel passed

`sn95-evolution-call-b0` (version 1) completed in ~8 minutes. Both smoke
runs produced consequence-annotated VCFs, coverage tracks and depths rows
(retrieved to `data/sn95_evolution/calling/out/`, smoke depths in
`depths_b0_smoke.tsv`):

| run | role | mean depth | covered windows (of ~1428) | variants |
|---|---|---:|---:|---:|
| SRR36652825 | evolved (smallest run) | 6.8× | 2 | 54,824 |
| SRR36652814 | untreated SC5314 parent | 15.2× | 696 | 72,270 |

Depths are low because the smoke deliberately used the two smallest runs;
the pipeline (HTTPS ENA download, attached `calb-sc5314-reference` dataset,
bwa + bcftools csq, coverage) works end to end. Smoke isolates are
re-called in their registered full batches (batch 4 and batch 1
respectively); the smoke outputs are not used in scoring.

## Full batches pushed

| kernel | runs | Gbase | status at launch |
|---|---:|---:|---|
| `sn95-evolution-call-b1` | 8 | 12.2 | RUNNING |
| `sn95-evolution-call-b2` | 8 | 12.3 | RUNNING |
| `sn95-evolution-call-b3` | 8 | 12.1 | RUNNING |
| `sn95-evolution-call-b4` | 9 | 12.4 | RUNNING |
| `sn95-evolution-call-b5` | 8 | 12.4 | RUNNING |
| `sn95-evolution-call-b6` | 10 | 12.2 | **NOT PUSHED — session cap** |

Batch 6 was rejected at push time with "Maximum batch CPU session count
of 5 reached". It must be pushed when a slot frees (a batch completes, or
by deleting/replacing a finished kernel — deleting is *not* recommended
while outputs are unretrieved):

```
kaggle kernels push -p kaggle/sn95_evolution_calling/push/b6
```

Regenerate the push dirs first if the working tree was cleaned:
`python kaggle/sn95_evolution_calling/make_push_dirs.py`.

Expected duration per batch, at the Ford kernel's measured rate
(~54 min per 1.85 Gbase isolate): roughly 5–7 hours typical, up to ~10
at the worst observed per-isolate rate. CPU sessions are capped at 12 h;
a timed-out batch resumes from its logged depths on re-push.

## Retrieval and scoring (when kernels complete)

For each batch: `kaggle kernels output harshinisuresha/sn95-evolution-call-b{n} -p <dir>`,
merge VCFs + coverage BEDs under `data/sn95_evolution/calling/out/`, then
score with the committed cohort layer per the protocol endpoints
(genome-wide LOH burden with the ≥95%-coverage gate; panel P(no WT)).
Scoring code is written against the retrieved outputs — it does not exist
yet, and the endpoint definitions in the protocol govern it.

## Batch 2 failed, and why — 2026-12-31 16:38

`sn95-evolution-call-b2` reached `ERROR` after all 8 of its accessions
failed at download with `RuntimeError: no FASTQ URLs for <run>`, ending in
`FileNotFoundError: /kaggle/working/depths.tsv` because the summary cell had
nothing to write. **No isolate in b2 was aligned or called**, so nothing is
lost but the slot; the batch is re-run whole, as the protocol's Guard
requires, and no isolate is moved between batches.

**The cause was not a transient ENA outage, though it looked like one.** The
resolver tries a deterministic ENA path first and falls back to the portal
API. The deterministic path was built as
`f"{int(run[-1]):03d}"` --- the run's **last digit**, zero-padded --- but
ENA's actual convention is the **last two digits**, zero-padded to three:

    SRR36652755 -> /vol1/fastq/SRR366/055/SRR36652755/   (not 005)
    SRR36652820 -> /vol1/fastq/SRR366/020/SRR36652820/   (not 000)

Checked against the portal's own `fastq_ftp` for every run in
PRJNA1394484: the last-two-digits rule is correct **153/153**, the shipped
last-one-digit rule **10/153** --- the ten being coincidences where the last
two digits are `0X`. So the deterministic path has been failing essentially
always, every run has in fact been resolved by the API fallback, and the
API was therefore a single point of failure rather than a backstop. When it
answered badly during b2's window, b2 had nothing to fall back to.

Fixed in the shared template `kaggle/ford_cohort_calling.ipynb` (the
docstring stated the wrong rule too, and is corrected), push dirs
regenerated. The corrected URL was verified live before re-pushing:
`HTTP/1.1 200 OK` for `SRR36652820_1.fastq.gz`. **Only the URL derivation
changed** --- alignment, calling, consequence annotation and coverage are
byte-identical, so b2's measurement is comparable to the other batches'.

b1, b3, b4, b5 and b6 are running the **unfixed** resolver and were
deliberately left alone: re-pushing a running kernel would discard its
progress. They are relying on the API fallback, which is working. Any of
them that fails this way is re-pushed with the fix, like b2.

Status at this point: b1, b3, b4, b5, b6 RUNNING; b2 queued for re-push
behind the 5-session cap by a watcher.

**Hardening added 2026-12-31 (generator-level).** `make_push_dirs.py` now
also embeds the ENA-resolved FASTQ URLs (`fastq_urls.json`, resolved at
generation time) and replaces runtime resolution with a dict lookup, and
the summary cell guards a missing `depths.tsv` instead of crashing when
every isolate fails upstream (b2's secondary error). The calling cells are
byte-identical to the fixed template; only the resolver cell and the
depths guard differ. A re-push of b2 from the regenerated `push/b2` was
attempted the same day and refused on the session cap (5 running), so b2
remains queued for the watcher/first free slot:
`kaggle kernels push -p kaggle/sn95_evolution_calling/push/b2`.

## All six batches settled — 2027-01-01 12:44

Every batch reports COMPLETE. Fifty of the 51 registered runs produced a
VCF and a depth row; **SRR36652820, a parent, is missing.**

Its failure is not the ENA path bug that killed batch 2's first version.
The corrected URL is live (`HTTP/1.1 200 OK`, 1,163,861,872 bytes), and
the run's `_1` mate downloaded. The `_2` mate failed six times with an
empty curl stderr, each attempt abandoning its partial file, because
`fetch_fastq` deleted the `.part` before every attempt and so never
resumed. A 1.2 GB mate on a stalled link cannot finish that way.

Retry pushed as `sn95-evolution-call-b7` (batch 7 = SRR36652820 alone),
with `-C -` resume, `--max-time 7200`, and the partial file kept when
curl fails and deleted only when the gzip test fails. If the resume also
fails, the fallback is the SRA route already used for v1.36 batch 1.

Coverage against the registered 30x / 99% gate, on the 50 runs in hand:

| class | n | clearing the gate | below it |
|---|---|---|---|
| parents | 3 | 2 (SRR36652816 90.6x, SRR36652821 89.96x) | SRR36652814 15.21x, 696 windows |
| evolved | 47 | 43 | SRR36652825 6.80x, SRR36652883 5.25x, SRR36652889 9.60x, SRR36652893 18.28x |

SRR36652814's failure is the one the 2026-12-31 amendment registered in
advance. SRR36652893 is the only new judgement call, and the registered
rule decides it without discretion: 18.28x is below 30x, so it is out
despite 1405 of 1427 windows.

That leaves the parent floor at **2 of the required 3**. The endpoint is
therefore NOT EVALUABLE until b7 lands. Nothing has been scored.

## b7 recovered the missing parent — 2027-01-01 16:05

SRR36652820 came back at **90.51x with 1427 of 1427 windows**, indistinguishable
from the other two deep parents. The `-C -` resume was the fix: the mate that
failed six times in batch 2 downloaded once the partial file stopped being
deleted between attempts.

The cohort is now **51 of 51 called**. Against the registered gate:

| class | n | clearing | below |
|---|---|---|---|
| parents | 4 | **3** (816 at 90.60x, 820 at 90.51x, 821 at 89.96x) | 814 at 15.21x |
| evolved | 47 | **43** | 825, 883, 889, 893 |

The 2026-12-31 amendment set the floor at **>=3 parents and >=30 evolved**.
Both are met: 3 and 43. SRR36652814's failure was the one that amendment
registered in advance, and the four dropped evolved isolates are published
above as the amendment requires.

**The endpoint is EVALUABLE.** Nothing has been scored.

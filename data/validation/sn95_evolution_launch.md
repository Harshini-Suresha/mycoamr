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

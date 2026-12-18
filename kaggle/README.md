# Running mycoamr on Kaggle

`ford_cohort_calling.ipynb` builds consequence-annotated VCFs for the Ford
2015 cohort, for `STRATEGY.md` §7 step 2.

## This is not GPU work

`bwa`, `samtools` and `bcftools` are CPU and I/O bound. A Kaggle GPU would
sit idle for the entire run, so choose **Accelerator: None**. GPU-accelerated
alignment and calling do exist — NVIDIA Parabricks accelerates BWA-MEM and
HaplotypeCaller — but it is not installable on Kaggle and needs particular
hardware.

What Kaggle usefully provides is free cores and bandwidth, so the download
and calling happen without your own machine being on. The bottleneck is
network, not compute.

## How to run

The pushed kernel is
<https://www.kaggle.com/code/harshinisuresha/mycoamr-ford-2015-cohort-calling>.
Its metadata attaches the private dataset
`harshinisuresha/calb-sc5314-reference`, which pins the reference FASTA and
GFF. Kaggle now mounts datasets under
`/kaggle/input/datasets/<owner>/<slug>`, while older runs mounted them at
`/kaggle/input/<slug>`; the notebook checks both layouts and prints which
path supplied the reference. If neither exists it falls back to NCBI —
which served this path as a 404 for 24 minutes during its 2026-12-10
republish and killed a run. Prefer the dataset.

1. Upload the notebook to Kaggle, or create a notebook and paste it in.
2. **Settings → Internet → On.** Reads come from ENA; without internet the
   run fails on the first isolate.
3. **Settings → Accelerator → None.**
4. Set `BATCH = 1`, Run All. About 4–5 hours against a 12-hour cap.
5. **Save Version** when it finishes.
6. Repeat for `BATCH = 2` and `BATCH = 3`.

The batches are also running as separate kernels, so they do not have to wait
for one another:

- <https://www.kaggle.com/code/harshinisuresha/mycoamr-ford-2015-cohort-batch-2>
- <https://www.kaggle.com/code/harshinisuresha/mycoamr-ford-2015-cohort-batch-3>
- <https://www.kaggle.com/code/harshinisuresha/mycoamr-ford-2015-cohort-bams>
  (`BATCH = 4`; the four truth-set isolates, run to retain their BAMs)
The repair kernels are historical and predate the 2026-12-11 subsampling
fix; do not use their VCFs. The batch reruns now include every isolate —
the four holes the repairs filled — because the main pipeline retries corrupt
ENA payloads itself. The [repair](https://www.kaggle.com/code/harshinisuresha/mycoamr-ford-2015-cohort-repair)
and [repair-2](https://www.kaggle.com/code/harshinisuresha/mycoamr-ford-2015-cohort-repair-2)
kernels are kept as provenance.

Each output is a separate directory, so download them and point the analysis
at all four:

```bash
python -m mycoamr.cohort --results batch1/vcf --results batch2/vcf \
    --results batch3/vcf --results batch4/vcf
```

`--results` and `--depths` can each be repeated; the first directory holding
a run's VCF wins. With no `--depths`, every batch's `depths.tsv` is read from
next to its results directory, so no batch's depth summary is dropped.

### Reads come over HTTPS, not FTP

Kaggle blocks outbound plain FTP, and ENA's portal API intermittently
answers with an HTML 500 — it did for a whole run. The notebook therefore
checks ENA's deterministic path first:

```
https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR154/004/SRR1548194/SRR1548194_1.fastq.gz
```

The bucket is the accession's last digit, zero-padded to three. Both mates
are HEAD-checked, and the portal API is only a fallback for runs submitted
under non-standard names. Downloads go to a `.part` file and must pass
`gzip -t` before they are renamed, so a truncated read cannot enter the
pipeline; a corrupt payload is retried instead of failing the isolate.

### Subsample, do not truncate

Part of this cohort's ENA FASTQs are BAM-derived and coordinate-sorted. The
first 7M pairs of such a file are a genomic prefix, not a sample: Chr1-6
appear and Chr7/ChrR do not. The original `gunzip | head` cap therefore
dropped the end of the assembly, at a breakpoint that moved with each run's
read count; 14 isolates failed the 95% coverage gate as a result.

The notebook now counts the pairs and keeps a uniform ~7M-pair sample across
the whole file, using the same deterministic Park-Miller stream for both
mates. A 40,000-read prefix of SRR1544598 put 34,967 reads on the first
100 kb of Chr1. After the fix, 65% sampling gave 99.80% of bases at >=10x on
that isolate (every contig >=99.55%), with all 6,999,252 pairs still matched
by name. See `notes/kaggle-coordinate-sorted-fastq.md`.

## Why the batches

38 isolates at roughly 20 minutes each is about 13 hours, past the 12-hour
session cap. Three batches of 13, 13 and 12 leave a wide margin. The loop
skips any isolate whose outputs already exist, so a session that times out
costs only the isolate in flight.

## What it keeps

`/kaggle/working` is capped near 20 GB and around 500 files, and per isolate
the reads are ~1.2 GB and the BAM ~1.5 GB. Both are deleted as soon as the
VCF exists. Kept per isolate:

- `<run>.csq.vcf.gz` — about 5 MB, the analysis input
- `<run>.cov.bed` — a few KB, the windows that were actually sequenced
- a row in `depths.tsv` — mean depth, variant counts, runtime

### The BED is why this is worth doing properly

Without coverage, an LOH candidate holding no variants cannot be told apart
from a region no read mapped to. Verified on the already-built isolate
SRR1542425: the BED this notebook emits takes that scan from **10 uncertain
candidates to 0**, with the same 92 candidates, covering 14,240,000 of
14,282,666 bp.

The notebook emits the BED rather than saving `samtools depth` output
because the latter is one line per base — about 14 million lines per isolate.
The awk reduces it to covered windows, 38 KB. The final short window of each
contig cannot reach the fraction threshold and is left out, which is
conservative: it marks a sequenced region as unknown rather than the reverse.

## Using the results

```bash
python -m mycoamr.cli annotate <run>.csq.vcf.gz \
    --loh --phase --coverage <run>.cov.bed --coverage-format bed
```

## What it deliberately does not produce

**Phase.** Read-backed phasing needs the BAM, which is deleted to stay within
the disk cap, except for the four isolates in `KEEP_BAMS`. Those BAMs are in
`/kaggle/working/bam`; run `examples/orthogonal_validation.py` and
`examples/readbacked_phase.py` on them locally. For every other isolate,
`unbuffered_after` computed from these VCFs is a **lower bound**: two heterozygous mutations in trans leave no wild-type copy while
every genotype still reads heterozygous, and that case stays invisible.

This is the honest ceiling on prediction 2 in `STRATEGY.md` §4a. To get
phase, either re-run specific isolates locally keeping the BAM, or insert
`examples/readbacked_phase.py` into the notebook before the cleanup step —
roughly an hour more per batch for the panel genes.

## LOH-prone atlas pilot

Two further kernels scan public *C. albicans* genomes for recurrent
loss-of-heterozygosity windows, the resource in `STRATEGY.md` §3.3. They are
deliberately separate from the Ford cohort: different question, no
consequence annotation, and a 3M-pair cap instead of 7M.

- <https://www.kaggle.com/code/harshinisuresha/mycoamr-loh-prone-atlas-pilot-a>
- <https://www.kaggle.com/code/harshinisuresha/mycoamr-loh-prone-atlas-pilot-b>

Kernel `a` and kernel `b` are disjoint: 45 runs each, one run per study,
frozen from 2,449 eligible ENA runs (paired WGS, 0.4–3.0 GB, not
`PRJNA257929`, not SC5314). Studies were drawn with seed 20261212; within a
study the smallest eligible run was taken. Together they cover 90 studies,
which limits the clonal bias that many isolates from one outbreak would
introduce.

Each run is uniformly subsampled to 3M pairs, aligned to SC5314, and reduced
to per-10-kb windows: covered bases, heterozygous sites, homozygous-alt
sites. A window is assessable when at least 80% of its bases reach 10x, and
is called LOH-like when assessable with zero heterozygous calls. Runs below
90% genome coverage are excluded from the cross-run aggregate but keep their
per-run tables.

ENA path resolution is slightly broader here than in the cohort notebook:
ERR accessions use a last-three-digits bucket, modern SRR/DRR use the last
digit padded to three, and legacy SRR runs have no bucket at all. The three
layouts are probed with short HEAD requests; the portal API is the fallback.

### Continuation kernels (2026-12-14)

The first saved versions of kernels A and B stopped at the 12-hour session
cap before aggregating: A logged 40/45 runs, B logged 30/45. Most missing
runs were `no FASTQ URLs` resolution failures, not absent data — every one is
paired and resolvable from ENA now. Two continuation kernels complete the
frozen assignments without changing the partition:

- <https://www.kaggle.com/code/harshinisuresha/mycoamr-loh-prone-atlas-a-continuation>
  — the five missing kernel-A runs (`SRR27336629`, `SRR27696301`,
  `SRR848046`, `SRR852112`, `SRR9192551`)
- <https://www.kaggle.com/code/harshinisuresha/mycoamr-loh-prone-atlas-b-continuation>
  — the fifteen missing kernel-B runs, including the two retryable ENA
  failures (`SRR393522`, `SRR538780`)

They run the same pipeline with one change: `ena_fastq_urls` queries the
portal API first and retries with backoff, keeping deterministic path probing
as the fallback. Each continuation session writes per-run tables and a
`run_qc.tsv`; the aggregate cells are ignored because the merge below is
authoritative across both sessions. Both continuation kernels completed on
2026-12-14 (`COMPLETE`), and their outputs are downloaded locally:
`data/atlas_a2/` (5 runs) and `data/atlas_b2/` (15 runs), exactly the
manifest gaps of the original sessions. The local equivalent runner,
`examples/run_atlas_continuation.py`, counts these directories in its
`--missing-only` check so integrated runs are never re-run; its own outputs
under `data/atlas_continuation/` are a duplicate local recovery path and are
not merged when the Kaggle outputs are present.

Outputs per kernel:

- `run_qc.tsv` — depth, coverage, het and LOH counts per run
- `windows/<run>.windows.tsv` — the reusable per-run window table
- `atlas_windows.tsv.gz` — combined window table for usable runs
- `atlas_recurrent_windows.tsv` — recurrence, genes, and a resistance-panel flag
- `atlas_summary.md`, `atlas_top_windows.md`

Download each continuation's outputs into `data/atlas_a2` and `data/atlas_b2`,
then merge both sessions per partition and across A and B with
`examples/merge_atlas.py`:

```bash
python examples/merge_atlas.py \
    --partition A=data/atlas_a --partition A=data/atlas_a2 \
    --partition B=data/atlas_b --partition B=data/atlas_b2 \
    --gff data/reference/calb.gff --out-dir data/atlas_merged
```

This writes `atlas_A.windows.tsv.gz`/`run_qc_A.tsv` and the B equivalents for
the fixed-split script, plus the combined `atlas_windows.tsv.gz`,
`atlas_recurrent_windows.tsv` and `atlas_summary.md`. On the complete
90-run atlas this gives 90 logged runs, 81 usable (A: 42/45, B: 39/45),
115,103 merged window rows and 1,432 recurrent windows; the frozen
held-out script then replicates 590 of 814 A-discovery candidates in B
(72.5%, `data/validation/atlas_holdout_ab.md`). The combined recurrent
table aggregates on `(contig, start, end)` with `n_runs >= 5`; runs below the
90% coverage gate stay in the QC manifest but not in any atlas table. Zero
heterozygosity at window resolution is not phased LOH: a recurrent window is
a candidate for read-backed or assembly validation, not a finished LOH call.

## Scott serial calling kernels

Three kernels under `scott_call_1/`, `scott_call_2/` and `scott_call_3/`
call the Scott replication-protocol runs (7M-pair cap, bwa → bcftools →
csq plus a 10 kb coverage BED), split 12/12/11 across batches:

- <https://www.kaggle.com/code/harshinisuresha/mycoamr-scott-call-1>
- <https://www.kaggle.com/code/harshinisuresha/mycoamr-scott-call-2>
- <https://www.kaggle.com/code/harshinisuresha/mycoamr-scott-call-3>

The 2026-12-15 v4 pushes errored on the first run of each batch: ENA's
FASTQ host refused connections (`curl rc=7`), and once a truncated file
existed the cap step died on `set -o pipefail` under `/bin/sh` (dash
rejects it). v5 fixes both: pipelines run under bash explicitly, the
`gunzip | head` cap keeps pipefail off (head SIGPIPEs gunzip, as in
`examples/make_real_vcf.sh`) and instead validates `gzip -t` plus an exact
expected line count, ENA resolution retries the portal API then probes
deterministic paths, downloads are gzip-validated `.part` retries, and
failures are isolated per run (recorded in `scott_failures.tsv`, batch
continues; the kernel still errors if any run failed). Runs whose
`<run>.csq.vcf` and `<run>.cov.bed` already exist are skipped, so a
re-push resumes instead of restarting.

## Kernels pushed 2026-12-17 (completion pass)

All pushed the same day; five CPU + two GPU sessions (both caps full).
`kaggle/watch_downloads.py` pulls each output as its kernel finishes
and re-runs the dependent integration; log `data/watch_downloads.log`.

- `loh_atlas_c3/` / `loh_atlas_d3/` — the continuations the old
  `queue_all.py` watcher never reached (it died 2026-12-16 03:10 UTC).
- `loh_atlas_c4/` — repair for the seven partition-C runs assigned to
  no completed session (C cancelled at cap, C2 fetch failures, C3
  covers the rest). GPU-flagged: the CPU cap was full.
- `scott_call_1_repair/` — scott-call-1's three ENA-fetch failures
  (SRR27719135, SRR27719110, SRR27719113); the other nine succeeded.
- `matched_substitution_call_b2/` / `_b3/` — batches 2 and 3 of the
  v1.5 endpoint as separate slugs (one slug's output endpoint serves
  only its latest version, so batch 1 had to be downloaded first).
- `chroqueta_assembly/` v4 — fixed database path: v1.0.1 ships
  `FungAMR_db/db-v20250811.tgz` (a `db-v0.6.0/` tree), not the
  repo-root `FungAMR_db.tgz` the first version untarred; the env also
  gains `seqkit` and `emboss`, which `ChroQueTas.sh` requires.

All 19 tracked kernels reached COMPLETE and were integrated on
2026-12-18 (`data/watch_downloads_state.json`, log
`notes/kaggle-status.md`): scott-full-1/-5/-6 flattened into
`data/scott2026/calling/results_full/` (64 VCFs; 99/101 cohort runs
with the frozen set, SRR27719122 and SRR27719125 still missing to ENA
fetch failures), atlas-e downloaded to `data/atlas_e/` and merged
C+D+E into `data/atlas_expansion_merged/` (94 logged, 88 usable,
1,401 recurrent windows), and deepvariant-truth scored against the
bcftools primaries by `examples/score_deepvariant_truth.py` into
`data/validation/deepvariant_truth/`.

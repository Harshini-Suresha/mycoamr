# Running the cohort on Kaggle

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
GFF. NCBI served this path as a 404 for 24 minutes during its 2026-12-10
republish and killed a run; the notebook falls back to NCBI only if the
dataset is not attached.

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

Each output is a separate directory, so download them and point the analysis
at all of them:

```bash
python -m mycoamr.cohort --results batch1/vcf --results batch2/vcf \
    --results batch3/vcf --results batch4/vcf --depths batch1/depths.tsv
```

`--results` and `--depths` can each be repeated; the first directory holding
a run's VCF wins. With no `--depths`, each batch's `depths.tsv` is read from
next to its results directory.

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
pipeline.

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

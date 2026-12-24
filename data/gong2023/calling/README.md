# Calling the v1.24 cohort

`call_one.sh <RUN> <VDIR>` does one isolate and keeps only the small
outputs; `run_all.sh <VDIR>` drives the 48 two at a time and is resumable.

Per isolate: fetch FASTQ from ENA, cap at **7,000,000 read pairs** (the
uniform cap `examples/make_real_vcf.sh` and the Scott protocol use, so
heterozygous-site density measures biology and not sequencing effort),
`bwa mem` to `data/reference/calb.fa`, sort, index, then

- `samtools coverage` → per-chromosome mean depth, which gives the
  chromosome 5 copy-number covariate, and
- an **all-sites** `bcftools mpileup`/`call` across *ERG11*
  (`NC_032093.1:148115-149701`) carrying AD and DP, so a codon that is
  homozygous-reference is distinguishable from one with no coverage,

after which the reads and BAM are deleted. Peak disk is about 5 GB and
nothing above ~2 MB is retained; `call_one.sh` refuses to start a run with
under 7 GB free, because this machine runs at 93% full.

**Why two workers.** On the pilot (SRR13587728) the download took 10 minutes
and the alignment 2, so the job is network-bound; two at a time roughly
halves wall time and still fits the disk budget.

**Why the job must be harness-tracked.** The first launch used `nohup` from
a tool call that then returned; both workers were killed with the process
group, 90 seconds in. Only the pilot survived, because it had finished.

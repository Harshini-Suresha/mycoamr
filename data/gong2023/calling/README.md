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

## Why not a GPU, and what actually made it fast

The pilot timed at 10 minutes of download against 2 minutes of alignment, so
the job is network-bound. GPU alignment (Parabricks and the like) addresses
the 2 minutes, not the 10, and this machine is arm64 with no NVIDIA device in
any case. Accelerating the aligner would have cut about 17% of wall time.

What did work was noticing that only the first 7,000,000 read pairs are ever
used, so there is no reason to transfer the rest. `curl` is now piped through
`gunzip | head | gzip` and stopped by SIGPIPE once the cap is reached, which
on the pilot takes ~240 MB of a 1.6 GB file. That removed roughly 65% of both
the transfer and the peak disk, and the smaller footprint then allowed four
concurrent workers instead of two within the same 15 GB. Together those took
the estimate from about five hours to about one.

The reads used are unchanged: the first 7M pairs in file order, exactly what
the non-streaming version retained and what `examples/make_real_vcf.sh` has
always taken. This is a transfer optimisation, not a different sample.

## Two integrity bugs found while getting there

**An orphaned `curl` outlived its killed parent.** When the duplicate run was
stopped, a `curl` reparented to init kept writing
`work/SRR13587609/SRR13587609_1.fastq.gz` for nine more minutes, into a
directory a live worker was also using.

**And the resume logic would have accepted the result.** The original download
loop was `[ -s "$f" ] || curl ...`, which treats any non-empty file as
complete. A truncated `.gz` left by an interrupted or orphaned transfer would
have been used as though whole, producing a quietly shallow BAM and a
zygosity call made on too few reads -- with nothing downstream to flag it.
Every capped file is now verified with `gzip -t` and refetched up to three
times, and the run fails loudly rather than proceeding if it still will not
verify.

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

## A third integrity bug: `gzip -t` is not enough for a streamed cap

`SRR13587587` fetched `_1` at 560 MB and `_2` at 4.1 MB. **Both passed
`gzip -t`.** When `curl` dies mid-transfer the `head` in the pipeline sees
EOF early and `gzip` closes a *short* stream cleanly, so the result is a
valid gzip containing too few reads. Integrity of the container says nothing
about completeness of the contents.

`bwa` caught it loudly — `[mem_sam_pe] paired reads have different names` —
so nothing silently entered the analysis. But it was caught one stage later
than it should have been, and only because the data were paired.

The real invariant for paired reads is that both mates hold the **same**
number of reads, so `call_one.sh` now counts them after capping and refuses
the run if they differ or if either falls below a million. Counting costs one
pass over ~250 MB, which is cheap beside the alignment it protects.

## And a mistake made despite the warning

`make_real_vcf.sh` says plainly that bash reads a script incrementally by
byte offset, so editing it mid-run makes that run resume inside a different
token. The fix above was nonetheless written straight into the shared
`frozen_call_one.sh` while three workers were executing it. No damage
appeared, but that was luck.

`run_all.sh` now copies the caller to `caller.$$.sh` at launch and removes it
on exit, so every run holds its own immutable snapshot and no later edit can
reach a job already in flight.

## The streaming cap was reverted

It did cut ~65% of the transfer, and on the pilot it looked like a clean win.
Against ENA under four concurrent workers it truncated one mate of a pair
systematically:

| isolate | R1 | R2 |
|---|---|---|
| SRR13587672 | 1,723,481 | 7,000,000 |
| SRR13587668 | 6,216,903 | 7,000,000 |
| SRR13587889 | 6,965,883 | 1,654,619 |

One mate reaches the cap exactly while the other is cut short. Three
consecutive isolates failed that way, so this was the normal case and not bad
luck. **The mate-count check is the only reason it was visible** — each file
passed `gzip -t`, and `bwa` would have produced garbage or, worse, a quietly
shallow BAM for whichever pairs happened to survive in order.

Transfers are complete again and the cap is applied to the file on disk,
where both mates are cut at exactly the same pair count. That is what
`examples/make_real_vcf.sh` has always done. Two workers rather than four,
about five hours rather than one. Correct data is worth the four hours.

## And the lock was defeated by my own cleanup

Two driver trees ran concurrently a second time. Not a flaw in the lock: the
earlier cleanup deleted `run_all.lock` without confirming its holder was dead,
and pid 63723 was still alive and reparented to init. The next launch then
created a fresh lock and ran beside it. The stale-lock branch in `run_all.sh`
exists precisely to make that judgement with `kill -0`; deleting the lock by
hand bypasses it. Don't.

Orphaned `curl` processes outlived the kill again (66385, 66416, both
reparented to init). Any stop of this run must check for stragglers by the
run directory, not by the parent pid.

## Two isolates were marked OK with zero reads

`SRR13587609` and `SRR13587758` both finished in seconds and were logged
`OK`. Both were empty: `0 + 0 in total` in flagstat, zero coverage on all
eight contigs, and a VCF with a header and no data lines. They were the two
work directories the concurrent-`run_all` incident had been writing into.

Nothing in the pipeline objected, for three reasons, all now fixed:

- the resume check was `[ -s "$OUT/$RUN.erg11.vcf.gz" ]`, and a header-only
  `.vcf.gz` is about 4 KB, so it passed. Completeness is now judged by data
  lines (`bcftools view -H | wc -l`, floor 1500 of the gene's 1587);
- nothing checked that the BAM held reads. `bwa` on empty input produces an
  empty BAM and exits 0. There is now a floor of 1,000,000 mapped reads,
  parsed from the flagstat;
- nothing checked that the pileup covered the gene. The site count is now
  required to reach 1500 before the VCF is kept.

**This mattered more than the truncation bugs.** A short FASTQ makes `bwa`
abort loudly; an empty one does not. Both VCFs would have entered the v1.24
analysis as an isolate with no coverage at *ERG11*, which is indistinguishable
in the artifact from an isolate that genuinely could not be called — and with
the cohort fixed at 48, two silent dropouts change the strata the decision
rule is evaluated on.

Each guard was checked against known data before the relaunch: the good pilot
(1587 sites, 13,459,802 mapped reads) passes all three, and a synthetic
header-only VCF is correctly rejected while still passing `[ -s ]`.

## The retry loop was decorative

`SRR13587668` failed with `rc=18` after fetching 1.4 GB. Curl's 18 is
`CURLE_PARTIAL_FILE` — "transfer closed with outstanding read data
remaining" — which is routine on this link, and the download loop was written
to retry three times for exactly that reason.

It never retried. Under `set -euo pipefail` a non-zero `curl` **aborts the
script at the curl line**, so iterations 2 and 3 never run. The loop looked
like a retry and was a single attempt.

```bash
for try in 1 2 3; do
  ...
  curl ... -o "$dst" "ftp://$u"      # exits 18 -> set -e kills the script here
done
```

`|| true` is now load-bearing: the loop owns the retry decision and `gzip -t`
judges the result. `-C -` was added so a broken transfer resumes rather than
restarting from zero, and the delay between attempts backs off.

Demonstrated rather than assumed: a three-iteration loop whose body runs
`false || true` prints all three iterations, and the same loop running bare
`false` exits 1 having printed none.

## Measured, not guessed: ENA throttles per connection

Two workers held ~3 MB/s. One extra connection opened to an unrelated
accession took its own ~3 MB/s, so the ceiling is per connection and not the
link. Five workers give ~6 MB/s aggregate — better, though not five times
better, so something else is shared.

Five workers at ~1.7 GB peak each is ~8.5 GB against 16 GB free.

## The speedup that was declined

Only the first 7,000,000 read pairs are used, and the median isolate carries
2.22 Gbase against the cap's ~2.1 Gbase, so the cap barely binds: almost the
whole file is fetched regardless. Halving it would roughly halve the runtime
and still leave about 70x coverage.

It was not done. The pilot was already called at 7M pairs, so lowering the cap
now would leave one isolate systematically deeper than the other 47, and depth
feeds directly into the zygosity posterior. A cohort whose depth depends on
when each isolate happened to be called is not worth the hours saved.

## Finished output must not live in the scratchpad

The run originally wrote its VCFs to
`/private/tmp/claude-501/.../scratchpad/v124/out`. **macOS clears
`/private/tmp` on periodic cleanup and can wipe it on boot**, so a four-hour
run was keeping its only copy of every finished isolate somewhere a restart
could erase — and the resume logic, which skips an isolate whose VCF carries
at least 1500 of ERG11's 1587 data lines, is worthless if the VCFs are gone.

`OUT` now defaults to `data/gong2023/calling/out` inside the repository, and
can be overridden with `MYCOAMR_OUT`. Work files stay in the scratchpad: they
are large, disposable, and should not be in git's way.

Verified by re-running the caller for the completed pilot against the repo
directory: it printed `already done (1587 sites), skipping` and exited 0.

With that in place, a shutdown costs only the downloads in flight. At the time
of writing that was 3.3 GB, about fifteen minutes of transfer, against a run
that otherwise has to start from nothing.

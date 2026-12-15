# Kaggle status, 2026-12-15

Live `kaggle kernels status` for every pushed kernel.

| kernel | status |
|---|---|
| loh-prone-atlas-d-expansion (GPU) | RUNNING |
| loh-prone-atlas-c-expansion | RUNNING |
| coste-2007-cohort-calling (GPU) | RUNNING |
| scott-call-1 | RUNNING |
| scott-call-2 | RUNNING |
| loh-prone-atlas-a-continuation | COMPLETE |
| loh-prone-atlas-a-last-2-continuation | COMPLETE |
| loh-prone-atlas-b-continuation | COMPLETE |
| ont-sc5314-trans-prior | COMPLETE |
| **deepvariant-batch4-orthogonal-calling** | **ERROR** |
| **scott-call-3** | **ERROR** |

Atlas D was pushed at 14:02Z by the dual-pool watcher when a GPU slot
freed; it was QUEUED at the watcher's last poll and is now running.

## Both failures are the same bug, and the fix is already in the repo

`deepvariant-batch4` failed all four runs, for two reasons:

- `SRR1542425`, `SRR1544598`: `could not fetch valid FASTQ ... (curl rc=18)`.
  **curl 18 is "partial file transferred"**, and the kernel output still
  holds `SRR1542425_1.fastq.gz.part` and `SRR1544598_1.fastq.gz.part`,
  which confirms a cut transfer rather than a missing file. Both
  accessions resolve to valid FASTQ in ENA right now, and both have been
  downloaded successfully on this machine several times.
- `SRR1544616`, `SRR1544621`: `CalledProcessError` from `run_deepvariant`
  itself. These got past the download and built BAMs, so this is a
  separate problem in DeepVariant, not in fetching.

`scott-call-3` failed with `11 run(s) failed: could not fetch valid
FASTQ`, after 16,980 s (4.7 h) of work. Spot-checked `SRR27719154`,
`SRR27719082` and `SRR27719076`: all three resolve to valid FASTQ in ENA
now.

The cause is visible in the curl invocations:

    ont_trans_prior (COMPLETE):
      curl -fLsS -C - --connect-timeout 30 --max-time 7200

    deepvariant_batch4 (ERROR), scott_call_3 (ERROR):
      curl -fLsS --retry 3 --retry-delay 5 ...

The kernel that completed passes **`-C -`** (`--continue-at -`), so a cut
transfer resumes where it stopped. The two that failed do not. `--retry`
alone cannot rescue this: each attempt restarts from byte zero, so a
transfer that keeps being cut never finishes, and the retry count is spent
re-downloading the same opening megabytes.

**Fix:** port `-C -` and the longer `--max-time` from
`kaggle/ont_trans_prior` into `kaggle/deepvariant_batch4` and the
`kaggle/scott_call_*` notebooks. The DeepVariant crashes on the two
isolates that did download are a separate investigation.

Note that `scott-call-1` and `scott-call-2` are still RUNNING with the same
un-resumable fetch, so they may fail the same way.

## The atlas headline looks like an artefact

`data/atlas_merged/atlas_summary.md` reports 90 runs logged, 81 usable at
>= 90% coverage, 1,432 recurrent windows, and names windows at up to 94%
LOH. Those top windows do not survive inspection.

Of the 9 recurrent windows at >= 70% LOH, **all 9 are on NC_032096.1**
(2,286,237 bp, ChrR), and all 9 sit between 1.90 and 2.23 Mb -- the distal
end of ChrR, where the rDNA repeat array is. 27 of the 37 windows at >= 50%
are on the same contig.

The decisive number is heterozygous density. Median `het_per_kb` is
**0.0214** in the >= 70% windows against **5.0881** across recurrent
windows generally: a roughly 240-fold depletion of heterozygous calls.

That is not what LOH looks like. A real tract removes heterozygosity in the
isolates carrying it while others keep it, so a recurrent-but-not-universal
pattern is expected. Here heterozygous calls are essentially absent in
*every* isolate across 81 runs. The parsimonious reading is that short
reads cannot be placed uniquely in a repeat array, so heterozygous calls
are never made there in anyone, and the counting scan reads permanent
absence as universal LOH.

**The coverage rule does not catch this.** Reads do pile up in the rDNA
array, so a window passes a >= 10x depth test while its genotypes are
unusable. Depth and mappability are different things and only the first is
currently checked.

Before the atlas is reported as a result it needs at least one of: a
mapping-quality filter, an explicit rDNA/repeat mask, or a requirement that
a window show heterozygosity in some isolates before it can be called
LOH-prone. Until then the ChrR windows should be treated as a negative
control that is currently being read as the top finding.

## Update: coste-2007-cohort-calling COMPLETE

Finished and retrieved. Four isolates called at 95-116x mean depth,
1,414-1,421 covered windows each, 35-57 min per isolate.

**It covered 5 of the 9 Coste runs, not 9.** `BATCH = 5` contains only
`SRR33615100 SRR33615171 SRR33614967 SRR33614966 SRR33614964`. Group A
(DSY731/732/735) and DSY347, group B's susceptible baseline, are in **no
batch at all** and have never been queued. That is a scope gap, not a crash.

Of the five queued, `SRR33615100` (DSY348) failed with exactly the bug
diagnosed above: `curl -fLsS --retry 3 --retry-delay 5 --retry-all-errors
--max-time 2400` with no `-C -`, so a cut transfer restarts from zero.

Series completeness, which matters because Coste's groups are
susceptible/resistant sets:

| group | called | state |
|---|---|---|
| A | 0/3 | never queued |
| B | 1/3 | DSY289 only; no susceptible baseline |
| C | 3/3 | **complete** (DSY2321 S -> DSY2322, DSY2323 R) |

### What it unblocked

Coste is a **truth set for ERG11 detection**, not a serial cohort -- six
rows in `data/truth_set.tsv` were PENDING "no VCF in repo". Five can now be
scored. The whole truth set is now 63 rows, 59 evaluated:

- precision **0.900** (Wilson 0.60-0.98), recall **0.750** (0.47-0.91),
  F1 **0.818**, on TP/FP/FN/TN = 9/1/3/4.
- DSY2323 scored TP carrying **`homozygous_by_loh`**, which is the
  buffering mechanism being detected in an independent cohort.
- DSY2321, the susceptible strain, scored FP for S405F but carried
  `conflicting_evidence` and `heterozygous_evidence_gap` -- the caveats
  fired on the case the paper itself flags as confounded.

**The ablation beats mycoamr on F1**: "drug-matched record, conflicts
ignored" gets 0.833 against mycoamr's 0.818, trading precision 0.833 for
recall 0.833. On this truth set the conflicting-evidence handling buys
precision at a cost in recall that is roughly F1-neutral. That is worth
reporting as measured rather than framing the caveat machinery as a free
win.

### The two false negatives are probably mislabelled truth rows

Both FNs are DSY289 (`SRR33615171`, FLC >128): S405F and Y132H expected,
neither found. The calls are not missing. The ERG11 locus is in a covered
window (NC_032093.1 140000-150000) and the isolate has eight ERG11
consequences, of which the two missense calls are **G464S** and **G450E**
-- not S405F, not Y132H.

Both are established fluconazole-resistance substitutions: FungAMR holds
**106 records for ERG11 G464S and 76 for G450E, each at best confidence 8**,
against 42 for S405F and 121 for Y132H. So the library found two
high-confidence resistance determinants in a highly resistant isolate, and
the truth set asked it for two different ones.

The likely causes are an accession-to-strain mapping error (SRR33615171 may
not be DSY289), or a difference between Coste 2007 Table 2's attribution and
what was deposited.

**The labels have deliberately not been changed.** Reclassifying two FNs as
mislabelled would raise recall from 0.750 to 0.900 and F1 to 0.900, which is
exactly the kind of favourable post-hoc adjustment this project avoids
elsewhere. The discrepancy is recorded; the accession-to-strain mapping
should be checked against Table 2 first, and only then should any label
move.

### Resolved: the deposited DSY289 is not the paper's DSY289

Both sides of the mapping were checked and the labels are **not** wrong.

- **ENA agrees with the manifest.** In PRJNA1264048, `SRR33615171` carries
  `sample_alias = DSY289` and `sample_title = DSY289`. (Every run in that
  project reports `strain = SC5314`, which is a submission artefact -- the
  species reference strain pasted into the strain field -- so the alias and
  title are the identifying fields.)
- **The paper agrees with the truth labels.** Coste et al. 2007 state that
  in group B "ERG11 alleles were homozygous for the S405F substitution;
  however, an additional homozygous substitution (Y132H) was present in
  ERG11 from DSY289".

So paper and labels agree, and the sequence disagrees with both. At the
S405F position (NC_032093.1:148488, the site called in all three group C
isolates) **DSY289 has no variant at all** -- it is reference there. Its
ERG11 missense calls are G464S, G450E, G129A and D116E; nothing at codon
132, and nothing at 405.

That is a strain identity problem in the deposit, not a detection failure
and not a label error: the material sequenced in 2025 under the name DSY289
is not the isolate described in 2007. Eighteen years of stock handling is
the obvious candidate. The truth rows should therefore be **excluded as
unverifiable for this accession** rather than scored or relabelled, and that
is a different action from the "probably mislabelled" guess recorded above,
which was wrong about where the error sat.

Note the library was not at fault in either direction: it found G464S (106
FungAMR records, confidence 8) and G450E (76 records, confidence 8) in an
isolate at FLC >128, which is a coherent resistance genotype.

### Group C independently reproduces the buffering pattern

The more valuable result. All three group C isolates carry ERG11 S405F at
the same site, and they differ only in zygosity:

| strain | genotype | depth | allele depths | allele fraction | FLC MIC |
|---|---|---:|---|---:|---:|
| DSY2321 | **0/1 het** | 80 | 38 ref, 42 alt | 0.52 | **0.25** |
| DSY2322 | **1/1 hom** | 90 | 2 ref, 88 alt | 0.98 | **16** |
| DSY2323 | **1/1 hom** | 114 | 0 ref, 114 alt | 1.00 | **32** |

Same substitution, same patient series, same locus: heterozygous and the
isolate is susceptible, homozygous and it is resistant, with a 64- to
128-fold MIC difference. DSY2323 carried `homozygous_by_loh`, naming the
mechanism.

This is the central claim of the package holding in a cohort it was never
tuned on, and at a single locus where the substitution is held constant so
variant burden cannot explain it. It is also why DSY2321 scored FP: it does
carry S405F, and the asserted-resistance label for it is 0 because the
paper treats it as susceptible. The call fired `conflicting_evidence` and
`heterozygous_evidence_gap`, which is the correct behaviour -- but a
zygosity-blind tool would simply have called S405F present and been wrong
about the phenotype.

Worth noting for the manuscript: this is a cleaner demonstration of the
buffering thesis than the Ford primary endpoint, because it is
within-locus. It is three isolates, so it illustrates rather than measures.

## Re-queue, 2026-12-15

### The fetch bug was misdiagnosed the first time

`-C -` alone would have fixed nothing. The download loop deleted
`dest + ".part"` at the top of every attempt, so there was never a partial
file to resume into. **Both halves are required** -- keep the `.part` and
pass `-C -` -- and only `ont_trans_prior`, the kernel that completed, had
either. That is the actual cause of both failures: a transfer cut at 2.9 GB
of 3.5 GB restarted from byte zero, and `--retry` restarts from zero too.

Two cases are now distinguished from a plain truncation, because blind
resume is wrong for both: a transfer that completes but fails `gzip -t` has
wrong bytes rather than short ones, so that file restarts clean; `curl
rc=33` means the server refused a byte range, which also restarts. All
other failures keep the `.part` and resume. Max transfer time raised to
7200 s.

A note in `scott_call_3` claimed "resume via -C - died rc=7 on this ENA
host" and removed the flag on that basis. That was wrong: `rc=7` is "failed
to connect", a connectivity outage independent of resume semantics -- ENA
refused connections on all 8 mates that day. Removing `-C -` fixed nothing
and cost the resume that would have saved the 4.7 h run.

### The DeepVariant crash is still undiagnosed

Worth being clear that the fetch fix does not address it. Two of batch4's
four isolates failed *after* the BAM was built, with
`run_deepvariant ... returned non-zero exit status 1` and no captured
stderr. The 403, `rc=7` and `rc=52` errors in that log are ENA download
churn for SRR1544616, which the retries survived -- not the crash.

The notebook in the repo is already ahead of what ran: it writes the
DeepVariant output to a per-run log and prints the last 4000 characters on
failure, where the failed version raised a bare `CalledProcessError`. So
version 10 will produce a diagnosable log if it fails the same way. The
install is hand-rolled (micromamba, `run_deepvariant.py` from the r1.10
scripts with `/opt/deepvariant/bin` rewritten, a `/tmp/dv_shim` wrapper,
`tensorflow==2.16.1`), so a missing binary or model under the rewritten
prefix is the first thing to check in that log.

### State after the push

| kernel | state |
|---|---|
| deepvariant-batch4 | **RUNNING (v10, re-queued)** |
| atlas-C-expansion | RUNNING |
| atlas-D-expansion | RUNNING (GPU) |
| scott-call-1 | RUNNING -- **same bug, not patched** |
| scott-call-2 | RUNNING -- **same bug, not patched** |
| scott-call-3 | **ERROR, blocked** |

`scott-call-3` could not be pushed: *"Maximum batch CPU session count of 5
reached."* Kaggle allows five concurrent CPU sessions and batch4 took the
last slot. It has to wait for one to finish.

`scott_call_1` and `scott_call_2` carry the same unpatched fetch bug but
were deliberately left alone: pushing a new version restarts a running
kernel from the beginning, which would throw away hours of progress to fix
a fault that may not recur. If either errors, patch it the same way before
re-queueing rather than re-pushing as is.

### Deferred push for scott-call-3

A watcher retries the push every 10 minutes until Kaggle frees a CPU slot,
giving up after 6 h. The push attempt is itself the test -- counting running
kernels locally would race against Kaggle's own accounting. It exits early
if the kernel turns out to be RUNNING, QUEUED or COMPLETE (so a manual push
is not duplicated), and stops rather than looping if the push fails for any
reason other than `session count`. First attempt 16:06Z confirmed the cap is
the only blocker.

## Queued behind the session cap, 2026-12-15

Kaggle allows 5 concurrent CPU sessions and all 5 are in use, so three
kernels are prepared and committed but not pushed. A watcher retries them in
priority order every 10 minutes, giving up after 20 h, and drops any kernel
that turns out to be RUNNING, QUEUED or COMPLETE so nothing is pushed twice.

| order | kernel | what it is |
|---|---|---|
| 1 | `scott_call_3` | the failed run, now with the resumable fetch |
| 2 | `coste_group_a` | group A, DSY347, DSY348 -- never queued |
| 3 | `matched_substitution_call` | the 26 isolates of the v1.5 endpoint |

Verified before queueing: the generated `BATCHES` cells parse as Python, all
31 accessions are unique with none duplicated across kernels, none is already
called locally, and a 6-accession spot check resolves every one to FASTQ in
ENA as *C. albicans* at 0.6-3.1 Gbp. A first batched portal query returned
nothing for all 31 -- that was a malformed comma-separated accession list,
not missing data, and is recorded here because "31 accessions missing from
ENA" would have been an alarming thing to report wrongly.

`matched_substitution_call` holds 3 batches and `BATCH` must be set per
session; one push runs batch 1 only.

## scott-call-1 and -2 failed, 2026-12-15 — only half as predicted

Both errored, which is what freed the slots that let the four queued kernels
start. The prediction that they would fail "the same way" as scott-call-3
holds for one of them, not both.

**scott-call-2 is the fetch bug.** `curl: (18) transfer closed with N bytes
remaining` three times, with the remainder falling 219 MB -> 108 MB ->
210 MB. Real progress, discarded on each attempt, because the loop deleted
the `.part` and `--retry` restarts from byte zero. The resumable fetch
addresses this directly.

**scott-call-1 is mostly not the fetch bug.** Its log is dominated by
`curl: (7) Failed to connect to ftp.sra.ebi.ac.uk port 443` — ENA refusing
connections outright, roughly 100 ms to fail. **Resume cannot help a
connection that never opens.** What covers that is the quadratic backoff,
which was already there. So applying `-C -` to this kernel is correct but
should not be expected to fix it; if ENA was simply unavailable for that
window, a re-run at another time is the actual remedy.

It also carries a separate, unexplained failure: `bwa mem` exited non-zero on
**SRR33436583** after the FASTQs were accepted. Since `fetch` raises rather
than returning on a bad download, the files passed `gzip -t` and bwa still
refused them. A complete gzip member containing fewer reads than expected
would do that, and `gzip -t` cannot detect it — the same accession was also
in the truth set's skipped list earlier, so it has a history. **Unresolved,
and the fetch fix does not touch it.** A mate-count equality check before
alignment would catch the class, and is not yet implemented.

Both kernels are patched and re-queued. Their ids already matched their
titles and neither requested a GPU, so they do not share today's other two
faults.

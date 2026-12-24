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

## Live status, 2026-12-15 20:53Z

| kernel | status | local output |
|---|---|---|
| coste-2007-cohort-calling | COMPLETE | `data/coste2007/` (4 isolates) |
| coste-group-a-and-dsy347 | COMPLETE | `data/coste_group_a/` (5 isolates, incl. SRR33615100) |
| deepvariant-batch4-smoke-srr1544616 | COMPLETE | `data/validation/deepvariant_smoke/` (downloaded 2026-12-15) |
| ont-sc5314-trans-prior-srr24449796 | COMPLETE | `data/validation/trans_prior/trans_prior_SRR24449796.json` |
| loh-prone-atlas-a-continuation | COMPLETE | `data/atlas_a2/` |
| loh-prone-atlas-b-continuation | COMPLETE | `data/atlas_b2/` |
| loh-prone-atlas-a-last-2-continuation | COMPLETE | `data/atlas_a_last2/` (downloaded 2026-12-15; duplicate, see below) |
| deepvariant-batch4-orthogonal-calling | RUNNING (pushed 20:50Z by `queue_all.py`) | — |
| loh-prone-atlas-c-expansion | RUNNING | — |
| loh-prone-atlas-d-expansion | RUNNING (GPU) | — |
| matched-substitution-calling-1 | RUNNING | — |
| mctaggart-2020-serial-calling | RUNNING | — |
| scott-call-3 | RUNNING (pushed 17:09Z, pre-patch version) | — |
| scott-call-1 | ERROR | logs in `data/scott_kaggle_logs/scott1/` |
| scott-call-2 | ERROR | logs in `data/scott_kaggle_logs/scott2/` |

Not pushed yet (no Kaggle kernel): `loh_atlas_c2`, `loh_atlas_c3`,
`loh_atlas_d2`, `loh_atlas_d3`. The `kaggle/queue_all.py` watcher (PID
46809 at 20:53Z) is still running: it pushes c2/d2 once atlas C/D reach a
terminal state, then c3/d3 after them. `coste_repair_srr33615100` was
removed from the queue because coste-group-a's fifth run is SRR33615100
itself.

### DeepVariant smoke: the zipapp fix works

`data/validation/deepvariant_smoke/` holds `SRR1544616.deepvariant.vcf.gz`
(2,246,008 bytes, `gzip -t` OK), `.gvcf.gz`, the per-run log and an empty
`deepvariant_failures.tsv` (header only). The kernel log shows all five
zipapps patched (`patched zipapp interpreter: ...`), `failures: []` and
`ALL DONE`. That is the version pushed as batch4 at 20:50Z (notebook
modified 18:21Z, before the push), so the running batch4 includes the
`PYTHON_BINARY` rewrite. One smoke isolate took ~2.4 h of DeepVariant
wall time (8,755 s in the log), so four isolates are a long session.

### Atlas A last-2 is an exact duplicate

`data/atlas_a_last2/` (SRR852112, SRR9192551) is byte-identical to the
same two runs in `data/atlas_a2/` after CRLF normalisation (the last-2
kernel writes CRLF). QC is identical (98.03% and 100% genome coverage).
Do not merge it: partition A is already complete at 45/45 via
`atlas_a` + `atlas_a2`, and merging last-2 would double-count these runs.

### Scott-call-1/2: all runs failed; the patch is local only

Pulled logs (`data/scott_kaggle_logs/`): scott-call-1 failed all 12 of
its runs (11x `bwa mem` exit 1 on the capped FASTQs, 1x curl rc=18) and
scott-call-2 all 12 (10x bwa exit 1, 2x curl rc=18). The bwa logs contain
only the read-group tab warning, so the exit-1 is downstream (samtools
reading truncated capped mates), consistent with the diagnosis already
in the uncommitted notebook patch.

That patch (`kaggle/scott_call_*/scott_call.ipynb`, modified 18:57Z,
uncommitted in git) switches to apt-installed tools, fresh `.part`
downloads with no `-C -` resume, no `cap_fastq` truncation, full-length
FASTQs, and partial-failure tolerance. It has **not** been pushed to
scott-call-1/2, and scott-call-3's running session (pushed 17:09Z)
predates it, so scott-call-3 is expected to fail the same way unless
cancelled and re-pushed. Cancelling it is a judgement call (it would
free a CPU slot for the patched push); it was not done here.
`queue_all.py` will re-push scott-call-3 only once it reaches ERROR.

## coste-group-a COMPLETE, 2026-12-15 — and the resumable fetch worked

All 5 runs finished at 69-116x: DSY731, DSY732, DSY735, DSY347 and
**SRR33615100 (DSY348), which the first Coste kernel lost to the
un-resumable fetch**. That is the fix working on the exact run that failed.

### It does NOT extend the buffering evidence

Group B now has the susceptible baseline it never had, and the result is not
what was hoped for:

| strain | role | ERG11 148488 (S405F) |
|---|---|---|
| DSY347 | susceptible baseline | **reference -- carries no S405F at all** |
| DSY348 | resistant | **1/1 homozygous**, 0 ref / 65 alt, AF 1.00 |

That is a **presence/absence** contrast, not a zygosity one. Group C is
different in kind because DSY2321 carries S405F *heterozygously* and is
still susceptible, which is what makes it buffering evidence rather than
ordinary genotype-phenotype agreement. Group B shows only that the resistant
strain has the mutation and the susceptible one does not, which no one
disputes and which a zygosity-blind tool gets right.

Group A (DSY731, DSY732, DSY735) is reference at 148488 throughout, so it
carries a different mechanism and contributes nothing here either.

**Group C remains the only within-locus zygosity series in this cohort.**
The earlier expectation that a baseline would turn group B into a second one
was wrong, and is corrected here rather than quietly dropped.

### What it does give

DSY348 homozygous S405F at allele fraction 1.00 independently reproduces the
genotype Coste et al. reported in 2007 for group B, from raw reads, through
this pipeline. That is a validation of the calling, not evidence for the
thesis, and should be reported as such.

### A registered replication is available, but is not registered yet

Several variants in this set are observed at both zygosities across isolates
with phenotypes -- ERG11 148508T>G and 149354A>T, TAC1 416524A>G and
416542G>A among them. That is the v1.5 matched-substitution design, and the
data for it is now sitting in the repository.

**It has deliberately not been run.** The v1.5 registration names the 26
PRJNA689765/664290/613282 isolates as its test set and excludes Coste group
C as hypothesis-generating. Running the same test on Coste data now would be
an unregistered post-hoc analysis on a set whose genotypes have already been
inspected -- including, in this very note, which variants are heterozygous
in which isolate. A Coste replication needs its own registration written
before any association is computed, and the honest version of that
registration has to say the genotypes were already seen.

## scott-call-3 disappeared from Kaggle, 2026-12-15

It reported RUNNING at ~17:30Z and now returns 404 on **both** `kernels
status` and `kernels output`, by its full ref. Not a naming mistake: local
`kernel-metadata.json` gives id `harshinisuresha/mycoamr-scott-call-3` with
title "mycoamr scott call 3", which slugs to the same string.

Not an API outage either. In the same minute, scott-call-1 returned ERROR,
scott-call-2 RUNNING, matched-substitution-calling-1 RUNNING,
mctaggart-2020-serial-calling RUNNING and loh-prone-atlas-c-expansion
RUNNING. Every other ref resolved; only this one 404s.

**Why it vanished is unknown.** No deletion was issued from here. It is
recorded as unexplained rather than guessed at.

Its work is lost and has been re-queued. A direct push was refused with
"Maximum batch CPU session count of 5 reached", so it was added to the
background queue watcher, which retries every 10 minutes. The watcher
handles this case correctly by accident of its design: a 404 matches none of
RUNNING/QUEUED/COMPLETE, so it falls through to the push branch, and the cap
message is treated as a wait rather than a failure.

Separately, `kaggle kernels list --search` is unreliable for recently
created private kernels: it returned 14 mycoamr kernels and omitted six that
were RUNNING at that moment. Kernel existence must be checked by direct ref,
not by searching. That is worth knowing before anyone concludes from a
listing that a kernel is missing.

## Live check, 2026-12-16 (resolve-everything audit)

Direct-ref `kaggle kernels status` (listing search is unreliable, see
scott-call-3 note above):

| kernel | status |
|---|---|
| deepvariant-batch4-orthogonal-calling | RUNNING (re-pushed after ERROR; smoke isolate SRR1544616 already scored PASS-only in `data/validation/comparative_benchmark.md`) |
| scott-call-1 | RUNNING |
| scott-call-2 | RUNNING |
| scott-call-3 | RUNNING (re-queued copy) |
| matched-substitution-calling-1 | RUNNING |
| loh-prone-atlas-d-expansion | RUNNING |
| loh-prone-atlas-c-expansion | CANCEL_ACKNOWLEDGED (13 runs already local in `data/atlas_c/`; continuation c2 queued) |
| coste-2007-cohort-calling | COMPLETE (outputs integrated) |
| mctaggart-2020-serial-calling | COMPLETE (outputs integrated; v1.6 combined cohort run 2026-12-16) |

The `kaggle/queue_all.py` watcher is alive and retrying the atlas-c2
push every 5 minutes against the 5-session batch CPU cap
(`data/queue_all.log`). Atlas c2/c3 and d2/d3 slugs do not resolve yet
because they have not been pushed. No endpoint in this note was
accelerated: Scott SMG, matched-substitution and DeepVariant panels
remain `[PENDING]` in the manuscript until their kernels finish and
outputs are pulled.

## 2026-12-17 — everything pushed, outputs pulled, panels integrated

Live re-check (direct ref per kernel): nothing was RUNNING or QUEUED.
COMPLETE: scott-call-1/2/3, deepvariant-batch4 (+smoke),
matched-substitution-calling-1, mctaggart, coste-2007, coste-group-a,
ont-trans-prior, atlas a2/b2/a-last2/c2/d2, ford repairs. ERROR:
chroqueta-assembly-comparison (only failure). NOTFOUND:
loh-prone-atlas-c3/d3-continuation and coste-repair-srr33615100 (never
pushed; the queue watcher had died at 2026-12-16 03:10 UTC with c3/d3
still pending, and coste-repair was deliberately dropped as a duplicate
of a coste-group-a run). CANCEL_ACKNOWLEDGED primaries (ford, pilot A/B,
atlas C/D) are superseded sessions; their outputs remain downloadable —
atlas-D-expansion's was pulled 2026-12-17 into `data/atlas_d/` (26 runs;
the fifteen D2 runs are byte-identical duplicates already local).

Actions taken 2026-12-17:

- **Pushed** `loh_atlas_c3` and `loh_atlas_d3` (both RUNNING immediately).
- **ChroQueTas ERROR diagnosed and fixed** (`kaggle/chroqueta_assembly/`):
  the kernel untarred a nonexistent repo-root `FungAMR_db.tgz`; v1.0.1
  ships `FungAMR_db/db-v20250811.tgz` containing a `db-v0.6.0/` tree.
  The notebook now extracts that into `FungAMR_db/` and passes
  `-f .../FungAMR_db/db-v0.6.0`, and the micromamba env adds the
  `seqkit`/`emboss` tools `ChroQueTas.sh` requires (`seqkit grep`,
  `seqret`). Re-pushed (v4): all four isolates then failed ENA download
  (`curl rc=18/52`, restart-from-zero fetch deleted the `.part` every
  attempt — see `data/validation/chroqueta_assembly/chroquetas_failures.tsv`).
  The fetch now ports the matched-substitution resumable pattern (keep
  `.part`, `curl -C -`; restart clean only on gzip-CRC failure or
  rc=33) and v5 was pushed 2026-12-17, RUNNING. The failed run's whole clone had
  been collected as output (44 MB pack); the notebook now deletes
  `.git`/`test_dataset` at the end.
- **Downloaded**: `data/atlas_c2/` (12 completed of 20 assigned, 11
  usable), `data/atlas_d2/` (15/15), `data/atlas_d/` (26, see above),
  scott-call-1 (9/12 succeeded; failures are the three ENA-fetch runs
  SRR27719135/SRR27719110/SRR27719113, in
  `data/scott2026/calling/scott_call_1_output/scott_failures.tsv`),
  deepvariant-batch4 (4/4, empty failures file; SRR1544616 VCF
  byte-identical to the smoke run), matched-substitution batch 1
  (9/9, 127–140x mean depth).
- **Scott repair kernel created and pushed** (`kaggle/scott_call_1_repair/`,
  the three failed runs only). With 32/35 VCFs local the frozen protocol
  was executed interim (`data/validation/scott_buffering_replication.{md,json}`):
  primary Δexpected-unbuffered vs ΔSMG rho = -0.442, n = 14/17 cases,
  95% CI (-0.745, 0.109), permutation p = 0.109; the isolate-120 truth
  case passes exactly (*ERG251* W145\* heterozygous, 0 matched records,
  P(no WT) ≈ 0). Final numbers wait for the repair kernel.
- **DeepVariant panel completed**: four-isolate PASS-site concordance
  vs the bcftools primary added to `examples/comparative_benchmark.py`
  panel C (`data/validation/comparative_benchmark.{md,json}`): GT exact
  agreement 0.860–0.975, posterior-MAP-vs-bcftools-GT 0.983–0.993,
  ECE 0.003–0.011 across SRR1542425/SRR1544598/SRR1544616/SRR1544621.
- **Atlas expansion interim merge** (`data/atlas_expansion_merged/`):
  C = atlas_c + atlas_c2 (21 unique runs; the four C/C2 overlaps are
  identical re-runs), D = atlas_d + atlas_d2 (26 runs): 47 logged,
  43 usable. `merge_atlas.py` now skips exact-duplicate runs across
  continuation directories and still rejects differing duplicates
  (`tests/test_merge_atlas.py` updated).
- **Matched-substitution batches 2–3 created as separate kernels**
  (`kaggle/matched_substitution_call_b2/_b3/`, slugs
  `...-calling-2/-3`) and pushed RUNNING, because one slug's output
  endpoint serves only its latest version. The endpoint itself was
  re-run interim: 9/26 VCFs present, correctly "not yet runnable".
- **Atlas C4 repair created and pushed** (`kaggle/loh_atlas_c4/`, the
  seven partition-C runs assigned to no completed session:
  ERR16996052, ERR10671774, ERR10760752, ERR10782748, ERR11173203,
  ERR11816347, ERR13179243), GPU-flagged because the five CPU slots
  were full (the D kernels already run GPU-flagged).

Still running at 2026-12-17 ~14:40 UTC (all pushed that day):
atlas-c3, atlas-d3, atlas-c4, chroqueta-assembly (fixed v4),
scott-call-1-repair, matched-substitution-calling-2/-3 — five CPU and
two GPU sessions, i.e. both caps full. `kaggle/watch_downloads.py`
(detached, log `data/watch_downloads.log`) downloads each output as its
kernel reaches a terminal state and re-runs the dependent integration
(Scott protocol, atlas expansion merge, matched-substitution endpoint).
McTaggart was verified already integrated (the four
`usable_for_flc_endpoint=yes` runs in `data/mctaggart2020/`; the rest are
pre-registered exclusions) — no action needed there.

### Later on 2026-12-17: C4, Scott repair-1, ChroQueTas v5, matched batch 3

- **Atlas C4 COMPLETE** (auto-downloaded to `data/atlas_c4/`): 4/7 runs;
  ERR16996052/ERR10671774/ERR10782748 lost to ENA fetch failures even
  with the resumable fetch. **C5 repair** created for those three
  (GPU quota exhausted by then — weekly 30 h — so CPU-flagged; pushed
  18:04 UTC into the slot ChroQueTas freed, via `kaggle/queue_c5.py`).
- **Scott repair-1 COMPLETE**: 1/3 recovered (SRR27719113); 33/35
  protocol VCFs local. Protocol re-run: primary n=15/17, rho=-0.486,
  p=0.069 (`data/validation/scott_buffering_replication.*` updated).
  **Repair-2** for SRR27719135/SRR27719110 pushed with the resumable
  `-C -` fetch ported from matched-substitution (the fresh-restart
  fetch failed these runs twice).
- **ChroQueTas v5 COMPLETE but produced nothing**: the resumable fetch
  got 3/4 isolates downloaded (v4 got 0/4), then MEGAHIT failed on all
  three — its `setup_output_dir` uses non-recursive `os.mkdir` and the
  per-run parent directory did not exist; the fourth isolate hit
  `curl rc=7`. Notebook fixed (`asm_dir.parent.mkdir(parents=True)`)
  and **v6 pushed**, RUNNING. Scoring its output against mycoamr calls
  is manual once it lands (`notes/chroqueta-scope.md` minimum protocol
  step 3); the watcher downloads to `data/validation/chroqueta_assembly/`.
- **Matched batch 3 COMPLETE**: 6/8 runs (SRR12969476/SRR12969478 ENA
  fetch failures), flattened into `data/matched_substitution/vcf/`
  (15/26 VCFs local). A **batch-3 repair kernel** (those two runs,
  separate slug) is queued behind the CPU cap via
  `kaggle/queue_push.py`; the watcher now gates the endpoint on
  manifest completeness (26/26 VCFs) rather than on batch steps.

### 2026-12-18: final five kernels COMPLETE and integrated

The `watch_downloads.py` watcher was not running (last poll
2026-12-18T03:11Z, still RUNNING), so its handlers were invoked
directly on 2026-12-18; `data/watch_downloads_state.json` now marks
all 19 tracked kernels downloaded and every dependent integration
done.

- **scott-full-1/-5/-6 COMPLETE**: flattened into
  `data/scott2026/calling/results_full/` (no protocol re-run, per the
  frozen-protocol deviation). `results_full/` now holds 64 csq VCFs;
  with the frozen `results/` 35 that is 99/101 cohort runs. The two
  missing runs are ENA fetch failures recorded in each batch's
  `scott_failures.tsv`: SRR27719122 (full-4) and SRR27719125 (full-1,
  curl rc=7). No repair kernel has been pushed for either yet.
- **loh-prone-atlas-e-expansion COMPLETE**: 8/8 runs in
  `data/atlas_e/`, all usable (>= 98.6% genome coverage). The
  expansion merge was re-run over C (atlas_c/c2/c3/c4/c5) + D
  (atlas_d/d2/d3) + E into `data/atlas_expansion_merged/`: 94 runs
  logged, 88 usable, 125,187 merged window rows, 1,401 recurrent
  windows (n_runs >= 5), 21 overlapping panel genes, 31 windows
  withheld as mappability-suspect.
- **deepvariant-truth-cases COMPLETE**: 4/4 runs, no failures, in
  `data/validation/deepvariant_truth/`. Scored against the bcftools
  primaries with the new `examples/score_deepvariant_truth.py`
  (same query/concordance machinery as `orthogonal_validation.py`):
  exact-genotype agreement 0.851-0.901, AF Spearman 0.939-0.972
  (`summary.{json,md}`). DeepVariant-only site counts exceed
  primary-only counts throughout, as expected: DeepVariant ran on
  full-length reads, the primaries on capped reads. Reports stay
  outside `data/validation/orthogonal/` because they carry no
  FreeBayes comparison, which `summarize_orthogonal.py` requires.

## 2026-12-22 - 5-kb sensitivity kernel (A-5kb-1) COMPLETE

`mycoamr-loh-atlas-a-5kb-1` finished (COMPLETE 2026-12-22). Output pulled to
`data/atlas_a_5kb_1/` and compared against the committed 10-kb tables of the
same runs by `examples/window_size_sensitivity_5kb.py`
(`data/validation/window_sensitivity/window_size_sensitivity_5kb.{json,md}`).

- **7 of 23 runs completed; 16 failed on ENA "no FASTQ URLs"** (the portal
  returned no URLs for the run, not a cut transfer): ERR10180445,
  ERR10430872, ERR12723997, ERR14839482, ERR570064, SRR12994860,
  SRR19792883, SRR22538153, SRR22908978, SRR24605262, SRR27336629,
  SRR27696301, SRR30328801, SRR317501, SRR31914808, SRR326091. One
  completed run, ERR263535, is excluded at 67.5% genome coverage, leaving
  6 usable.
- What the 6 runs show at 5 kb:
  - LOH calls inflate mechanically: median 3.43x more LOH windows per run
    than at 10 kb (range 2.36-5.89).
  - Parent/child agreement is exact where both halves exist: every 10-kb
    LOH window (679) has both 5-kb halves LOH, and no window has two LOH
    halves without a 10-kb LOH call. 700 windows have exactly one LOH
    half: the finer scale calls LOH that the 10-kb call cannot see.
  - Recurrence at matched n (windows seen in all 6 usable runs): at
    5 kb, 31 windows reach >= 70% LOH and 12 of them have zero het in
    every run, all on NC_032096.1; at 10 kb, 8 reach >= 70% LOH and none
    is het-free. The ChrR rDNA region keeps near-zero heterozygosity
    (median het/kb 0.00 at 5 kb against 5.40 genome-wide), so the
    rDNA/mappability artefact documented above is not a window-size
    artefact - it is present, and more visible, at 5 kb.
- The concentration permutation was not re-run: it needs the full
  partition, and 6 runs cannot support it. This sensitivity establishes
  window-size behaviour, not a re-measured fold-over-null. Completing it
  needs a re-push of 5kb-1 for the 16 ENA failures and a push of the local
  `kaggle/loh_atlas_a_5kb_2`, which has never been pushed.

> **Superseded in part by the 28-run entry below (2026-12-22).** The
> inflation ratio and the parent/child agreement held when kernel 2 landed.
> The "12 het-free windows" figure did not: it is 1 of 40 at 28 runs,
> because "het-free in every run" is a count that can only fall as runs are
> added. Read the het-free numbers below, not these.

## 2026-12-22 - 5-kb sensitivity kernel (A-5kb-2) COMPLETE, 28 runs combined

`mycoamr-loh-atlas-a-5kb-2` finished (COMPLETE 2026-12-22, 9h47m): **22 of 22
runs, 0 failed** - no ENA failures at all, against 16 of 23 in kernel 1. That
is consistent with the portal outage reading of those 16 failures but does not
establish it: kernel 2 fetched 22 *different* accessions, so the only real
test is the 5kb-1 re-push, which is still running. Output
pulled to `data/atlas_a_5kb_2/`; every run clears 90% genome coverage (lowest
SRR8324560 at 91.1%), so all 22 are usable.

`examples/window_size_sensitivity_5kb.py` now takes repeatable `--atlas-5kb`
and `--atlas-10kb` directories, because partition A's 5-kb re-call spans two
kernels and its 10-kb counterpart spans `data/atlas_a` + `data/atlas_a2`
(three of kernel 2's runs - SRR848046, SRR852112, SRR9192551 - sit only in
`atlas_a2`, so the old single-directory default would have died on a missing
file). A run found in two directories is now a hard error: `atlas_a_last2`
duplicates two `atlas_a2` runs byte-for-byte, and passing both would have
added them to the recurrence denominator twice. The three hand-set counts
(`--assigned/--completed/--failed`) are gone; every count in the report is
derived from what landed, which is why the committed report kept reading
"7 of 23 runs, 6 usable" after kernel 2 arrived. Re-running the refactor on
kernel 1 alone reproduces the committed 6-run figures exactly (3.43x, 31
windows, 12 het-free, 679/700 agreement), so the changes below are the added
runs and not the rewrite. Covered by `tests/test_window_size_sensitivity_5kb.py`.

Combined result, **28 runs** (29 landed, ERR263535 excluded at 67.5%
coverage), in `data/validation/window_sensitivity/window_size_sensitivity_5kb.{json,md}`:

- **LOH inflation is unchanged**: median 3.43x more LOH windows per run at
  5 kb, identical to the 6-run figure, range now 2.36-6.47 (was 2.36-5.89).
- **Parent/child agreement stays exact** at 4.7x the data: all 4,072 ten-kb
  LOH windows have both 5-kb halves LOH, and no window has two LOH halves
  without a 10-kb LOH call (no `parent_0_halves_2`, no `parent_1_halves_0`
  or `_1`). 4,058 windows have exactly one LOH half - the finer scale calls
  LOH the 10-kb window cannot see.
- **The het-free signature largely dissolves**: at matched n, 40 5-kb windows
  reach >= 70% LOH and only **1** has zero het in every run, against 12 of 31
  at 6 runs; at 10 kb, 5 reach >= 70% and none is het-free. This is n, not
  contradiction - requiring zero het across 28 runs is far stricter than
  across 6 - but it means the het-free count is not a stable artefact
  signature and should not be quoted as one.
- **The rDNA conclusion survives on the region statistic**, which is the one
  that does not depend on n this way: inside
  `NC_032096.1:1,850,000-2,300,000` the median is 0.00 het/kb at 5 kb against
  4.80 genome-wide (0.10 against 5.20 at 10 kb), and 1,496 of 2,425 region
  windows are LOH at 5 kb (61.7%) against 571 of 1,219 at 10 kb (46.8%). The
  rDNA/mappability artefact is still present and still more visible at 5 kb.
- Polymorphic windows rise from 536 to 1,987 at 5 kb (172 to 736 at 10 kb),
  as expected with more runs to disagree.

Still open: the 16 ENA-failed runs of kernel 1. `mycoamr-loh-atlas-a-5kb-1`
was re-pushed and is RUNNING as of 20:30 on 2026-12-22; when it lands the
same command picks it up with no flag changes and takes the sensitivity to at
most 45 runs. The concentration permutation is still not re-run - 28 of 45
runs cannot support it, and it is a sensitivity, not a registered primary.

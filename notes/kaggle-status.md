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

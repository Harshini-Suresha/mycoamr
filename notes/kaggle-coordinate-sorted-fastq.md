# The cohort's coverage gaps were a read-cap artefact

Date: 2026-12-11. Status: fixed in the three Kaggle notebooks; all four batch
kernels need a rerun. This note records the diagnosis so the rerun is not
mistaken for a change to `ANALYSIS_PLAN.md`.

## Symptom

38 of 42 isolates had VCFs. Fourteen of the 38 failed the pre-registered 95%
coverage gate (77.0-90.9%, plus SRR1554178 at 34.2%). The gaps were not
random: they always began at position 0 of `NC_032095.1` (Chr7) and
`NC_032096.1` (ChrR), then ran to a breakpoint that differed per isolate.
SRR1554178 had reads only on Chr1 and Chr2.

The obvious biological explanations did not fit. The lost regions are
gene-rich, not repetitive: only 2.7% of 100-mers in Chr7:500,000-949,511
occur elsewhere in the genome, and 0.4% in ChrR:1,890,000-2,286,237. The
reference has no N-runs longer than 1 kb. Aneuploidy was present but did not
explain a sharp breakpoint at one end of the assembly.

## Diagnosis

The BAM retained for SRR1544598 showed reads per base of roughly 1.1-1.65 on
Chr1-6, 0.24 on Chr7 and 0.01 on ChrR. The reads for Chr7/ChrR were not
unmapped or secondary; they were never in the BAM.

The raw FASTQ was the giveaway. Its read IDs are sequential, but the tile
coordinates in the headers jump around, which is what an SRA FASTQ generated
from a coordinate-sorted BAM looks like. Mapping the first 40,000 raw reads
put 34,967 of them on `NC_032089.1:0-100,000`. The file is ordered by
position.

The old cap was:

```bash
gunzip -c SRR1544598_1.fastq.gz | head -n $((7000000 * 4)) | gzip > ...
```

For a coordinate-sorted file that is not a sample. It is the first 65% of
the genome. Chr1-6 occupy 78% of the bases but, with the Chr4/Chr5
aneuploidy, fewer than 65% of this run's reads; all of Chr1-6 survived, and
the cut landed partway along Chr7. The breakpoint moved with each run's read
count, which is why the covered fraction varied. Runs submitted as raw,
unsorted FASTQ were unaffected (they scored 99.4-99.7%), which is why the
damage looked isolate-specific.

## Fix

The notebooks now count both mates (`N1 == N2`, `N % 4 == 0`), then keep a
uniform sample of `min(7_000_000, N/4)` pairs across the whole file:

```awk
NR%4==1 {seed=(seed*48271)%2147483647; keep=(seed%10000)<t} keep
```

The Park-Miller stream starts from the same seed for both mate files, so the
same record indices are kept and paired reads stay paired. Sampling by
position across the file is uniform for sorted and unsorted submissions
alike. A corrupt ENA download is retried rather than failing the isolate.

## Validation on SRR1544598

| | old prefix cap | uniform sample |
|---|---|---|
| pairs used | 7,000,000 | 6,999,252 |
| bases at >=10x | 78.3% | **99.80%** |
| Chr7 at >=10x | 78.3% | **99.84%** |
| ChrR at >=10x | ~1% | **99.55%** |
| mate-name mismatches | - | **0 / 6,999,252** |

Mapping fell from 99.6% to 91.86% because the uniform sample now includes the
repeat-rich ChrR/Chr7 tail and the unmapped reads that sit at the end of a
coordinate-sorted file. Proper pairing was 89.32%; the 6.99M name check
confirms that this is repeat content, not mate desynchronisation.

## Consequence

Every cohort VCF built before this fix is superseded, including the repair
and repair-2 outputs. Rerun batches 1-4 with the patched notebook. The
pre-registered coverage gate and `ANALYSIS_PLAN.md` are unchanged: the gate
was correct, and the input was not. The old repair kernels remain in the
repo only as provenance.

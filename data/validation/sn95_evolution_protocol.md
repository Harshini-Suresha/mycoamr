# SN95 experimental-evolution cohort on Kaggle — protocol

*Registered before any kernel was pushed. Calling is by the Ford-cohort
genome-wide pipeline clone in `kaggle/sn95_evolution_calling/` (bwa +
bcftools csq against SC5314 `GCF_000182965.3`, reference attached as the
`calb-sc5314-reference` dataset, 7M-pair positional subsample, coverage
track per isolate). Scoring after retrieval uses the committed mycoamr
cohort layer. This protocol fixes the endpoint before the VCFs exist.*

## What this is, and is not

PRJNA1394484 (Cell 2026 prion-mutator study) evolved *C. albicans* SN95
lineages in 0.7 ug/mL fluconazole from a known heterozygous-disciplined
parent. **There is no per-lineage MIC in the publication** (screened in
`new_cohort_screen.md`), so this run cannot test the registered MIC
prediction, and nothing here will be written as if it did. The question it
can answer is the mechanistic upstream one: does fluconazole selection
drive loss of heterozygosity / loss of the wild-type copy at resistance
loci, relative to the unexposed parent?

## Cohort (fixed here, from ENA/BioSample metadata only)

- Evolved: 47 runs titled "C. albicans lineage evolved in
  0.7ug/mL fluconazole".
- Untreated parents: the 4 runs whose BioSample strain is SC5314
  (SRR36652814, SRR36652816, SRR36652820, SRR36652821). The other 6 untreated runs are *S. cerevisiae* BY4741
  and are excluded.
- "*C. albicans* runs" per NCBI organism resolution in the earlier screen:
  47 evolved + 4 parents = 51 runs, 73.5 Gbase.
- Batches below pack accessions by base count under a 13 Gbase ceiling
  (the Gong/Ford kernel convention). Batch composition is fixed here;
  a failed isolate is retried by re-running its batch, never moved.

| batch | runs | Gbase | accessions |
|---|---|---:|---|
| 1 | 8 | 12.2 | SRR36652821 SRR36652872 SRR36652880 SRR36652842 SRR36652834 SRR36652829 SRR36652877 SRR36652825 |
| 2 | 8 | 12.3 | SRR36652820 SRR36652887 SRR36652835 SRR36652844 SRR36652841 SRR36652890 SRR36652881 SRR36652878 |
| 3 | 8 | 12.1 | SRR36652816 SRR36652870 SRR36652823 SRR36652868 SRR36652894 SRR36652892 SRR36652882 SRR36652875 |
| 4 | 9 | 12.4 | SRR36652814 SRR36652831 SRR36652836 SRR36652843 SRR36652830 SRR36652833 SRR36652867 SRR36652879 SRR36652827 |
| 5 | 8 | 12.4 | SRR36652891 SRR36652839 SRR36652876 SRR36652828 SRR36652838 SRR36652886 SRR36652885 SRR36652869 |
| 6 | 10 | 12.2 | SRR36652871 SRR36652824 SRR36652840 SRR36652888 SRR36652866 SRR36652832 SRR36652874 SRR36652893 SRR36652889 SRR36652883 |

## Endpoints (fixed here)

Coverage gate, inherited from the Ford kernel: an isolate's genome-wide
figure is used only if ≥95% of the genome is covered at ≥10x over ≥80% of
each 10 kb window; locus-level calls from under-covered isolates are used
only where the locus itself is covered, and are flagged.

- **Primary:** genome-wide LOH burden = fraction of covered 10 kb windows
  called in an LOH tract by the mycoamr HMM. Contrast: evolved (47) vs
  untreated parents (4). One-sided permutation p in the selection
  direction (evolved > parent), two-sided also reported. With 4 parents
  the achievable resolution is coarse (minimum one-sided p = 1/C(51,4));
  the effect estimate and interval are the result, not the p alone.
- **Secondary:** resistance-panel loss of the wild-type copy — per-isolate
  sum of mycoamr P(no wild-type copy) over FungAMR-matched calls in
  ERG11/TAC1/MRR1/UPC2, and the count of isolates with any panel call at
  P(no WT) > 0.95. Same contrast, permutation/Fisher as appropriate.
- **Not analysed:** filename prefixes (possible lineage groups) — retained
  in metadata, no grouping claimed without the paper's lineage key.

## Guard

A smoke kernel (batch 0: the two smallest runs, one evolved one parent)
runs first and must produce a passing VCF + coverage for both before any
full batch is pushed. Kernels that time out resume by their logged
depths (Ford pattern); a batch is complete only when every accession has
a depths row or a named failure.

## Amendment, 2026-12-31 14:16 — what happens if a parent fails the gate

*Protocol SHA-256 immediately before this section was added:* `48b3ab31e912550a`

**Written before any full-batch output exists.** Batches 1–5 are RUNNING,
batch 6 is unpushed, and the only files under
`data/sn95_evolution/calling/out/` are the two batch-0 smoke runs, which
this protocol already excludes from scoring. Nothing here is informed by a
result. What it *is* informed by is run metadata available before launch —
ENA `base_count` — which is not an outcome.

**The expected failure, named in advance.** Of the four parents, one is
thin: SRR36652814 carries 0.24 Gbase, which after the pipeline's 7M-pair
positional subsample is about 16.5x. The batch-0 smoke measured it at 15.2x
and it covered 696 of ~1428 windows, 49%, against a gate requiring ≥95%.
**We expect SRR36652814 to fail the genome-wide gate.** We record that
expectation now so that its failure cannot later be presented as a
surprise, and so that its *survival* would be the informative outcome. The
other three parents are 100.6x, 174.2x and 196.0x. On the evolved side the
median is 96.7x and 4 of 47 fall below 30x.

**Floor for the primary, fixed here.** The genome-wide LOH-burden endpoint
is evaluable only with **at least 3 parents and at least 30 evolved**
isolates passing the gate. Below either, the primary is reported
**NOT EVALUABLE** and no burden contrast is quoted — not as a trend, not as
a direction, not with a caveat.

Three parents is the floor rather than two because two leaves one degree of
freedom on the control side and no usable estimate of within-parent spread,
which the effect interval needs; the permutation resolution is not the
binding constraint, since it stays adequate as isolates drop:

| surviving | minimum one-sided *P* |
|---|---|
| 47 evolved + 4 parents | 1/249,900 = 4.0e-06 |
| 43 evolved + 3 parents | 1/15,180 = 6.6e-05 |
| 30 evolved + 3 parents | 1/5,456 = 1.8e-04 |
| 43 evolved + 2 parents | 1/990 = 1.0e-03 |

**No substitution.** A parent that fails the gate is not replaced, not
re-batched, and not swapped for a BY4741 run or any isolate outside the 51
fixed above. The cohort stands as registered; only the gate removes members
from it. A batch that times out is re-run whole, per the Guard above.

**The secondary is unaffected.** Panel P(no wild-type copy) uses
locus-level calls, which this protocol already permits from under-covered
isolates where the locus itself is covered and flagged. All four parents
therefore remain in the secondary even if SRR36652814 is dropped from the
primary. Because the two endpoints may then rest on different parent sets,
every reported figure names its own denominator.

**Always reported.** The list of isolates dropped by the gate, with each
one's mean depth and covered-window fraction, is published with the result
whatever it shows.

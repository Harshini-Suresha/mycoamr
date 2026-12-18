# LOH-prone atlas pilot — kernel C5

Generated 2026-12-17 19:44 UTC.

## Scope

- 3 expansion runs from the frozen expansion partition
  C5 (seed 20261216, recorded 2026-12-15 before execution).
- 3 completed, 3 usable at >= 90% genome coverage.
- Excluded for coverage: none
- Runs are disjoint between partitions A, B, C and D; merge window tables per partition
  for the 90-run pilot.
- Reads capped at 3,000,000 pairs per run, sampled uniformly across
  the file with a shared Park-Miller stream for both mates.
- Windows: 10,000 bp; a window is assessable when >= 80% of
  its bases reach 10x. A window is LOH when assessable and it has zero
  heterozygous calls passing QUAL >= 30, DP >= 10.
- A window enters the recurrent table when observed in >= 3 usable runs.

## Headline numbers

- Windows with data: 1,432
- Recurrent windows: 1,432
- Median LOH rate among recurrent windows: 0.0%
- Windows at >= 90% LOH: 188
- Polymorphic LOH windows (>=2 LOH, >=2 heterozygous observations): 0
- Recurrent windows overlapping panel genes: 21

## Top recurrent windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032089.1 | 2620000 | 2630000 | 3 | 3 | 0 | 100% | 0.0 | CAALFM_C111970CA,MED10,CAALFM_C111990WA,CAALFM_C112000CA,KIP4 |
| NC_032089.1 | 3020000 | 3030000 | 3 | 3 | 0 | 100% | 0.0 | CAALFM_C113750CA,AGM1,CAALFM_C113770CA,MYO2 |
| NC_032089.1 | 3030000 | 3040000 | 3 | 3 | 0 | 100% | 0.0 | MYO2,CAALFM_C113790CA,DUR32,CAALFM_C113810WA,CAALFM_C113820CA,PDX1 |
| NC_032089.1 | 3040000 | 3050000 | 3 | 3 | 0 | 100% | 0.0 | PDX1,CAALFM_C113840WA,DAL7,GND1 |
| NC_032089.1 | 3060000 | 3070000 | 3 | 3 | 0 | 100% | 0.0 | tA(AGC)7,LCB2,MODF,DOS2,SSK1 |
| NC_032089.1 | 3100000 | 3110000 | 3 | 3 | 0 | 100% | 0.0 | CAALFM_C114080WA,CAALFM_C114090WA,YPT52,RPL4B,RBE1 |
| NC_032089.1 | 3140000 | 3150000 | 3 | 3 | 0 | 100% | 0.0 | CAALFM_C114240WA,CAALFM_C114250CA,TIF35,CAALFM_C114270WA,NPL3,MDG1 |
| NC_032089.1 | 3150000 | 3160000 | 3 | 3 | 0 | 100% | 0.0 | MDG1,NCR1,CAALFM_C114310WA,CAALFM_C114320CA,CAALFM_C114330WA,RIM101 |
| NC_032089.1 | 3160000 | 3170000 | 3 | 3 | 0 | 100% | 0.0 | RIM101,CAALFM_C114350WA,WSC4,CAALFM_C114380CA,RPC10,MLH3,CAALFM_C114410WA,DDI1 |
| NC_032090.1 | 270000 | 280000 | 3 | 3 | 0 | 100% | 0.0 | CAALFM_C201490CA,CAALFM_C201500WA,CAALFM_C201510CA,PPE1,CAALFM_C201530CA,CAALFM_C201540WA,SMP2 |
| NC_032090.1 | 1630000 | 1640000 | 3 | 3 | 0 | 100% | 0.0 | BLM3,CAALFM_C208020CA,CAALFM_C208030WA,RPS10,SIT1,RPR1,CAALFM_C208060WA,MRS4 |
| NC_032090.1 | 2170000 | 2180000 | 3 | 3 | 0 | 100% | 0.0 | KIN3,CAALFM_C210540WA,GCN1,ZSF1 |
| NC_032090.1 | 2190000 | 2200000 | 3 | 3 | 0 | 100% | 0.0 | RPS4A,CAALFM_C210630WA,MTR2,CAALFM_C210650WA,ASH1,CAALFM_C210670WA,CAALFM_C210680WA,TPS3 |
| NC_032090.1 | 2210000 | 2220000 | 3 | 3 | 0 | 100% | 0.0 | AKL1,CAALFM_C210760CA,RPC11,PSO2,CAALFM_C210790CA,CAALFM_C210800WA,CAALFM_C210810WA,CAALFM_C210820CA |
| NC_032090.1 | 2220000 | 2230000 | 3 | 3 | 0 | 100% | 0.0 | CAALFM_C210820CA,CAALFM_C210830WA,RDH54,CAALFM_C210850CA,CAALFM_C210860CA,CAALFM_C210870WA |

## Polymorphic LOH candidates

These are windows seen both as LOH and as heterozygous in different
isolates: the cleanest candidates for an association analysis.

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|

## Panel-gene windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032091.1 | 1040000 | 1050000 | 3 | 3 | 0 | 100% | 0.0 | SFP1,CAALFM_C304870WA,PIN3,CDR2 |
| NC_032091.1 | 1050000 | 1060000 | 3 | 3 | 0 | 100% | 0.0 | CDR2,NOP14,NCE102,CAALFM_C304920CA |
| NC_032091.1 | 1330000 | 1340000 | 3 | 3 | 0 | 100% | 0.0 | MRR1,CTA4,CAALFM_C305940CA,CAALFM_C305950WA |
| NC_032091.1 | 1320000 | 1330000 | 3 | 2 | 1 | 67% | 0.1 | CAALFM_C305880CA,TRM12,CAALFM_C305900WA,ZCF35,MRR1 |
| NC_032091.1 | 1150000 | 1160000 | 3 | 1 | 2 | 33% | 0.1 | CDR1,SAP3,RPL8B,CAALFM_C305250CA,HGT5 |
| NC_032089.1 | 500000 | 510000 | 3 | 0 | 3 | 0% | 5.6 | CAALFM_C102390WA,MNN11,CAALFM_C102410CA,GSC1 |
| NC_032089.1 | 510000 | 520000 | 3 | 0 | 3 | 0% | 11.6 | GSC1,CAALFM_C102430CA,CAALFM_C102440CA |
| NC_032089.1 | 990000 | 1000000 | 3 | 0 | 3 | 0% | 5.2 | SYG1,ERG3,CAALFM_C104780CA,CAALFM_C104790WA,CAALFM_C104800CA |
| NC_032089.1 | 1850000 | 1860000 | 3 | 0 | 3 | 0% | 5.4 | SAM4,GCR3,CAF16,CAALFM_C108440CA,CDC42,UPC2 |
| NC_032089.1 | 1860000 | 1870000 | 3 | 0 | 3 | 0% | 6.1 | UPC2,CAALFM_C108470WA,APS3,CAALFM_C108490WA,ENO1,EAF6,CAALFM_C108520CA,CAALFM_C108530WA,CAALFM_C108540CA |
| NC_032090.1 | 1310000 | 1320000 | 3 | 0 | 3 | 0% | 1.1 | CAALFM_C206430CA,CAALFM_C206440CA,RTA3,RTA2,CAALFM_C206480WA,CAALFM_C206490WA |
| NC_032091.1 | 700000 | 710000 | 3 | 0 | 3 | 0% | 10.9 | CAALFM_C303330CA,CAALFM_C303340CA,tE(UUC)1,FCY2,CAALFM_C303370CA |
| NC_032091.1 | 840000 | 850000 | 3 | 0 | 3 | 0% | 6.9 | PEX8,CAALFM_C304040WA,tA(AGC)2,HEM13,CDR11 |
| NC_032091.1 | 850000 | 860000 | 3 | 0 | 3 | 0% | 5.5 | CDR11,CAALFM_C304080WA,SBP1,CAALFM_C304100WA,MBP1 |
| NC_032091.1 | 1140000 | 1150000 | 3 | 0 | 3 | 0% | 0.3 | DYN1,CDR1 |
| NC_032092.1 | 310000 | 320000 | 3 | 0 | 3 | 0% | 7.0 | NIP1,CAALFM_C401500WA,CAALFM_C401510WA,RPL20B,ERG251 |
| NC_032093.1 | 140000 | 150000 | 3 | 0 | 3 | 0% | 8.0 | CAALFM_C500610CA,CAALFM_C500620WA,EXO1,SAM51,THR1,ERG11 |
| NC_032093.1 | 410000 | 420000 | 3 | 0 | 3 | 0% | 26.0 | STI1,HAL9,TAC1 |
| NC_032093.1 | 760000 | 770000 | 3 | 0 | 3 | 0% | 1.9 | QCR2,RPO26,CAALFM_C503370CA,ARP1,FUR1,CAALFM_C503400CA,CAALFM_C503410CA,tE(UUC)5 |
| NC_032094.1 | 110000 | 120000 | 3 | 0 | 3 | 0% | 7.6 | YHM2,FCA1,CAALFM_C600630WA,CAALFM_C600640CA,RPS13,CAALFM_C600660CA,CDC14,CAALFM_C600680CA,CAALFM_C600690WA |

## Per-contig summary

| contig | recurrent windows | median LOH rate | fixed LOH (>=90%) |
|---|---:|---:|---:|
| NC_032089.1 | 319 | 0.0% | 9 |
| NC_032090.1 | 224 | 0.0% | 6 |
| NC_032091.1 | 180 | 0.0% | 74 |
| NC_032092.1 | 161 | 0.0% | 1 |
| NC_032093.1 | 120 | 0.0% | 9 |
| NC_032094.1 | 104 | 0.0% | 0 |
| NC_032095.1 | 95 | 0.0% | 36 |
| NC_032096.1 | 229 | 0.0% | 53 |

## Method

1. Download each run from ENA over HTTPS, verifying the gzip stream.
2. Uniformly subsample to 3,000,000 pairs.
3. Align with bwa mem to SC5314 (GCF_000182965.3); sort and index.
4. Call with bcftools mpileup/call; retain QUAL >= 30, DP >= 10.
5. Count covered bases and heterozygous/homozygous-alt sites per 10,000 bp window.
6. Aggregate windows across runs that reach 90% genome coverage.
7. Overlap recurrent windows with gene features from the same GFF.

## Caveats

- **Pilot, not the final atlas.** One run per study limits clonal bias but
  does not eliminate it; 90 of 2,031 workable runs are included.
- **Window-level LOH is unphased.** Zero heterozygosity cannot distinguish
  deletion from copy-neutral LOH, nor recent from ancestral loss.
- **Zero het is not proof of LOH.** Low mapping quality, repeats, the MAT
  locus, and coverage artefacts can suppress calls. Every candidate needs
  read-level or assembly-level confirmation.
- **No phenotype data are used.** Resistance-gene overlap is an annotation,
  not an association; the panel-gene windows are hypotheses for follow-up.
- **Reference bias.** All runs are aligned to one SC5314 haplotype, so
  regions divergent from the reference may accumulate apparent LOH.
- **The coverage gate is a QC choice.** Runs below 90% are
  excluded from aggregation, but their per-run tables remain on disk.

## Outputs

- `run_qc.tsv` — per-run depth, coverage, het and LOH counts.
- `windows/<run>.windows.tsv` — per-run window table (the reusable unit).
- `atlas_windows.tsv.gz` — combined window table for usable runs.
- `atlas_recurrent_windows.tsv` — aggregated windows with recurrence and genes.
- `atlas_summary.md` (this file), `atlas_top_windows.md`.

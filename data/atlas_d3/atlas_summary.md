# LOH-prone atlas pilot — kernel D3

Generated 2026-12-17 22:36 UTC.

## Scope

- 21 expansion runs from the frozen expansion partition
  D3 (seed 20261216, recorded 2026-12-15 before execution).
- 17 completed, 16 usable at >= 90% genome coverage.
- Excluded for coverage: SRR14595556 (51.3%)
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
- Median LOH rate among recurrent windows: 6.2%
- Windows at >= 90% LOH: 2
- Polymorphic LOH windows (>=2 LOH, >=2 heterozygous observations): 454
- Recurrent windows overlapping panel genes: 21

## Top recurrent windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032096.1 | 2140000 | 2150000 | 16 | 16 | 0 | 100% | 0.0 | CAALFM_CR09990WA,CAALFM_CR10000CA,MSS51,CAALFM_CR10020CA,FGR34,CAALFM_CR10040WA |
| NC_032096.1 | 2220000 | 2230000 | 16 | 16 | 0 | 100% | 0.0 | CAALFM_CR10420WA,CAALFM_CR10430CA,CAALFM_CR10440WA,SPT3,CAALFM_CR10460WA,CAALFM_CR10470CA,PGA1 |
| NC_032091.1 | 1530000 | 1540000 | 16 | 14 | 2 | 88% | 0.9 | CAALFM_C306710WA,PRP5,CAALFM_C306730WA,CAALFM_C306740WA |
| NC_032096.1 | 1910000 | 1920000 | 16 | 14 | 2 | 88% | 0.0 | RPN7,CAALFM_CR08920WA,CAALFM_CR08930CA,CAALFM_CR08940WA,ARP2,MPS1,tM(CAU)4,CAALFM_CR08980CA |
| NC_032096.1 | 1980000 | 1990000 | 16 | 14 | 2 | 88% | 0.0 | CAALFM_CR09330CA,CAALFM_CR09340WA,CAALFM_CR09350CA,FCY24,ELF1,PRE8 |
| NC_032096.1 | 2080000 | 2090000 | 16 | 14 | 2 | 88% | 0.0 | - |
| NC_032096.1 | 2230000 | 2240000 | 16 | 14 | 2 | 88% | 0.0 | EIF4E,CAALFM_CR10500CA,CAALFM_CR10510WA,SLD5,CAALFM_CR10530WA,MCD1 |
| NC_032096.1 | 2260000 | 2270000 | 16 | 14 | 2 | 88% | 0.0 | RPO21,POP3,RFC4,VPS52,HMI1 |
| NC_032096.1 | 2090000 | 2100000 | 16 | 13 | 3 | 81% | 0.0 | ALO1,CAALFM_CR09800CA,CAALFM_CR09810WA,CAALFM_CR09830WA,CAALFM_CR09840CA |
| NC_032096.1 | 2130000 | 2140000 | 16 | 13 | 3 | 81% | 0.0 | UGA3,UBC4,SPT7,CAALFM_CR09990WA |
| NC_032089.1 | 3140000 | 3150000 | 16 | 12 | 4 | 75% | 1.5 | CAALFM_C114240WA,CAALFM_C114250CA,TIF35,CAALFM_C114270WA,NPL3,MDG1 |
| NC_032095.1 | 890000 | 900000 | 16 | 12 | 4 | 75% | 0.1 | MED9,CAALFM_C704110WA,CAALFM_C704120WA,SUI3,CAALFM_C704140CA,CAALFM_C704150WA,CAALFM_C704160WA,CAALFM_C704170WA |
| NC_032096.1 | 1900000 | 1910000 | 16 | 12 | 4 | 75% | 0.0 | NIT2,PDK2,PEX13,CAALFM_CR08880CA,ASR2,CAALFM_CR08900CA |
| NC_032096.1 | 2270000 | 2280000 | 16 | 12 | 4 | 75% | 0.0 | HMI1,CAALFM_CR10730CA,CAALFM_CR10740WA,CAALFM_CR10750CA,CAALFM_CR10760CA,CAALFM_CR10770WA,IAH1,MAL2,CAALFM_CR10800CA |
| NC_032089.1 | 3060000 | 3070000 | 16 | 11 | 5 | 69% | 1.9 | tA(AGC)7,LCB2,MODF,DOS2,SSK1 |

## Polymorphic LOH candidates

These are windows seen both as LOH and as heterozygous in different
isolates: the cleanest candidates for an association analysis.

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032089.1 | 3030000 | 3040000 | 16 | 8 | 8 | 50% | 2.8 | MYO2,CAALFM_C113790CA,DUR32,CAALFM_C113810WA,CAALFM_C113820CA,PDX1 |
| NC_032089.1 | 3040000 | 3050000 | 16 | 8 | 8 | 50% | 2.6 | PDX1,CAALFM_C113840WA,DAL7,GND1 |
| NC_032089.1 | 3100000 | 3110000 | 16 | 8 | 8 | 50% | 1.8 | CAALFM_C114080WA,CAALFM_C114090WA,YPT52,RPL4B,RBE1 |
| NC_032090.1 | 2170000 | 2180000 | 16 | 8 | 8 | 50% | 1.0 | KIN3,CAALFM_C210540WA,GCN1,ZSF1 |
| NC_032090.1 | 2200000 | 2210000 | 16 | 8 | 8 | 50% | 1.6 | TPS3,CAALFM_C210700CA,TIF11,CAALFM_C210720CA,CAALFM_C210730WA,CAALFM_C210740CA,AKL1 |
| NC_032091.1 | 20000 | 30000 | 16 | 8 | 8 | 50% | 1.8 | CAALFM_C300130CA,CAALFM_C300140WA,CAALFM_C300150WA,CAALFM_C300160CA,CAALFM_C300170CA,DAL1,CAALFM_C300190WA,ETR1,CAALFM_C300210CA,HGT19,CAALFM_C300230CA |
| NC_032091.1 | 50000 | 60000 | 16 | 8 | 8 | 50% | 1.9 | CAALFM_C300360WA,BUD21,CAALFM_C300380CA,CAALFM_C300390WA,CAALFM_C300400CA,CAALFM_C300410CA,CAALFM_C300420WA |
| NC_032091.1 | 1010000 | 1020000 | 16 | 8 | 8 | 50% | 2.1 | SEN1,ZCF32,CAALFM_C304780CA,CAALFM_C304790WA |
| NC_032091.1 | 1130000 | 1140000 | 16 | 8 | 8 | 50% | 4.1 | RPS19A,DYN1 |
| NC_032091.1 | 1240000 | 1250000 | 16 | 8 | 8 | 50% | 2.6 | OST1,CAALFM_C305540CA,CAALFM_C305550CA,PRE3,QDR2,GAP2 |
| NC_032091.1 | 1330000 | 1340000 | 16 | 8 | 8 | 50% | 2.3 | MRR1,CTA4,CAALFM_C305940CA,CAALFM_C305950WA |
| NC_032091.1 | 1360000 | 1370000 | 16 | 8 | 8 | 50% | 0.5 | AHR1,CAM1,MNN9 |
| NC_032091.1 | 1370000 | 1380000 | 16 | 8 | 8 | 50% | 0.3 | NOG1,CAALFM_C306040WA,CAALFM_C306050CA,ELP3,PBS2 |
| NC_032091.1 | 1420000 | 1430000 | 16 | 8 | 8 | 50% | 0.3 | OAC1,CYM1,CAALFM_C306240CA,ERV25,CAALFM_C306260CA,CAALFM_C306270CA,CAALFM_C306280WA |
| NC_032091.1 | 1460000 | 1470000 | 16 | 8 | 8 | 50% | 0.7 | CAALFM_C306410CA,CAALFM_C306420CA,APN1,CAALFM_C306440WA,GLG2,tH(GUG)3 |

## Panel-gene windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032091.1 | 1330000 | 1340000 | 16 | 8 | 8 | 50% | 2.3 | MRR1,CTA4,CAALFM_C305940CA,CAALFM_C305950WA |
| NC_032091.1 | 1040000 | 1050000 | 16 | 6 | 10 | 38% | 4.0 | SFP1,CAALFM_C304870WA,PIN3,CDR2 |
| NC_032091.1 | 1050000 | 1060000 | 16 | 6 | 10 | 38% | 4.5 | CDR2,NOP14,NCE102,CAALFM_C304920CA |
| NC_032091.1 | 1320000 | 1330000 | 16 | 5 | 11 | 31% | 2.6 | CAALFM_C305880CA,TRM12,CAALFM_C305900WA,ZCF35,MRR1 |
| NC_032094.1 | 110000 | 120000 | 16 | 4 | 12 | 25% | 5.3 | YHM2,FCA1,CAALFM_C600630WA,CAALFM_C600640CA,RPS13,CAALFM_C600660CA,CDC14,CAALFM_C600680CA,CAALFM_C600690WA |
| NC_032091.1 | 1150000 | 1160000 | 16 | 3 | 13 | 19% | 4.0 | CDR1,SAP3,RPL8B,CAALFM_C305250CA,HGT5 |
| NC_032091.1 | 850000 | 860000 | 16 | 2 | 14 | 12% | 5.2 | CDR11,CAALFM_C304080WA,SBP1,CAALFM_C304100WA,MBP1 |
| NC_032089.1 | 990000 | 1000000 | 16 | 1 | 15 | 6% | 5.8 | SYG1,ERG3,CAALFM_C104780CA,CAALFM_C104790WA,CAALFM_C104800CA |
| NC_032090.1 | 1310000 | 1320000 | 16 | 1 | 15 | 6% | 4.9 | CAALFM_C206430CA,CAALFM_C206440CA,RTA3,RTA2,CAALFM_C206480WA,CAALFM_C206490WA |
| NC_032093.1 | 140000 | 150000 | 16 | 1 | 15 | 6% | 5.0 | CAALFM_C500610CA,CAALFM_C500620WA,EXO1,SAM51,THR1,ERG11 |
| NC_032094.1 | 660000 | 670000 | 16 | 1 | 15 | 6% | 11.9 | MDL2,CAALFM_C603150CA,BMT6,MDR1,CAALFM_C603180CA |
| NC_032089.1 | 500000 | 510000 | 16 | 0 | 16 | 0% | 4.7 | CAALFM_C102390WA,MNN11,CAALFM_C102410CA,GSC1 |
| NC_032089.1 | 510000 | 520000 | 16 | 0 | 16 | 0% | 8.6 | GSC1,CAALFM_C102430CA,CAALFM_C102440CA |
| NC_032089.1 | 1850000 | 1860000 | 16 | 0 | 16 | 0% | 4.9 | SAM4,GCR3,CAF16,CAALFM_C108440CA,CDC42,UPC2 |
| NC_032089.1 | 1860000 | 1870000 | 16 | 0 | 16 | 0% | 5.5 | UPC2,CAALFM_C108470WA,APS3,CAALFM_C108490WA,ENO1,EAF6,CAALFM_C108520CA,CAALFM_C108530WA,CAALFM_C108540CA |
| NC_032091.1 | 700000 | 710000 | 16 | 0 | 16 | 0% | 8.0 | CAALFM_C303330CA,CAALFM_C303340CA,tE(UUC)1,FCY2,CAALFM_C303370CA |
| NC_032091.1 | 840000 | 850000 | 16 | 0 | 16 | 0% | 6.3 | PEX8,CAALFM_C304040WA,tA(AGC)2,HEM13,CDR11 |
| NC_032091.1 | 1140000 | 1150000 | 16 | 0 | 16 | 0% | 6.7 | DYN1,CDR1 |
| NC_032092.1 | 310000 | 320000 | 16 | 0 | 16 | 0% | 5.8 | NIP1,CAALFM_C401500WA,CAALFM_C401510WA,RPL20B,ERG251 |
| NC_032093.1 | 410000 | 420000 | 16 | 0 | 16 | 0% | 17.2 | STI1,HAL9,TAC1 |

## Per-contig summary

| contig | recurrent windows | median LOH rate | fixed LOH (>=90%) |
|---|---:|---:|---:|
| NC_032089.1 | 319 | 0.0% | 0 |
| NC_032090.1 | 224 | 6.2% | 0 |
| NC_032091.1 | 180 | 18.8% | 0 |
| NC_032092.1 | 161 | 0.0% | 0 |
| NC_032093.1 | 120 | 6.2% | 0 |
| NC_032094.1 | 104 | 6.2% | 0 |
| NC_032095.1 | 95 | 12.5% | 0 |
| NC_032096.1 | 229 | 0.0% | 2 |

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

# LOH-prone atlas pilot — kernel C3

Generated 2026-12-17 22:04 UTC.

## Scope

- 17 expansion runs from the frozen expansion partition
  C3 (seed 20261216, recorded 2026-12-15 before execution).
- 15 completed, 14 usable at >= 90% genome coverage.
- Excluded for coverage: SRR25621433 (0.0%)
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
- Windows at >= 90% LOH: 8
- Polymorphic LOH windows (>=2 LOH, >=2 heterozygous observations): 431
- Recurrent windows overlapping panel genes: 21

## Top recurrent windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032096.1 | 2090000 | 2100000 | 14 | 14 | 0 | 100% | 0.0 | ALO1,CAALFM_CR09800CA,CAALFM_CR09810WA,CAALFM_CR09830WA,CAALFM_CR09840CA |
| NC_032096.1 | 1950000 | 1960000 | 14 | 13 | 1 | 93% | 0.0 | CAALFM_CR09150WA,ERG13,SSU1,CDG1,CAALFM_CR09190CA,UGA33 |
| NC_032096.1 | 2070000 | 2080000 | 14 | 13 | 1 | 93% | 0.0 | CAALFM_CR09740WA,CAALFM_CR09750CA,MED21,PMT5,IFA14 |
| NC_032096.1 | 2080000 | 2090000 | 14 | 13 | 1 | 93% | 0.0 | - |
| NC_032096.1 | 2100000 | 2110000 | 14 | 13 | 1 | 93% | 0.0 | FGR46,YTA6,DEF1 |
| NC_032096.1 | 2120000 | 2130000 | 14 | 13 | 1 | 93% | 0.0 | GNP3,CAALFM_CR09920WA,CAALFM_CR09930WA,CAALFM_CR09940WA,SIK1,UGA3 |
| NC_032096.1 | 2140000 | 2150000 | 14 | 13 | 1 | 93% | 0.0 | CAALFM_CR09990WA,CAALFM_CR10000CA,MSS51,CAALFM_CR10020CA,FGR34,CAALFM_CR10040WA |
| NC_032096.1 | 2220000 | 2230000 | 14 | 13 | 1 | 93% | 0.0 | CAALFM_CR10420WA,CAALFM_CR10430CA,CAALFM_CR10440WA,SPT3,CAALFM_CR10460WA,CAALFM_CR10470CA,PGA1 |
| NC_032091.1 | 1530000 | 1540000 | 14 | 12 | 2 | 86% | 0.7 | CAALFM_C306710WA,PRP5,CAALFM_C306730WA,CAALFM_C306740WA |
| NC_032091.1 | 1740000 | 1750000 | 14 | 12 | 2 | 86% | 0.5 | RIT1,CAALFM_C307630CA,FUM12,CAALFM_C307650CA,CAALFM_C307660WA,CAALFM_C307670WA,CAALFM_C307680WA |
| NC_032096.1 | 1900000 | 1910000 | 14 | 12 | 2 | 86% | 0.0 | NIT2,PDK2,PEX13,CAALFM_CR08880CA,ASR2,CAALFM_CR08900CA |
| NC_032096.1 | 2150000 | 2160000 | 14 | 12 | 2 | 86% | 0.0 | CAALFM_CR10040WA,CAALFM_CR10060WA,ZCF39,INO1 |
| NC_032096.1 | 2160000 | 2170000 | 14 | 12 | 2 | 86% | 0.0 | CHT3,CAALFM_CR10120CA,CAALFM_CR10130WA,CAALFM_CR10140WA |
| NC_032096.1 | 2230000 | 2240000 | 14 | 12 | 2 | 86% | 0.0 | EIF4E,CAALFM_CR10500CA,CAALFM_CR10510WA,SLD5,CAALFM_CR10530WA,MCD1 |
| NC_032091.1 | 20000 | 30000 | 14 | 11 | 3 | 79% | 1.6 | CAALFM_C300130CA,CAALFM_C300140WA,CAALFM_C300150WA,CAALFM_C300160CA,CAALFM_C300170CA,DAL1,CAALFM_C300190WA,ETR1,CAALFM_C300210CA,HGT19,CAALFM_C300230CA |

## Polymorphic LOH candidates

These are windows seen both as LOH and as heterozygous in different
isolates: the cleanest candidates for an association analysis.

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032089.1 | 2620000 | 2630000 | 14 | 7 | 7 | 50% | 2.4 | CAALFM_C111970CA,MED10,CAALFM_C111990WA,CAALFM_C112000CA,KIP4 |
| NC_032089.1 | 3060000 | 3070000 | 14 | 7 | 7 | 50% | 2.5 | tA(AGC)7,LCB2,MODF,DOS2,SSK1 |
| NC_032089.1 | 3160000 | 3170000 | 14 | 7 | 7 | 50% | 1.8 | RIM101,CAALFM_C114350WA,WSC4,CAALFM_C114380CA,RPC10,MLH3,CAALFM_C114410WA,DDI1 |
| NC_032090.1 | 1630000 | 1640000 | 14 | 7 | 7 | 50% | 2.0 | BLM3,CAALFM_C208020CA,CAALFM_C208030WA,RPS10,SIT1,RPR1,CAALFM_C208060WA,MRS4 |
| NC_032091.1 | 60000 | 70000 | 14 | 7 | 7 | 50% | 1.6 | CAALFM_C300410CA,CAALFM_C300420WA,EST3,CAALFM_C300440WA,CAALFM_C300450CA,ATP5,CAALFM_C300470WA,DOT5 |
| NC_032091.1 | 930000 | 940000 | 14 | 7 | 7 | 50% | 2.6 | CAALFM_C304460WA,PKC1,RAS2,RAX1 |
| NC_032091.1 | 940000 | 950000 | 14 | 7 | 7 | 50% | 2.7 | RAX1,RPL19A,CAALFM_C304510WA,ADE2,TEC1 |
| NC_032091.1 | 970000 | 980000 | 14 | 7 | 7 | 50% | 4.2 | STP1,CAALFM_C304590WA,MEA1,CAALFM_C304620CA |
| NC_032091.1 | 1000000 | 1010000 | 14 | 7 | 7 | 50% | 4.5 | CAALFM_C304730CA,CAALFM_C304740CA,CAALFM_C304750WA,SEN1 |
| NC_032091.1 | 1020000 | 1030000 | 14 | 7 | 7 | 50% | 1.9 | CAALFM_C304790WA,CAALFM_C304800CA,CAALFM_C304810CA,SEC7 |
| NC_032091.1 | 1030000 | 1040000 | 14 | 7 | 7 | 50% | 3.4 | SEC7,FAS2,CAALFM_C304840CA,tK(CUU)2 |
| NC_032091.1 | 1180000 | 1190000 | 14 | 7 | 7 | 50% | 2.6 | CAALFM_C305320WA,CAALFM_C305330CA,DIE2,SMI1B,CAALFM_C305360CA |
| NC_032091.1 | 1230000 | 1240000 | 14 | 7 | 7 | 50% | 2.6 | TEA1,tV(AAC)5,tV(AAC)6,SNR6,CAALFM_C305510WA,DNM1 |
| NC_032091.1 | 1250000 | 1260000 | 14 | 7 | 7 | 50% | 2.4 | BAT22,ATO6,MNN14,ATO5,GTT1 |
| NC_032091.1 | 1290000 | 1300000 | 14 | 7 | 7 | 50% | 3.1 | CAALFM_C305760WA,SAM50,CRZ1,CAALFM_C305790CA,CAALFM_C305800WA |

## Panel-gene windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032091.1 | 1330000 | 1340000 | 14 | 9 | 5 | 64% | 3.5 | MRR1,CTA4,CAALFM_C305940CA,CAALFM_C305950WA |
| NC_032091.1 | 1040000 | 1050000 | 14 | 8 | 6 | 57% | 3.9 | SFP1,CAALFM_C304870WA,PIN3,CDR2 |
| NC_032091.1 | 1050000 | 1060000 | 14 | 8 | 6 | 57% | 4.2 | CDR2,NOP14,NCE102,CAALFM_C304920CA |
| NC_032091.1 | 1320000 | 1330000 | 14 | 4 | 10 | 29% | 1.6 | CAALFM_C305880CA,TRM12,CAALFM_C305900WA,ZCF35,MRR1 |
| NC_032091.1 | 850000 | 860000 | 14 | 3 | 11 | 21% | 5.3 | CDR11,CAALFM_C304080WA,SBP1,CAALFM_C304100WA,MBP1 |
| NC_032094.1 | 110000 | 120000 | 14 | 3 | 11 | 21% | 6.1 | YHM2,FCA1,CAALFM_C600630WA,CAALFM_C600640CA,RPS13,CAALFM_C600660CA,CDC14,CAALFM_C600680CA,CAALFM_C600690WA |
| NC_032091.1 | 1150000 | 1160000 | 14 | 2 | 12 | 14% | 3.6 | CDR1,SAP3,RPL8B,CAALFM_C305250CA,HGT5 |
| NC_032089.1 | 500000 | 510000 | 14 | 1 | 13 | 7% | 4.8 | CAALFM_C102390WA,MNN11,CAALFM_C102410CA,GSC1 |
| NC_032089.1 | 510000 | 520000 | 14 | 1 | 13 | 7% | 9.5 | GSC1,CAALFM_C102430CA,CAALFM_C102440CA |
| NC_032089.1 | 990000 | 1000000 | 14 | 1 | 13 | 7% | 4.8 | SYG1,ERG3,CAALFM_C104780CA,CAALFM_C104790WA,CAALFM_C104800CA |
| NC_032090.1 | 1310000 | 1320000 | 14 | 1 | 13 | 7% | 2.3 | CAALFM_C206430CA,CAALFM_C206440CA,RTA3,RTA2,CAALFM_C206480WA,CAALFM_C206490WA |
| NC_032093.1 | 410000 | 420000 | 14 | 1 | 13 | 7% | 20.3 | STI1,HAL9,TAC1 |
| NC_032093.1 | 760000 | 770000 | 14 | 1 | 13 | 7% | 2.6 | QCR2,RPO26,CAALFM_C503370CA,ARP1,FUR1,CAALFM_C503400CA,CAALFM_C503410CA,tE(UUC)5 |
| NC_032094.1 | 660000 | 670000 | 14 | 1 | 13 | 7% | 11.7 | MDL2,CAALFM_C603150CA,BMT6,MDR1,CAALFM_C603180CA |
| NC_032089.1 | 1850000 | 1860000 | 14 | 0 | 14 | 0% | 5.2 | SAM4,GCR3,CAF16,CAALFM_C108440CA,CDC42,UPC2 |
| NC_032089.1 | 1860000 | 1870000 | 14 | 0 | 14 | 0% | 6.4 | UPC2,CAALFM_C108470WA,APS3,CAALFM_C108490WA,ENO1,EAF6,CAALFM_C108520CA,CAALFM_C108530WA,CAALFM_C108540CA |
| NC_032091.1 | 700000 | 710000 | 14 | 0 | 14 | 0% | 10.0 | CAALFM_C303330CA,CAALFM_C303340CA,tE(UUC)1,FCY2,CAALFM_C303370CA |
| NC_032091.1 | 840000 | 850000 | 14 | 0 | 14 | 0% | 6.8 | PEX8,CAALFM_C304040WA,tA(AGC)2,HEM13,CDR11 |
| NC_032091.1 | 1140000 | 1150000 | 14 | 0 | 14 | 0% | 5.3 | DYN1,CDR1 |
| NC_032092.1 | 310000 | 320000 | 14 | 0 | 14 | 0% | 6.7 | NIP1,CAALFM_C401500WA,CAALFM_C401510WA,RPL20B,ERG251 |

## Per-contig summary

| contig | recurrent windows | median LOH rate | fixed LOH (>=90%) |
|---|---:|---:|---:|
| NC_032089.1 | 319 | 0.0% | 0 |
| NC_032090.1 | 224 | 7.1% | 0 |
| NC_032091.1 | 180 | 21.4% | 0 |
| NC_032092.1 | 161 | 0.0% | 0 |
| NC_032093.1 | 120 | 14.3% | 0 |
| NC_032094.1 | 104 | 0.0% | 0 |
| NC_032095.1 | 95 | 7.1% | 0 |
| NC_032096.1 | 229 | 7.1% | 8 |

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

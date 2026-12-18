# LOH-prone atlas pilot — kernel E

Generated 2026-12-18 05:24 UTC.

## Scope

- 8 expansion runs from the frozen expansion partition
  E (seed 20261216, recorded 2026-12-15 before execution).
- 8 completed, 8 usable at >= 90% genome coverage.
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
- Windows at >= 90% LOH: 7
- Polymorphic LOH windows (>=2 LOH, >=2 heterozygous observations): 261
- Recurrent windows overlapping panel genes: 21

## Top recurrent windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032096.1 | 1900000 | 1910000 | 8 | 8 | 0 | 100% | 0.0 | NIT2,PDK2,PEX13,CAALFM_CR08880CA,ASR2,CAALFM_CR08900CA |
| NC_032096.1 | 1910000 | 1920000 | 8 | 8 | 0 | 100% | 0.0 | RPN7,CAALFM_CR08920WA,CAALFM_CR08930CA,CAALFM_CR08940WA,ARP2,MPS1,tM(CAU)4,CAALFM_CR08980CA |
| NC_032096.1 | 1980000 | 1990000 | 8 | 8 | 0 | 100% | 0.0 | CAALFM_CR09330CA,CAALFM_CR09340WA,CAALFM_CR09350CA,FCY24,ELF1,PRE8 |
| NC_032096.1 | 2070000 | 2080000 | 8 | 8 | 0 | 100% | 0.0 | CAALFM_CR09740WA,CAALFM_CR09750CA,MED21,PMT5,IFA14 |
| NC_032096.1 | 2080000 | 2090000 | 8 | 8 | 0 | 100% | 0.0 | - |
| NC_032096.1 | 2090000 | 2100000 | 8 | 8 | 0 | 100% | 0.0 | ALO1,CAALFM_CR09800CA,CAALFM_CR09810WA,CAALFM_CR09830WA,CAALFM_CR09840CA |
| NC_032096.1 | 2140000 | 2150000 | 8 | 8 | 0 | 100% | 0.0 | CAALFM_CR09990WA,CAALFM_CR10000CA,MSS51,CAALFM_CR10020CA,FGR34,CAALFM_CR10040WA |
| NC_032089.1 | 3140000 | 3150000 | 8 | 7 | 1 | 88% | 0.6 | CAALFM_C114240WA,CAALFM_C114250CA,TIF35,CAALFM_C114270WA,NPL3,MDG1 |
| NC_032091.1 | 1520000 | 1530000 | 8 | 7 | 1 | 88% | 1.0 | TAF60,CAALFM_C306660CA,CAALFM_C306670CA,CAALFM_C306680CA,CAALFM_C306690CA,CAALFM_C306700CA |
| NC_032091.1 | 1530000 | 1540000 | 8 | 7 | 1 | 88% | 0.9 | CAALFM_C306710WA,PRP5,CAALFM_C306730WA,CAALFM_C306740WA |
| NC_032091.1 | 1550000 | 1560000 | 8 | 7 | 1 | 88% | 1.2 | TRY6,CAALFM_C306800CA,CAALFM_C306810WA,CAALFM_C306820CA,CAALFM_C306830CA |
| NC_032096.1 | 50000 | 60000 | 8 | 7 | 1 | 88% | 0.0 | PCK1,ALK2,CAALFM_CR00220WA,CAALFM_CR00230WA |
| NC_032096.1 | 100000 | 110000 | 8 | 7 | 1 | 88% | 0.3 | MMS22,SWC4,RTT109,CAALFM_CR00420WA,CAALFM_CR00430CA,LRG1 |
| NC_032096.1 | 190000 | 200000 | 8 | 7 | 1 | 88% | 1.1 | CAALFM_CR00820CA,CAALFM_CR00830WA,CAALFM_CR00840CA,GSL2,TMA19,CAALFM_CR00870CA |
| NC_032096.1 | 260000 | 270000 | 8 | 7 | 1 | 88% | 0.8 | CTF18,CAALFM_CR01170WA |

## Polymorphic LOH candidates

These are windows seen both as LOH and as heterozygous in different
isolates: the cleanest candidates for an association analysis.

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032089.1 | 3030000 | 3040000 | 8 | 4 | 4 | 50% | 0.8 | MYO2,CAALFM_C113790CA,DUR32,CAALFM_C113810WA,CAALFM_C113820CA,PDX1 |
| NC_032089.1 | 3150000 | 3160000 | 8 | 4 | 4 | 50% | 0.6 | MDG1,NCR1,CAALFM_C114310WA,CAALFM_C114320CA,CAALFM_C114330WA,RIM101 |
| NC_032090.1 | 1630000 | 1640000 | 8 | 4 | 4 | 50% | 1.8 | BLM3,CAALFM_C208020CA,CAALFM_C208030WA,RPS10,SIT1,RPR1,CAALFM_C208060WA,MRS4 |
| NC_032090.1 | 2220000 | 2230000 | 8 | 4 | 4 | 50% | 2.0 | CAALFM_C210820CA,CAALFM_C210830WA,RDH54,CAALFM_C210850CA,CAALFM_C210860CA,CAALFM_C210870WA |
| NC_032091.1 | 60000 | 70000 | 8 | 4 | 4 | 50% | 1.5 | CAALFM_C300410CA,CAALFM_C300420WA,EST3,CAALFM_C300440WA,CAALFM_C300450CA,ATP5,CAALFM_C300470WA,DOT5 |
| NC_032091.1 | 100000 | 110000 | 8 | 4 | 4 | 50% | 1.8 | CAALFM_C300630WA,CAALFM_C300640WA,NGT1,CAALFM_C300660WA |
| NC_032091.1 | 930000 | 940000 | 8 | 4 | 4 | 50% | 1.8 | CAALFM_C304460WA,PKC1,RAS2,RAX1 |
| NC_032091.1 | 960000 | 970000 | 8 | 4 | 4 | 50% | 0.6 | CAALFM_C304540CA,CMK1,MAK21,DUR35,STP1 |
| NC_032091.1 | 1030000 | 1040000 | 8 | 4 | 4 | 50% | 1.6 | SEC7,FAS2,CAALFM_C304840CA,tK(CUU)2 |
| NC_032091.1 | 1120000 | 1130000 | 8 | 4 | 4 | 50% | 3.5 | WOR2,RHB1,MCA1 |
| NC_032091.1 | 1170000 | 1180000 | 8 | 4 | 4 | 50% | 2.6 | CAALFM_C305300CA,USO6,CAALFM_C305320WA |
| NC_032091.1 | 1190000 | 1200000 | 8 | 4 | 4 | 50% | 1.6 | CAALFM_C305360CA,YST1,CAALFM_C305380WA,GPI1,CAALFM_C305400CA |
| NC_032091.1 | 1370000 | 1380000 | 8 | 4 | 4 | 50% | 0.5 | NOG1,CAALFM_C306040WA,CAALFM_C306050CA,ELP3,PBS2 |
| NC_032091.1 | 1390000 | 1400000 | 8 | 4 | 4 | 50% | 0.4 | CAALFM_C306110CA,GDA1,CAALFM_C306140WA,CAALFM_C306150WA |
| NC_032091.1 | 1470000 | 1480000 | 8 | 4 | 4 | 50% | 0.9 | AAF1,ECM15 |

## Panel-gene windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032091.1 | 1330000 | 1340000 | 8 | 6 | 2 | 75% | 2.6 | MRR1,CTA4,CAALFM_C305940CA,CAALFM_C305950WA |
| NC_032091.1 | 1040000 | 1050000 | 8 | 5 | 3 | 62% | 2.0 | SFP1,CAALFM_C304870WA,PIN3,CDR2 |
| NC_032091.1 | 1050000 | 1060000 | 8 | 5 | 3 | 62% | 2.8 | CDR2,NOP14,NCE102,CAALFM_C304920CA |
| NC_032091.1 | 1320000 | 1330000 | 8 | 5 | 3 | 62% | 1.8 | CAALFM_C305880CA,TRM12,CAALFM_C305900WA,ZCF35,MRR1 |
| NC_032091.1 | 1150000 | 1160000 | 8 | 2 | 6 | 25% | 1.7 | CDR1,SAP3,RPL8B,CAALFM_C305250CA,HGT5 |
| NC_032094.1 | 110000 | 120000 | 8 | 2 | 6 | 25% | 5.4 | YHM2,FCA1,CAALFM_C600630WA,CAALFM_C600640CA,RPS13,CAALFM_C600660CA,CDC14,CAALFM_C600680CA,CAALFM_C600690WA |
| NC_032091.1 | 850000 | 860000 | 8 | 1 | 7 | 12% | 4.8 | CDR11,CAALFM_C304080WA,SBP1,CAALFM_C304100WA,MBP1 |
| NC_032094.1 | 660000 | 670000 | 8 | 1 | 7 | 12% | 10.8 | MDL2,CAALFM_C603150CA,BMT6,MDR1,CAALFM_C603180CA |
| NC_032089.1 | 500000 | 510000 | 8 | 0 | 8 | 0% | 5.0 | CAALFM_C102390WA,MNN11,CAALFM_C102410CA,GSC1 |
| NC_032089.1 | 510000 | 520000 | 8 | 0 | 8 | 0% | 9.1 | GSC1,CAALFM_C102430CA,CAALFM_C102440CA |
| NC_032089.1 | 990000 | 1000000 | 8 | 0 | 8 | 0% | 5.5 | SYG1,ERG3,CAALFM_C104780CA,CAALFM_C104790WA,CAALFM_C104800CA |
| NC_032089.1 | 1850000 | 1860000 | 8 | 0 | 8 | 0% | 4.6 | SAM4,GCR3,CAF16,CAALFM_C108440CA,CDC42,UPC2 |
| NC_032089.1 | 1860000 | 1870000 | 8 | 0 | 8 | 0% | 4.9 | UPC2,CAALFM_C108470WA,APS3,CAALFM_C108490WA,ENO1,EAF6,CAALFM_C108520CA,CAALFM_C108530WA,CAALFM_C108540CA |
| NC_032090.1 | 1310000 | 1320000 | 8 | 0 | 8 | 0% | 4.0 | CAALFM_C206430CA,CAALFM_C206440CA,RTA3,RTA2,CAALFM_C206480WA,CAALFM_C206490WA |
| NC_032091.1 | 700000 | 710000 | 8 | 0 | 8 | 0% | 8.9 | CAALFM_C303330CA,CAALFM_C303340CA,tE(UUC)1,FCY2,CAALFM_C303370CA |
| NC_032091.1 | 840000 | 850000 | 8 | 0 | 8 | 0% | 6.4 | PEX8,CAALFM_C304040WA,tA(AGC)2,HEM13,CDR11 |
| NC_032091.1 | 1140000 | 1150000 | 8 | 0 | 8 | 0% | 3.8 | DYN1,CDR1 |
| NC_032092.1 | 310000 | 320000 | 8 | 0 | 8 | 0% | 4.3 | NIP1,CAALFM_C401500WA,CAALFM_C401510WA,RPL20B,ERG251 |
| NC_032093.1 | 140000 | 150000 | 8 | 0 | 8 | 0% | 8.0 | CAALFM_C500610CA,CAALFM_C500620WA,EXO1,SAM51,THR1,ERG11 |
| NC_032093.1 | 410000 | 420000 | 8 | 0 | 8 | 0% | 22.1 | STI1,HAL9,TAC1 |

## Per-contig summary

| contig | recurrent windows | median LOH rate | fixed LOH (>=90%) |
|---|---:|---:|---:|
| NC_032089.1 | 319 | 0.0% | 0 |
| NC_032090.1 | 224 | 0.0% | 0 |
| NC_032091.1 | 180 | 25.0% | 0 |
| NC_032092.1 | 161 | 0.0% | 0 |
| NC_032093.1 | 120 | 0.0% | 0 |
| NC_032094.1 | 104 | 0.0% | 0 |
| NC_032095.1 | 95 | 12.5% | 0 |
| NC_032096.1 | 229 | 0.0% | 7 |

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

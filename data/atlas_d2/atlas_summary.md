# LOH-prone atlas pilot — kernel D2

Generated 2026-12-16 08:03 UTC.

## Scope

- 15 expansion runs from the frozen expansion partition
  D2 (seed 20261216, recorded 2026-12-15 before execution).
- 15 completed, 12 usable at >= 90% genome coverage.
- Excluded for coverage: SRR3586456 (89.8%), SRR12486974 (0.0%), SRR5927901 (0.1%)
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
- Windows at >= 90% LOH: 6
- Polymorphic LOH windows (>=2 LOH, >=2 heterozygous observations): 301
- Recurrent windows overlapping panel genes: 21

## Top recurrent windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032096.1 | 2090000 | 2100000 | 12 | 12 | 0 | 100% | 0.0 | ALO1,CAALFM_CR09800CA,CAALFM_CR09810WA,CAALFM_CR09830WA,CAALFM_CR09840CA |
| NC_032096.1 | 2140000 | 2150000 | 12 | 12 | 0 | 100% | 0.0 | CAALFM_CR09990WA,CAALFM_CR10000CA,MSS51,CAALFM_CR10020CA,FGR34,CAALFM_CR10040WA |
| NC_032096.1 | 1980000 | 1990000 | 12 | 11 | 1 | 92% | 0.0 | CAALFM_CR09330CA,CAALFM_CR09340WA,CAALFM_CR09350CA,FCY24,ELF1,PRE8 |
| NC_032096.1 | 2220000 | 2230000 | 12 | 11 | 1 | 92% | 0.0 | CAALFM_CR10420WA,CAALFM_CR10430CA,CAALFM_CR10440WA,SPT3,CAALFM_CR10460WA,CAALFM_CR10470CA,PGA1 |
| NC_032096.1 | 2230000 | 2240000 | 12 | 11 | 1 | 92% | 0.0 | EIF4E,CAALFM_CR10500CA,CAALFM_CR10510WA,SLD5,CAALFM_CR10530WA,MCD1 |
| NC_032096.1 | 2120000 | 2130000 | 11 | 10 | 1 | 91% | 0.0 | GNP3,CAALFM_CR09920WA,CAALFM_CR09930WA,CAALFM_CR09940WA,SIK1,UGA3 |
| NC_032096.1 | 2080000 | 2090000 | 12 | 10 | 2 | 83% | 0.1 | - |
| NC_032096.1 | 2170000 | 2180000 | 12 | 10 | 2 | 83% | 0.0 | FAA4,CAALFM_CR10170CA,CAALFM_CR10180WA,CAALFM_CR10190CA,CAALFM_CR10200WA |
| NC_032096.1 | 2270000 | 2280000 | 12 | 10 | 2 | 83% | 0.0 | HMI1,CAALFM_CR10730CA,CAALFM_CR10740WA,CAALFM_CR10750CA,CAALFM_CR10760CA,CAALFM_CR10770WA,IAH1,MAL2,CAALFM_CR10800CA |
| NC_032091.1 | 1520000 | 1530000 | 12 | 9 | 3 | 75% | 1.1 | TAF60,CAALFM_C306660CA,CAALFM_C306670CA,CAALFM_C306680CA,CAALFM_C306690CA,CAALFM_C306700CA |
| NC_032091.1 | 1740000 | 1750000 | 12 | 9 | 3 | 75% | 0.3 | RIT1,CAALFM_C307630CA,FUM12,CAALFM_C307650CA,CAALFM_C307660WA,CAALFM_C307670WA,CAALFM_C307680WA |
| NC_032096.1 | 1900000 | 1910000 | 12 | 9 | 3 | 75% | 0.1 | NIT2,PDK2,PEX13,CAALFM_CR08880CA,ASR2,CAALFM_CR08900CA |
| NC_032096.1 | 1910000 | 1920000 | 12 | 9 | 3 | 75% | 0.1 | RPN7,CAALFM_CR08920WA,CAALFM_CR08930CA,CAALFM_CR08940WA,ARP2,MPS1,tM(CAU)4,CAALFM_CR08980CA |
| NC_032096.1 | 1940000 | 1950000 | 12 | 9 | 3 | 75% | 0.1 | CAALFM_CR09090CA,CAALFM_CR09100CA,CAALFM_CR09110CA,TUB1,CAALFM_CR09140CA |
| NC_032091.1 | 1530000 | 1540000 | 12 | 8 | 4 | 67% | 1.0 | CAALFM_C306710WA,PRP5,CAALFM_C306730WA,CAALFM_C306740WA |

## Polymorphic LOH candidates

These are windows seen both as LOH and as heterozygous in different
isolates: the cleanest candidates for an association analysis.

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032091.1 | 1420000 | 1430000 | 12 | 6 | 6 | 50% | 0.8 | OAC1,CYM1,CAALFM_C306240CA,ERV25,CAALFM_C306260CA,CAALFM_C306270CA,CAALFM_C306280WA |
| NC_032091.1 | 1490000 | 1500000 | 12 | 6 | 6 | 50% | 1.6 | HST6,CAALFM_C306520CA,CAALFM_C306530WA,CAALFM_C306540CA,CAALFM_C306550CA,CAALFM_C306560WA,OPI3 |
| NC_032091.1 | 1500000 | 1510000 | 12 | 6 | 6 | 50% | 2.8 | JEN1,LYS9,CAALFM_C306600CA,CAALFM_C306610WA |
| NC_032091.1 | 1770000 | 1780000 | 12 | 6 | 6 | 50% | 0.6 | NUP159,STD1,CAALFM_C307800CA,SEC61,CAALFM_C307820WA,FBP1,CAALFM_C307840CA,CAALFM_C307850WA,MRR2 |
| NC_032093.1 | 20000 | 30000 | 12 | 6 | 6 | 50% | 2.4 | CAALFM_C500170WA,AFL1,FAS1 |
| NC_032093.1 | 40000 | 50000 | 12 | 6 | 6 | 50% | 1.7 | CAALFM_C500230CA,SKN7,CAALFM_C500250CA,CAALFM_C500260WA,PGA14,CAALFM_C500280CA,DUS4,SMC4 |
| NC_032093.1 | 50000 | 60000 | 12 | 6 | 6 | 50% | 1.9 | SMC4,CAALFM_C500310CA,CAALFM_C500320WA,CAALFM_C500330CA |
| NC_032095.1 | 20000 | 30000 | 12 | 6 | 6 | 50% | 4.0 | CAALFM_C700160CA,VPS70,FAR1,CAALFM_C700190WA,CAALFM_C700200WA,CAALFM_C700210CA |
| NC_032095.1 | 30000 | 40000 | 12 | 6 | 6 | 50% | 2.1 | CAALFM_C700210CA,CAALFM_C700220WA,CAALFM_C700230WA,CAALFM_C700240WA,CAALFM_C700250CA,CAALFM_C700260CA,CAALFM_C700270WA |
| NC_032095.1 | 200000 | 210000 | 12 | 6 | 6 | 50% | 4.9 | CAALFM_C700940WA,YML6,RPS18,YOX1,PHM5 |
| NC_032095.1 | 210000 | 220000 | 12 | 6 | 6 | 50% | 2.7 | PHM5,RPP0,CAALFM_C701000CA,CAALFM_C701010WA,CAALFM_C701020CA,CAALFM_C701030CA,CAALFM_C701040CA |
| NC_032095.1 | 880000 | 890000 | 12 | 6 | 6 | 50% | 2.8 | HLJ1,CAALFM_C704060WA,CAALFM_C704070CA,CAALFM_C704080CA,CAALFM_C704090CA,MED9 |
| NC_032095.1 | 910000 | 920000 | 12 | 6 | 6 | 50% | 2.2 | NRG1 |
| NC_032095.1 | 920000 | 930000 | 12 | 6 | 6 | 50% | 4.4 | CAALFM_C704240CA,TPO2 |
| NC_032096.1 | 30000 | 40000 | 12 | 6 | 6 | 50% | 0.8 | CAALFM_CR00110WA,MKC1,CAALFM_CR00130CA,REP1,POT1 |

## Panel-gene windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032091.1 | 1040000 | 1050000 | 12 | 4 | 8 | 33% | 4.3 | SFP1,CAALFM_C304870WA,PIN3,CDR2 |
| NC_032091.1 | 1050000 | 1060000 | 12 | 4 | 8 | 33% | 5.9 | CDR2,NOP14,NCE102,CAALFM_C304920CA |
| NC_032091.1 | 1320000 | 1330000 | 12 | 4 | 8 | 33% | 3.2 | CAALFM_C305880CA,TRM12,CAALFM_C305900WA,ZCF35,MRR1 |
| NC_032091.1 | 1330000 | 1340000 | 12 | 4 | 8 | 33% | 5.0 | MRR1,CTA4,CAALFM_C305940CA,CAALFM_C305950WA |
| NC_032094.1 | 110000 | 120000 | 12 | 3 | 9 | 25% | 3.7 | YHM2,FCA1,CAALFM_C600630WA,CAALFM_C600640CA,RPS13,CAALFM_C600660CA,CDC14,CAALFM_C600680CA,CAALFM_C600690WA |
| NC_032090.1 | 1310000 | 1320000 | 12 | 2 | 10 | 17% | 4.2 | CAALFM_C206430CA,CAALFM_C206440CA,RTA3,RTA2,CAALFM_C206480WA,CAALFM_C206490WA |
| NC_032091.1 | 850000 | 860000 | 12 | 1 | 11 | 8% | 6.6 | CDR11,CAALFM_C304080WA,SBP1,CAALFM_C304100WA,MBP1 |
| NC_032091.1 | 1140000 | 1150000 | 12 | 1 | 11 | 8% | 7.6 | DYN1,CDR1 |
| NC_032093.1 | 760000 | 770000 | 12 | 1 | 11 | 8% | 6.4 | QCR2,RPO26,CAALFM_C503370CA,ARP1,FUR1,CAALFM_C503400CA,CAALFM_C503410CA,tE(UUC)5 |
| NC_032094.1 | 660000 | 670000 | 12 | 1 | 11 | 8% | 12.7 | MDL2,CAALFM_C603150CA,BMT6,MDR1,CAALFM_C603180CA |
| NC_032089.1 | 500000 | 510000 | 11 | 0 | 11 | 0% | 4.9 | CAALFM_C102390WA,MNN11,CAALFM_C102410CA,GSC1 |
| NC_032089.1 | 510000 | 520000 | 12 | 0 | 12 | 0% | 8.7 | GSC1,CAALFM_C102430CA,CAALFM_C102440CA |
| NC_032089.1 | 990000 | 1000000 | 12 | 0 | 12 | 0% | 5.8 | SYG1,ERG3,CAALFM_C104780CA,CAALFM_C104790WA,CAALFM_C104800CA |
| NC_032089.1 | 1850000 | 1860000 | 12 | 0 | 12 | 0% | 4.7 | SAM4,GCR3,CAF16,CAALFM_C108440CA,CDC42,UPC2 |
| NC_032089.1 | 1860000 | 1870000 | 12 | 0 | 12 | 0% | 5.6 | UPC2,CAALFM_C108470WA,APS3,CAALFM_C108490WA,ENO1,EAF6,CAALFM_C108520CA,CAALFM_C108530WA,CAALFM_C108540CA |
| NC_032091.1 | 700000 | 710000 | 12 | 0 | 12 | 0% | 7.5 | CAALFM_C303330CA,CAALFM_C303340CA,tE(UUC)1,FCY2,CAALFM_C303370CA |
| NC_032091.1 | 840000 | 850000 | 12 | 0 | 12 | 0% | 6.8 | PEX8,CAALFM_C304040WA,tA(AGC)2,HEM13,CDR11 |
| NC_032091.1 | 1150000 | 1160000 | 12 | 0 | 12 | 0% | 4.7 | CDR1,SAP3,RPL8B,CAALFM_C305250CA,HGT5 |
| NC_032092.1 | 310000 | 320000 | 12 | 0 | 12 | 0% | 5.4 | NIP1,CAALFM_C401500WA,CAALFM_C401510WA,RPL20B,ERG251 |
| NC_032093.1 | 140000 | 150000 | 12 | 0 | 12 | 0% | 6.8 | CAALFM_C500610CA,CAALFM_C500620WA,EXO1,SAM51,THR1,ERG11 |

## Per-contig summary

| contig | recurrent windows | median LOH rate | fixed LOH (>=90%) |
|---|---:|---:|---:|
| NC_032089.1 | 319 | 0.0% | 0 |
| NC_032090.1 | 224 | 8.3% | 0 |
| NC_032091.1 | 180 | 13.3% | 0 |
| NC_032092.1 | 161 | 0.0% | 0 |
| NC_032093.1 | 120 | 0.0% | 0 |
| NC_032094.1 | 104 | 0.0% | 0 |
| NC_032095.1 | 95 | 8.3% | 0 |
| NC_032096.1 | 229 | 8.3% | 6 |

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

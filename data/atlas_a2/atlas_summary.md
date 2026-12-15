# LOH-prone atlas pilot — kernel A2

Generated 2026-12-15 00:23 UTC.

## Scope

- 5 continuation runs completing the frozen
  kernel A assignment from 2026-12-12.
- 5 completed, 5 usable at >= 90% genome coverage.
- Excluded for coverage: none
- Runs are disjoint between kernel A and kernel B; merge both window tables
  for the 90-run pilot.
- Reads capped at 3,000,000 pairs per run, sampled uniformly across
  the file with a shared Park-Miller stream for both mates.
- Windows: 10,000 bp; a window is assessable when >= 80% of
  its bases reach 10x. A window is LOH when assessable and it has zero
  heterozygous calls passing QUAL >= 30, DP >= 10.
- A window enters the recurrent table when observed in >= 3 usable runs.

## Headline numbers

- Windows with data: 1,432
- Recurrent windows: 1,428
- Median LOH rate among recurrent windows: 0.0%
- Windows at >= 90% LOH: 3
- Polymorphic LOH windows (>=2 LOH, >=2 heterozygous observations): 176
- Recurrent windows overlapping panel genes: 21

## Top recurrent windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032095.1 | 860000 | 870000 | 5 | 5 | 0 | 100% | 0.0 | OGG1,RPP1B,MAM33,CLB4,tL(UAA)5,UME1,CAALFM_C703970CA,CAALFM_C703980WA,CAALFM_C703990CA |
| NC_032095.1 | 870000 | 880000 | 5 | 5 | 0 | 100% | 0.0 | CAALFM_C703990CA,CAALFM_C704000WA,CAALFM_C704010WA,PRE5,KAP120,NPT1 |
| NC_032096.1 | 2220000 | 2230000 | 5 | 5 | 0 | 100% | 0.0 | CAALFM_CR10420WA,CAALFM_CR10430CA,CAALFM_CR10440WA,SPT3,CAALFM_CR10460WA,CAALFM_CR10470CA,PGA1 |
| NC_032095.1 | 90000 | 100000 | 5 | 4 | 1 | 80% | 0.0 | GLN4,THG1,RPA135,CAALFM_C700580CA,CAALFM_C700590WA,CAALFM_C700600CA,CAALFM_C700610CA |
| NC_032095.1 | 210000 | 220000 | 5 | 4 | 1 | 80% | 0.1 | PHM5,RPP0,CAALFM_C701000CA,CAALFM_C701010WA,CAALFM_C701020CA,CAALFM_C701030CA,CAALFM_C701040CA |
| NC_032095.1 | 380000 | 390000 | 5 | 4 | 1 | 80% | 0.5 | LPI9,RPL5,PFK2 |
| NC_032095.1 | 900000 | 910000 | 5 | 4 | 1 | 80% | 0.0 | FAA2-3,UTP18,CAALFM_C704200CA,CAALFM_C704210CA |
| NC_032096.1 | 1910000 | 1920000 | 5 | 4 | 1 | 80% | 0.0 | RPN7,CAALFM_CR08920WA,CAALFM_CR08930CA,CAALFM_CR08940WA,ARP2,MPS1,tM(CAU)4,CAALFM_CR08980CA |
| NC_032096.1 | 1970000 | 1980000 | 5 | 4 | 1 | 80% | 0.2 | CBP1,THI13,SCO1,CAALFM_CR09310WA,PHO88,CAALFM_CR09330CA |
| NC_032096.1 | 2080000 | 2090000 | 5 | 4 | 1 | 80% | 0.0 | - |
| NC_032096.1 | 2090000 | 2100000 | 5 | 4 | 1 | 80% | 0.0 | ALO1,CAALFM_CR09800CA,CAALFM_CR09810WA,CAALFM_CR09830WA,CAALFM_CR09840CA |
| NC_032096.1 | 2140000 | 2150000 | 5 | 4 | 1 | 80% | 0.0 | CAALFM_CR09990WA,CAALFM_CR10000CA,MSS51,CAALFM_CR10020CA,FGR34,CAALFM_CR10040WA |
| NC_032096.1 | 2150000 | 2160000 | 5 | 4 | 1 | 80% | 0.0 | CAALFM_CR10040WA,CAALFM_CR10060WA,ZCF39,INO1 |
| NC_032096.1 | 2190000 | 2200000 | 5 | 4 | 1 | 80% | 0.0 | AHA1,CAALFM_CR10280WA,CAALFM_CR10290CA,PUP1,CAALFM_CR10310WA,CAALFM_CR10320WA |
| NC_032096.1 | 2230000 | 2240000 | 5 | 4 | 1 | 80% | 0.0 | EIF4E,CAALFM_CR10500CA,CAALFM_CR10510WA,SLD5,CAALFM_CR10530WA,MCD1 |

## Polymorphic LOH candidates

These are windows seen both as LOH and as heterozygous in different
isolates: the cleanest candidates for an association analysis.

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032089.1 | 2620000 | 2630000 | 5 | 2 | 3 | 40% | 7.8 | CAALFM_C111970CA,MED10,CAALFM_C111990WA,CAALFM_C112000CA,KIP4 |
| NC_032089.1 | 3020000 | 3030000 | 5 | 2 | 3 | 40% | 4.3 | CAALFM_C113750CA,AGM1,CAALFM_C113770CA,MYO2 |
| NC_032089.1 | 3100000 | 3110000 | 5 | 2 | 3 | 40% | 4.1 | CAALFM_C114080WA,CAALFM_C114090WA,YPT52,RPL4B,RBE1 |
| NC_032089.1 | 3140000 | 3150000 | 5 | 2 | 3 | 40% | 3.8 | CAALFM_C114240WA,CAALFM_C114250CA,TIF35,CAALFM_C114270WA,NPL3,MDG1 |
| NC_032089.1 | 3160000 | 3170000 | 5 | 2 | 3 | 40% | 4.7 | RIM101,CAALFM_C114350WA,WSC4,CAALFM_C114380CA,RPC10,MLH3,CAALFM_C114410WA,DDI1 |
| NC_032090.1 | 270000 | 280000 | 5 | 2 | 3 | 40% | 3.2 | CAALFM_C201490CA,CAALFM_C201500WA,CAALFM_C201510CA,PPE1,CAALFM_C201530CA,CAALFM_C201540WA,SMP2 |
| NC_032090.1 | 1630000 | 1640000 | 5 | 2 | 3 | 40% | 3.6 | BLM3,CAALFM_C208020CA,CAALFM_C208030WA,RPS10,SIT1,RPR1,CAALFM_C208060WA,MRS4 |
| NC_032090.1 | 2200000 | 2210000 | 5 | 2 | 3 | 40% | 0.1 | TPS3,CAALFM_C210700CA,TIF11,CAALFM_C210720CA,CAALFM_C210730WA,CAALFM_C210740CA,AKL1 |
| NC_032090.1 | 2210000 | 2220000 | 5 | 2 | 3 | 40% | 0.1 | AKL1,CAALFM_C210760CA,RPC11,PSO2,CAALFM_C210790CA,CAALFM_C210800WA,CAALFM_C210810WA,CAALFM_C210820CA |
| NC_032090.1 | 2220000 | 2230000 | 5 | 2 | 3 | 40% | 2.2 | CAALFM_C210820CA,CAALFM_C210830WA,RDH54,CAALFM_C210850CA,CAALFM_C210860CA,CAALFM_C210870WA |
| NC_032091.1 | 20000 | 30000 | 5 | 2 | 3 | 40% | 3.9 | CAALFM_C300130CA,CAALFM_C300140WA,CAALFM_C300150WA,CAALFM_C300160CA,CAALFM_C300170CA,DAL1,CAALFM_C300190WA,ETR1,CAALFM_C300210CA,HGT19,CAALFM_C300230CA |
| NC_032091.1 | 30000 | 40000 | 5 | 2 | 3 | 40% | 2.5 | HGT19,CAALFM_C300230CA,GLO3,TIM44,BNA4,CAALFM_C300270CA,ULP3,RPT2 |
| NC_032091.1 | 40000 | 50000 | 5 | 2 | 3 | 40% | 3.7 | RPT2,CAALFM_C300300WA,CAALFM_C300310CA,RHR2,UTP8,CAALFM_C300340WA,TPT1 |
| NC_032091.1 | 50000 | 60000 | 5 | 2 | 3 | 40% | 2.7 | CAALFM_C300360WA,BUD21,CAALFM_C300380CA,CAALFM_C300390WA,CAALFM_C300400CA,CAALFM_C300410CA,CAALFM_C300420WA |
| NC_032091.1 | 60000 | 70000 | 5 | 2 | 3 | 40% | 4.1 | CAALFM_C300410CA,CAALFM_C300420WA,EST3,CAALFM_C300440WA,CAALFM_C300450CA,ATP5,CAALFM_C300470WA,DOT5 |

## Panel-gene windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032091.1 | 1040000 | 1050000 | 5 | 2 | 3 | 40% | 5.7 | SFP1,CAALFM_C304870WA,PIN3,CDR2 |
| NC_032091.1 | 1050000 | 1060000 | 5 | 2 | 3 | 40% | 7.1 | CDR2,NOP14,NCE102,CAALFM_C304920CA |
| NC_032091.1 | 1330000 | 1340000 | 5 | 2 | 3 | 40% | 6.1 | MRR1,CTA4,CAALFM_C305940CA,CAALFM_C305950WA |
| NC_032090.1 | 1310000 | 1320000 | 5 | 1 | 4 | 20% | 7.3 | CAALFM_C206430CA,CAALFM_C206440CA,RTA3,RTA2,CAALFM_C206480WA,CAALFM_C206490WA |
| NC_032091.1 | 850000 | 860000 | 5 | 1 | 4 | 20% | 4.9 | CDR11,CAALFM_C304080WA,SBP1,CAALFM_C304100WA,MBP1 |
| NC_032089.1 | 500000 | 510000 | 5 | 0 | 5 | 0% | 5.0 | CAALFM_C102390WA,MNN11,CAALFM_C102410CA,GSC1 |
| NC_032089.1 | 510000 | 520000 | 5 | 0 | 5 | 0% | 9.1 | GSC1,CAALFM_C102430CA,CAALFM_C102440CA |
| NC_032089.1 | 990000 | 1000000 | 5 | 0 | 5 | 0% | 6.4 | SYG1,ERG3,CAALFM_C104780CA,CAALFM_C104790WA,CAALFM_C104800CA |
| NC_032089.1 | 1850000 | 1860000 | 5 | 0 | 5 | 0% | 5.2 | SAM4,GCR3,CAF16,CAALFM_C108440CA,CDC42,UPC2 |
| NC_032089.1 | 1860000 | 1870000 | 5 | 0 | 5 | 0% | 6.8 | UPC2,CAALFM_C108470WA,APS3,CAALFM_C108490WA,ENO1,EAF6,CAALFM_C108520CA,CAALFM_C108530WA,CAALFM_C108540CA |
| NC_032091.1 | 700000 | 710000 | 5 | 0 | 5 | 0% | 8.7 | CAALFM_C303330CA,CAALFM_C303340CA,tE(UUC)1,FCY2,CAALFM_C303370CA |
| NC_032091.1 | 840000 | 850000 | 5 | 0 | 5 | 0% | 6.8 | PEX8,CAALFM_C304040WA,tA(AGC)2,HEM13,CDR11 |
| NC_032091.1 | 1140000 | 1150000 | 5 | 0 | 5 | 0% | 8.8 | DYN1,CDR1 |
| NC_032091.1 | 1150000 | 1160000 | 5 | 0 | 5 | 0% | 5.6 | CDR1,SAP3,RPL8B,CAALFM_C305250CA,HGT5 |
| NC_032091.1 | 1320000 | 1330000 | 5 | 0 | 5 | 0% | 6.0 | CAALFM_C305880CA,TRM12,CAALFM_C305900WA,ZCF35,MRR1 |
| NC_032092.1 | 310000 | 320000 | 5 | 0 | 5 | 0% | 6.1 | NIP1,CAALFM_C401500WA,CAALFM_C401510WA,RPL20B,ERG251 |
| NC_032093.1 | 140000 | 150000 | 5 | 0 | 5 | 0% | 5.5 | CAALFM_C500610CA,CAALFM_C500620WA,EXO1,SAM51,THR1,ERG11 |
| NC_032093.1 | 410000 | 420000 | 5 | 0 | 5 | 0% | 21.2 | STI1,HAL9,TAC1 |
| NC_032093.1 | 760000 | 770000 | 5 | 0 | 5 | 0% | 9.1 | QCR2,RPO26,CAALFM_C503370CA,ARP1,FUR1,CAALFM_C503400CA,CAALFM_C503410CA,tE(UUC)5 |
| NC_032094.1 | 110000 | 120000 | 5 | 0 | 5 | 0% | 7.8 | YHM2,FCA1,CAALFM_C600630WA,CAALFM_C600640CA,RPS13,CAALFM_C600660CA,CDC14,CAALFM_C600680CA,CAALFM_C600690WA |

## Per-contig summary

| contig | recurrent windows | median LOH rate | fixed LOH (>=90%) |
|---|---:|---:|---:|
| NC_032089.1 | 319 | 0.0% | 0 |
| NC_032090.1 | 223 | 0.0% | 0 |
| NC_032091.1 | 180 | 20.0% | 0 |
| NC_032092.1 | 160 | 0.0% | 0 |
| NC_032093.1 | 119 | 0.0% | 0 |
| NC_032094.1 | 104 | 0.0% | 0 |
| NC_032095.1 | 94 | 20.0% | 2 |
| NC_032096.1 | 229 | 0.0% | 1 |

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

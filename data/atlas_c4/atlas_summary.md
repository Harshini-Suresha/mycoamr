# LOH-prone atlas pilot — kernel C4

Generated 2026-12-17 17:01 UTC.

## Scope

- 7 expansion runs from the frozen expansion partition
  C4 (seed 20261216, recorded 2026-12-15 before execution).
- 4 completed, 4 usable at >= 90% genome coverage.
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
- Windows at >= 90% LOH: 21
- Polymorphic LOH windows (>=2 LOH, >=2 heterozygous observations): 53
- Recurrent windows overlapping panel genes: 21

## Top recurrent windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032091.1 | 1480000 | 1490000 | 4 | 4 | 0 | 100% | 0.0 | CAALFM_C306490WA,UBA1,HST6 |
| NC_032091.1 | 1490000 | 1500000 | 4 | 4 | 0 | 100% | 0.0 | HST6,CAALFM_C306520CA,CAALFM_C306530WA,CAALFM_C306540CA,CAALFM_C306550CA,CAALFM_C306560WA,OPI3 |
| NC_032091.1 | 1510000 | 1520000 | 4 | 4 | 0 | 100% | 0.0 | FUN31,CAALFM_C306630WA,CAALFM_C306640WA,TAF60 |
| NC_032091.1 | 1530000 | 1540000 | 4 | 4 | 0 | 100% | 0.0 | CAALFM_C306710WA,PRP5,CAALFM_C306730WA,CAALFM_C306740WA |
| NC_032091.1 | 1580000 | 1590000 | 4 | 4 | 0 | 100% | 0.0 | ISA2,TPD3,CAALFM_C306920WA,CAALFM_C306940WA |
| NC_032093.1 | 790000 | 800000 | 4 | 4 | 0 | 100% | 0.0 | CAALFM_C503520WA,CAALFM_C503530CA,RPS25B,CAALFM_C503550WA,CAALFM_C503560WA,CAALFM_C503570WA,CAC2 |
| NC_032093.1 | 1190000 | 1190845 | 4 | 4 | 0 | 100% | 0.0 | - |
| NC_032095.1 | 870000 | 880000 | 4 | 4 | 0 | 100% | 0.0 | CAALFM_C703990CA,CAALFM_C704000WA,CAALFM_C704010WA,PRE5,KAP120,NPT1 |
| NC_032095.1 | 890000 | 900000 | 4 | 4 | 0 | 100% | 0.0 | MED9,CAALFM_C704110WA,CAALFM_C704120WA,SUI3,CAALFM_C704140CA,CAALFM_C704150WA,CAALFM_C704160WA,CAALFM_C704170WA |
| NC_032096.1 | 50000 | 60000 | 4 | 4 | 0 | 100% | 0.0 | PCK1,ALK2,CAALFM_CR00220WA,CAALFM_CR00230WA |
| NC_032096.1 | 140000 | 150000 | 4 | 4 | 0 | 100% | 0.0 | PHO81,CAALFM_CR00600CA,IFF4,ARG1 |
| NC_032096.1 | 160000 | 170000 | 4 | 4 | 0 | 100% | 0.0 | ACC1,CAALFM_CR00650WA,CAALFM_CR00660WA,CAALFM_CR00670CA,BUD22,CAALFM_CR00690CA |
| NC_032096.1 | 260000 | 270000 | 4 | 4 | 0 | 100% | 0.0 | CTF18,CAALFM_CR01170WA |
| NC_032096.1 | 1850000 | 1860000 | 4 | 4 | 0 | 100% | 0.0 | SKI2,CAALFM_CR08580CA,CAALFM_CR08590WA,PEX19,CAALFM_CR08610WA,CAALFM_CR08620CA,CDC23,CAALFM_CR08640CA |
| NC_032096.1 | 1910000 | 1920000 | 4 | 4 | 0 | 100% | 0.0 | RPN7,CAALFM_CR08920WA,CAALFM_CR08930CA,CAALFM_CR08940WA,ARP2,MPS1,tM(CAU)4,CAALFM_CR08980CA |

## Polymorphic LOH candidates

These are windows seen both as LOH and as heterozygous in different
isolates: the cleanest candidates for an association analysis.

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032089.1 | 3020000 | 3030000 | 4 | 2 | 2 | 50% | 0.5 | CAALFM_C113750CA,AGM1,CAALFM_C113770CA,MYO2 |
| NC_032089.1 | 3030000 | 3040000 | 4 | 2 | 2 | 50% | 2.0 | MYO2,CAALFM_C113790CA,DUR32,CAALFM_C113810WA,CAALFM_C113820CA,PDX1 |
| NC_032089.1 | 3150000 | 3160000 | 4 | 2 | 2 | 50% | 1.7 | MDG1,NCR1,CAALFM_C114310WA,CAALFM_C114320CA,CAALFM_C114330WA,RIM101 |
| NC_032090.1 | 270000 | 280000 | 4 | 2 | 2 | 50% | 0.6 | CAALFM_C201490CA,CAALFM_C201500WA,CAALFM_C201510CA,PPE1,CAALFM_C201530CA,CAALFM_C201540WA,SMP2 |
| NC_032090.1 | 1630000 | 1640000 | 4 | 2 | 2 | 50% | 1.4 | BLM3,CAALFM_C208020CA,CAALFM_C208030WA,RPS10,SIT1,RPR1,CAALFM_C208060WA,MRS4 |
| NC_032090.1 | 2190000 | 2200000 | 4 | 2 | 2 | 50% | 1.6 | RPS4A,CAALFM_C210630WA,MTR2,CAALFM_C210650WA,ASH1,CAALFM_C210670WA,CAALFM_C210680WA,TPS3 |
| NC_032090.1 | 2200000 | 2210000 | 4 | 2 | 2 | 50% | 1.2 | TPS3,CAALFM_C210700CA,TIF11,CAALFM_C210720CA,CAALFM_C210730WA,CAALFM_C210740CA,AKL1 |
| NC_032090.1 | 2220000 | 2230000 | 4 | 2 | 2 | 50% | 3.6 | CAALFM_C210820CA,CAALFM_C210830WA,RDH54,CAALFM_C210850CA,CAALFM_C210860CA,CAALFM_C210870WA |
| NC_032091.1 | 20000 | 30000 | 4 | 2 | 2 | 50% | 1.5 | CAALFM_C300130CA,CAALFM_C300140WA,CAALFM_C300150WA,CAALFM_C300160CA,CAALFM_C300170CA,DAL1,CAALFM_C300190WA,ETR1,CAALFM_C300210CA,HGT19,CAALFM_C300230CA |
| NC_032091.1 | 40000 | 50000 | 4 | 2 | 2 | 50% | 1.6 | RPT2,CAALFM_C300300WA,CAALFM_C300310CA,RHR2,UTP8,CAALFM_C300340WA,TPT1 |
| NC_032091.1 | 100000 | 110000 | 4 | 2 | 2 | 50% | 1.2 | CAALFM_C300630WA,CAALFM_C300640WA,NGT1,CAALFM_C300660WA |
| NC_032091.1 | 940000 | 950000 | 4 | 2 | 2 | 50% | 2.3 | RAX1,RPL19A,CAALFM_C304510WA,ADE2,TEC1 |
| NC_032091.1 | 1000000 | 1010000 | 4 | 2 | 2 | 50% | 2.6 | CAALFM_C304730CA,CAALFM_C304740CA,CAALFM_C304750WA,SEN1 |
| NC_032091.1 | 1090000 | 1100000 | 4 | 2 | 2 | 50% | 1.3 | CAALFM_C305060WA,CEM1,CAALFM_C305080WA,CAALFM_C305090CA,RPL18,CAALFM_C305110WA,CAALFM_C305120CA,THI4 |
| NC_032091.1 | 1180000 | 1190000 | 4 | 2 | 2 | 50% | 1.8 | CAALFM_C305320WA,CAALFM_C305330CA,DIE2,SMI1B,CAALFM_C305360CA |

## Panel-gene windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032091.1 | 1040000 | 1050000 | 4 | 3 | 1 | 75% | 0.8 | SFP1,CAALFM_C304870WA,PIN3,CDR2 |
| NC_032091.1 | 1050000 | 1060000 | 4 | 3 | 1 | 75% | 1.2 | CDR2,NOP14,NCE102,CAALFM_C304920CA |
| NC_032091.1 | 1330000 | 1340000 | 4 | 3 | 1 | 75% | 0.2 | MRR1,CTA4,CAALFM_C305940CA,CAALFM_C305950WA |
| NC_032091.1 | 1320000 | 1330000 | 4 | 2 | 2 | 50% | 0.2 | CAALFM_C305880CA,TRM12,CAALFM_C305900WA,ZCF35,MRR1 |
| NC_032091.1 | 1150000 | 1160000 | 4 | 1 | 3 | 25% | 1.9 | CDR1,SAP3,RPL8B,CAALFM_C305250CA,HGT5 |
| NC_032089.1 | 500000 | 510000 | 4 | 0 | 4 | 0% | 5.7 | CAALFM_C102390WA,MNN11,CAALFM_C102410CA,GSC1 |
| NC_032089.1 | 510000 | 520000 | 4 | 0 | 4 | 0% | 10.8 | GSC1,CAALFM_C102430CA,CAALFM_C102440CA |
| NC_032089.1 | 990000 | 1000000 | 4 | 0 | 4 | 0% | 5.9 | SYG1,ERG3,CAALFM_C104780CA,CAALFM_C104790WA,CAALFM_C104800CA |
| NC_032089.1 | 1850000 | 1860000 | 4 | 0 | 4 | 0% | 5.6 | SAM4,GCR3,CAF16,CAALFM_C108440CA,CDC42,UPC2 |
| NC_032089.1 | 1860000 | 1870000 | 4 | 0 | 4 | 0% | 6.4 | UPC2,CAALFM_C108470WA,APS3,CAALFM_C108490WA,ENO1,EAF6,CAALFM_C108520CA,CAALFM_C108530WA,CAALFM_C108540CA |
| NC_032090.1 | 1310000 | 1320000 | 4 | 0 | 4 | 0% | 1.6 | CAALFM_C206430CA,CAALFM_C206440CA,RTA3,RTA2,CAALFM_C206480WA,CAALFM_C206490WA |
| NC_032091.1 | 700000 | 710000 | 4 | 0 | 4 | 0% | 9.9 | CAALFM_C303330CA,CAALFM_C303340CA,tE(UUC)1,FCY2,CAALFM_C303370CA |
| NC_032091.1 | 840000 | 850000 | 4 | 0 | 4 | 0% | 6.4 | PEX8,CAALFM_C304040WA,tA(AGC)2,HEM13,CDR11 |
| NC_032091.1 | 850000 | 860000 | 4 | 0 | 4 | 0% | 6.0 | CDR11,CAALFM_C304080WA,SBP1,CAALFM_C304100WA,MBP1 |
| NC_032091.1 | 1140000 | 1150000 | 4 | 0 | 4 | 0% | 3.5 | DYN1,CDR1 |
| NC_032092.1 | 310000 | 320000 | 4 | 0 | 4 | 0% | 7.0 | NIP1,CAALFM_C401500WA,CAALFM_C401510WA,RPL20B,ERG251 |
| NC_032093.1 | 140000 | 150000 | 4 | 0 | 4 | 0% | 7.5 | CAALFM_C500610CA,CAALFM_C500620WA,EXO1,SAM51,THR1,ERG11 |
| NC_032093.1 | 410000 | 420000 | 4 | 0 | 4 | 0% | 22.9 | STI1,HAL9,TAC1 |
| NC_032093.1 | 760000 | 770000 | 4 | 0 | 4 | 0% | 1.6 | QCR2,RPO26,CAALFM_C503370CA,ARP1,FUR1,CAALFM_C503400CA,CAALFM_C503410CA,tE(UUC)5 |
| NC_032094.1 | 110000 | 120000 | 4 | 0 | 4 | 0% | 5.7 | YHM2,FCA1,CAALFM_C600630WA,CAALFM_C600640CA,RPS13,CAALFM_C600660CA,CDC14,CAALFM_C600680CA,CAALFM_C600690WA |

## Per-contig summary

| contig | recurrent windows | median LOH rate | fixed LOH (>=90%) |
|---|---:|---:|---:|
| NC_032089.1 | 319 | 0.0% | 0 |
| NC_032090.1 | 224 | 0.0% | 0 |
| NC_032091.1 | 180 | 0.0% | 5 |
| NC_032092.1 | 161 | 0.0% | 0 |
| NC_032093.1 | 120 | 0.0% | 2 |
| NC_032094.1 | 104 | 0.0% | 0 |
| NC_032095.1 | 95 | 25.0% | 2 |
| NC_032096.1 | 229 | 0.0% | 12 |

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

# LOH-prone atlas pilot — kernel C2

Generated 2026-12-16 11:25 UTC.

## Scope

- 20 expansion runs from the frozen expansion partition
  C2 (seed 20261216, recorded 2026-12-15 before execution).
- 12 completed, 11 usable at >= 90% genome coverage.
- Excluded for coverage: ERR12798575 (78.3%)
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
- Windows at >= 90% LOH: 138
- Polymorphic LOH windows (>=2 LOH, >=2 heterozygous observations): 127
- Recurrent windows overlapping panel genes: 21

## Top recurrent windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032090.1 | 270000 | 280000 | 11 | 11 | 0 | 100% | 0.0 | CAALFM_C201490CA,CAALFM_C201500WA,CAALFM_C201510CA,PPE1,CAALFM_C201530CA,CAALFM_C201540WA,SMP2 |
| NC_032093.1 | 790000 | 800000 | 11 | 11 | 0 | 100% | 0.0 | CAALFM_C503520WA,CAALFM_C503530CA,RPS25B,CAALFM_C503550WA,CAALFM_C503560WA,CAALFM_C503570WA,CAC2 |
| NC_032095.1 | 860000 | 870000 | 11 | 11 | 0 | 100% | 0.0 | OGG1,RPP1B,MAM33,CLB4,tL(UAA)5,UME1,CAALFM_C703970CA,CAALFM_C703980WA,CAALFM_C703990CA |
| NC_032095.1 | 920000 | 930000 | 11 | 11 | 0 | 100% | 0.0 | CAALFM_C704240CA,TPO2 |
| NC_032095.1 | 930000 | 940000 | 11 | 11 | 0 | 100% | 0.0 | TPO2,CAALFM_C704260WA,UFE1,CAALFM_C704280CA,CAALFM_C704290WA,SPT6,CAALFM_C704310CA |
| NC_032096.1 | 20000 | 30000 | 11 | 11 | 0 | 100% | 0.0 | BNR1,MIS12,CAALFM_CR00090CA,EPL1,CAALFM_CR00110WA |
| NC_032096.1 | 150000 | 160000 | 11 | 11 | 0 | 100% | 0.0 | ARG1,CAALFM_CR00630WA,ACC1 |
| NC_032096.1 | 240000 | 250000 | 11 | 11 | 0 | 100% | 0.0 | CAALFM_CR01070WA,CAALFM_CR01080WA,CAALFM_CR01090WA |
| NC_032096.1 | 1900000 | 1910000 | 11 | 11 | 0 | 100% | 0.0 | NIT2,PDK2,PEX13,CAALFM_CR08880CA,ASR2,CAALFM_CR08900CA |
| NC_032096.1 | 1940000 | 1950000 | 11 | 11 | 0 | 100% | 0.0 | CAALFM_CR09090CA,CAALFM_CR09100CA,CAALFM_CR09110CA,TUB1,CAALFM_CR09140CA |
| NC_032096.1 | 1950000 | 1960000 | 11 | 11 | 0 | 100% | 0.0 | CAALFM_CR09150WA,ERG13,SSU1,CDG1,CAALFM_CR09190CA,UGA33 |
| NC_032096.1 | 1970000 | 1980000 | 11 | 11 | 0 | 100% | 0.0 | CBP1,THI13,SCO1,CAALFM_CR09310WA,PHO88,CAALFM_CR09330CA |
| NC_032096.1 | 2070000 | 2080000 | 11 | 11 | 0 | 100% | 0.0 | CAALFM_CR09740WA,CAALFM_CR09750CA,MED21,PMT5,IFA14 |
| NC_032096.1 | 2080000 | 2090000 | 11 | 11 | 0 | 100% | 0.0 | - |
| NC_032096.1 | 2090000 | 2100000 | 11 | 11 | 0 | 100% | 0.0 | ALO1,CAALFM_CR09800CA,CAALFM_CR09810WA,CAALFM_CR09830WA,CAALFM_CR09840CA |

## Polymorphic LOH candidates

These are windows seen both as LOH and as heterozygous in different
isolates: the cleanest candidates for an association analysis.

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032091.1 | 100000 | 110000 | 11 | 6 | 5 | 55% | 0.7 | CAALFM_C300630WA,CAALFM_C300640WA,NGT1,CAALFM_C300660WA |
| NC_032091.1 | 1390000 | 1400000 | 11 | 5 | 6 | 45% | 0.1 | CAALFM_C306110CA,GDA1,CAALFM_C306140WA,CAALFM_C306150WA |
| NC_032091.1 | 1610000 | 1620000 | 11 | 5 | 6 | 45% | 0.6 | SSN6,CAALFM_C307030CA,YSA1,CAALFM_C307050WA,FESUR1,CAALFM_C307070CA |
| NC_032091.1 | 1630000 | 1640000 | 11 | 5 | 6 | 45% | 0.7 | CAALFM_C307110WA,CAALFM_C307120WA,CAALFM_C307130WA,CAALFM_C307140CA,RPS12,PGA32,CAALFM_C307170CA |
| NC_032095.1 | 140000 | 150000 | 11 | 5 | 6 | 45% | 0.5 | RIM15,ACB1,CAALFM_C700760CA,CAALFM_C700770WA,CAALFM_C700780WA |
| NC_032096.1 | 1960000 | 1970000 | 11 | 6 | 5 | 55% | 0.2 | UGA33,SUC1,LIP7,CAALFM_CR09230CA,CAALFM_CR09240CA,CBP1 |
| NC_032096.1 | 2010000 | 2020000 | 11 | 5 | 6 | 45% | 0.1 | CAALFM_CR09460CA,AXL1 |
| NC_032096.1 | 2050000 | 2060000 | 11 | 5 | 6 | 45% | 0.1 | WAL1,CAALFM_CR09660WA,CAALFM_CR09670CA,RTA4,PLB3 |
| NC_032090.1 | 2190000 | 2200000 | 11 | 7 | 4 | 64% | 0.6 | RPS4A,CAALFM_C210630WA,MTR2,CAALFM_C210650WA,ASH1,CAALFM_C210670WA,CAALFM_C210680WA,TPS3 |
| NC_032090.1 | 2200000 | 2210000 | 11 | 7 | 4 | 64% | 0.6 | TPS3,CAALFM_C210700CA,TIF11,CAALFM_C210720CA,CAALFM_C210730WA,CAALFM_C210740CA,AKL1 |
| NC_032090.1 | 2220000 | 2230000 | 11 | 7 | 4 | 64% | 0.1 | CAALFM_C210820CA,CAALFM_C210830WA,RDH54,CAALFM_C210850CA,CAALFM_C210860CA,CAALFM_C210870WA |
| NC_032091.1 | 40000 | 50000 | 11 | 7 | 4 | 64% | 0.4 | RPT2,CAALFM_C300300WA,CAALFM_C300310CA,RHR2,UTP8,CAALFM_C300340WA,TPT1 |
| NC_032091.1 | 940000 | 950000 | 11 | 7 | 4 | 64% | 0.6 | RAX1,RPL19A,CAALFM_C304510WA,ADE2,TEC1 |
| NC_032091.1 | 1200000 | 1210000 | 11 | 4 | 7 | 36% | 0.7 | CAALFM_C305410WA,CAALFM_C305420WA,CAALFM_C305430WA,CAALFM_C305440CA |
| NC_032091.1 | 1270000 | 1280000 | 11 | 4 | 7 | 36% | 0.8 | CAALFM_C305680WA,CHS4,RCT1,KIP3 |

## Panel-gene windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032091.1 | 1040000 | 1050000 | 11 | 10 | 1 | 91% | 0.8 | SFP1,CAALFM_C304870WA,PIN3,CDR2 |
| NC_032091.1 | 1050000 | 1060000 | 11 | 10 | 1 | 91% | 0.8 | CDR2,NOP14,NCE102,CAALFM_C304920CA |
| NC_032091.1 | 1330000 | 1340000 | 11 | 10 | 1 | 91% | 1.0 | MRR1,CTA4,CAALFM_C305940CA,CAALFM_C305950WA |
| NC_032091.1 | 1320000 | 1330000 | 11 | 8 | 3 | 73% | 0.3 | CAALFM_C305880CA,TRM12,CAALFM_C305900WA,ZCF35,MRR1 |
| NC_032091.1 | 1150000 | 1160000 | 11 | 2 | 9 | 18% | 0.7 | CDR1,SAP3,RPL8B,CAALFM_C305250CA,HGT5 |
| NC_032091.1 | 850000 | 860000 | 11 | 1 | 10 | 9% | 5.2 | CDR11,CAALFM_C304080WA,SBP1,CAALFM_C304100WA,MBP1 |
| NC_032089.1 | 500000 | 510000 | 10 | 0 | 10 | 0% | 5.5 | CAALFM_C102390WA,MNN11,CAALFM_C102410CA,GSC1 |
| NC_032089.1 | 510000 | 520000 | 11 | 0 | 11 | 0% | 11.2 | GSC1,CAALFM_C102430CA,CAALFM_C102440CA |
| NC_032089.1 | 990000 | 1000000 | 11 | 0 | 11 | 0% | 5.2 | SYG1,ERG3,CAALFM_C104780CA,CAALFM_C104790WA,CAALFM_C104800CA |
| NC_032089.1 | 1850000 | 1860000 | 11 | 0 | 11 | 0% | 5.3 | SAM4,GCR3,CAF16,CAALFM_C108440CA,CDC42,UPC2 |
| NC_032089.1 | 1860000 | 1870000 | 11 | 0 | 11 | 0% | 6.2 | UPC2,CAALFM_C108470WA,APS3,CAALFM_C108490WA,ENO1,EAF6,CAALFM_C108520CA,CAALFM_C108530WA,CAALFM_C108540CA |
| NC_032090.1 | 1310000 | 1320000 | 11 | 0 | 11 | 0% | 1.0 | CAALFM_C206430CA,CAALFM_C206440CA,RTA3,RTA2,CAALFM_C206480WA,CAALFM_C206490WA |
| NC_032091.1 | 700000 | 710000 | 11 | 0 | 11 | 0% | 10.7 | CAALFM_C303330CA,CAALFM_C303340CA,tE(UUC)1,FCY2,CAALFM_C303370CA |
| NC_032091.1 | 840000 | 850000 | 11 | 0 | 11 | 0% | 6.7 | PEX8,CAALFM_C304040WA,tA(AGC)2,HEM13,CDR11 |
| NC_032091.1 | 1140000 | 1150000 | 11 | 0 | 11 | 0% | 1.1 | DYN1,CDR1 |
| NC_032092.1 | 310000 | 320000 | 11 | 0 | 11 | 0% | 6.5 | NIP1,CAALFM_C401500WA,CAALFM_C401510WA,RPL20B,ERG251 |
| NC_032093.1 | 140000 | 150000 | 11 | 0 | 11 | 0% | 7.7 | CAALFM_C500610CA,CAALFM_C500620WA,EXO1,SAM51,THR1,ERG11 |
| NC_032093.1 | 410000 | 420000 | 11 | 0 | 11 | 0% | 24.4 | STI1,HAL9,TAC1 |
| NC_032093.1 | 760000 | 770000 | 11 | 0 | 11 | 0% | 1.9 | QCR2,RPO26,CAALFM_C503370CA,ARP1,FUR1,CAALFM_C503400CA,CAALFM_C503410CA,tE(UUC)5 |
| NC_032094.1 | 110000 | 120000 | 11 | 0 | 11 | 0% | 7.5 | YHM2,FCA1,CAALFM_C600630WA,CAALFM_C600640CA,RPS13,CAALFM_C600660CA,CDC14,CAALFM_C600680CA,CAALFM_C600690WA |

## Per-contig summary

| contig | recurrent windows | median LOH rate | fixed LOH (>=90%) |
|---|---:|---:|---:|
| NC_032089.1 | 319 | 0.0% | 5 |
| NC_032090.1 | 224 | 0.0% | 4 |
| NC_032091.1 | 180 | 13.6% | 51 |
| NC_032092.1 | 161 | 0.0% | 1 |
| NC_032093.1 | 120 | 0.0% | 5 |
| NC_032094.1 | 104 | 0.0% | 0 |
| NC_032095.1 | 95 | 9.1% | 23 |
| NC_032096.1 | 229 | 0.0% | 49 |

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

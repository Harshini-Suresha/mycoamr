# LOH-prone atlas pilot — kernel A-5kb-2

Generated 2026-12-22 20:31 UTC.

## Scope

- 22 runs, one per study, frozen from ENA on 2026-12-12.
- 22 completed, 22 usable at >= 90% genome coverage.
- Excluded for coverage: none
- Runs are disjoint between kernel A and kernel B; merge both window tables
  for the 90-run pilot.
- Reads capped at 3,000,000 pairs per run, sampled uniformly across
  the file with a shared Park-Miller stream for both mates.
- Windows: 5,000 bp; a window is assessable when >= 80% of
  its bases reach 10x. A window is LOH when assessable and it has zero
  heterozygous calls passing QUAL >= 30, DP >= 10.
- A window enters the recurrent table when observed in >= 3 usable runs.

## Headline numbers

- Windows with data: 2,859
- Recurrent windows: 2,859
- Median LOH rate among recurrent windows: 13.6%
- Windows at >= 90% LOH: 14
- Polymorphic LOH windows (>=2 LOH, >=2 heterozygous observations): 1,879
- Recurrent windows overlapping panel genes: 22

## Top recurrent windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032096.1 | 1960000 | 1965000 | 22 | 22 | 0 | 100% | 0.0 | UGA33,SUC1,LIP7,CAALFM_CR09230CA |
| NC_032096.1 | 1905000 | 1910000 | 22 | 21 | 1 | 95% | 0.0 | PEX13,CAALFM_CR08880CA,ASR2,CAALFM_CR08900CA |
| NC_032096.1 | 1985000 | 1990000 | 22 | 21 | 1 | 95% | 0.0 | ELF1,PRE8 |
| NC_032096.1 | 2080000 | 2085000 | 22 | 21 | 1 | 95% | 0.0 | - |
| NC_032096.1 | 2190000 | 2195000 | 22 | 21 | 1 | 95% | 0.0 | AHA1,CAALFM_CR10280WA,CAALFM_CR10290CA |
| NC_032096.1 | 2225000 | 2230000 | 22 | 21 | 1 | 95% | 0.0 | CAALFM_CR10440WA,SPT3,CAALFM_CR10460WA,CAALFM_CR10470CA,PGA1 |
| NC_032096.1 | 2230000 | 2235000 | 22 | 21 | 1 | 95% | 0.0 | EIF4E,CAALFM_CR10500CA,CAALFM_CR10510WA |
| NC_032096.1 | 2260000 | 2265000 | 22 | 21 | 1 | 95% | 0.0 | RPO21 |
| NC_032096.1 | 1920000 | 1925000 | 22 | 20 | 2 | 91% | 0.0 | CAALFM_CR08980CA,CAALFM_CR08990CA,CAALFM_CR09010CA |
| NC_032096.1 | 2085000 | 2090000 | 22 | 20 | 2 | 91% | 0.0 | - |
| NC_032096.1 | 2090000 | 2095000 | 22 | 20 | 2 | 91% | 0.0 | ALO1,CAALFM_CR09800CA |
| NC_032096.1 | 2115000 | 2120000 | 22 | 20 | 2 | 91% | 0.0 | DPB2,GNP3 |
| NC_032096.1 | 2215000 | 2220000 | 22 | 20 | 2 | 91% | 0.0 | CAALFM_CR10380CA,CAALFM_CR10390WA,CAALFM_CR10400WA,CAALFM_CR10410CA,CAALFM_CR10420WA |
| NC_032096.1 | 2275000 | 2280000 | 22 | 20 | 2 | 91% | 0.0 | CAALFM_CR10770WA,IAH1,MAL2,CAALFM_CR10800CA |
| NC_032096.1 | 1975000 | 1980000 | 22 | 19 | 3 | 86% | 0.0 | CAALFM_CR09310WA,PHO88,CAALFM_CR09330CA |

## Polymorphic LOH candidates

These are windows seen both as LOH and as heterozygous in different
isolates: the cleanest candidates for an association analysis.

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032089.1 | 180000 | 185000 | 22 | 11 | 11 | 50% | 3.0 | CAALFM_C100910WA,CAALFM_C100920WA |
| NC_032089.1 | 195000 | 200000 | 22 | 11 | 11 | 50% | 2.5 | SET1,CAALFM_C100970WA,CAALFM_C100980WA,NMA111 |
| NC_032089.1 | 2605000 | 2610000 | 22 | 11 | 11 | 50% | 4.8 | CAALFM_C111900CA,CAALFM_C111910WA,CAALFM_C111920WA |
| NC_032089.1 | 3120000 | 3125000 | 22 | 11 | 11 | 50% | 1.7 | PAM16,CAALFM_C114160WA,CAALFM_C114170WA |
| NC_032091.1 | 1335000 | 1340000 | 22 | 11 | 11 | 50% | 3.8 | CTA4,CAALFM_C305940CA,CAALFM_C305950WA |
| NC_032091.1 | 1415000 | 1420000 | 22 | 11 | 11 | 50% | 0.8 | MMS21,MUB1,OAC1 |
| NC_032091.1 | 1425000 | 1430000 | 22 | 11 | 11 | 50% | 0.9 | ERV25,CAALFM_C306260CA,CAALFM_C306270CA,CAALFM_C306280WA |
| NC_032091.1 | 1480000 | 1485000 | 22 | 11 | 11 | 50% | 1.2 | CAALFM_C306490WA,UBA1 |
| NC_032091.1 | 1550000 | 1555000 | 22 | 11 | 11 | 50% | 1.8 | TRY6,CAALFM_C306800CA,CAALFM_C306810WA,CAALFM_C306820CA |
| NC_032091.1 | 1685000 | 1690000 | 22 | 11 | 11 | 50% | 0.8 | MDS3,CAALFM_C307330WA,GCY1 |
| NC_032091.1 | 1720000 | 1725000 | 22 | 11 | 11 | 50% | 1.0 | CAALFM_C307550CA |
| NC_032091.1 | 1765000 | 1770000 | 22 | 11 | 11 | 50% | 0.6 | CAALFM_C307740WA,UTP9,CAALFM_C307760CA,CAALFM_C307770CA,NUP159 |
| NC_032093.1 | 60000 | 65000 | 22 | 11 | 11 | 50% | 1.9 | CAALFM_C500330CA,CAALFM_C500340WA,CAALFM_C500350CA |
| NC_032093.1 | 1165000 | 1170000 | 22 | 11 | 11 | 50% | 2.0 | RPN5,PGA4,APM1,ILV3 |
| NC_032095.1 | 860000 | 865000 | 22 | 11 | 11 | 50% | 2.6 | OGG1,RPP1B,MAM33,CLB4 |

## Panel-gene windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032094.1 | 110000 | 115000 | 22 | 8 | 14 | 36% | 4.3 | YHM2,FCA1,CAALFM_C600630WA,CAALFM_C600640CA,RPS13 |
| NC_032094.1 | 665000 | 670000 | 22 | 8 | 14 | 36% | 8.7 | BMT6,MDR1,CAALFM_C603180CA |
| NC_032091.1 | 1330000 | 1335000 | 22 | 7 | 15 | 32% | 5.0 | MRR1,CTA4 |
| NC_032093.1 | 145000 | 150000 | 21 | 6 | 15 | 29% | 4.6 | SAM51,THR1,ERG11 |
| NC_032091.1 | 1045000 | 1050000 | 22 | 6 | 16 | 27% | 6.9 | CAALFM_C304870WA,PIN3,CDR2 |
| NC_032091.1 | 1050000 | 1055000 | 22 | 5 | 17 | 23% | 7.3 | CDR2,NOP14 |
| NC_032089.1 | 1860000 | 1865000 | 22 | 4 | 18 | 18% | 5.1 | UPC2,CAALFM_C108470WA,APS3,CAALFM_C108490WA,ENO1 |
| NC_032091.1 | 850000 | 855000 | 22 | 4 | 18 | 18% | 6.2 | CDR11,CAALFM_C304080WA |
| NC_032091.1 | 1150000 | 1155000 | 22 | 4 | 18 | 18% | 5.2 | CDR1,SAP3,RPL8B,CAALFM_C305250CA |
| NC_032091.1 | 1325000 | 1330000 | 22 | 4 | 18 | 18% | 3.7 | ZCF35,MRR1 |
| NC_032093.1 | 765000 | 770000 | 22 | 4 | 18 | 18% | 5.0 | ARP1,FUR1,CAALFM_C503400CA,CAALFM_C503410CA,tE(UUC)5 |
| NC_032089.1 | 510000 | 515000 | 22 | 3 | 19 | 14% | 6.8 | GSC1 |
| NC_032089.1 | 990000 | 995000 | 22 | 3 | 19 | 14% | 5.7 | SYG1,ERG3,CAALFM_C104780CA |
| NC_032089.1 | 1855000 | 1860000 | 22 | 3 | 19 | 14% | 3.7 | CAF16,CAALFM_C108440CA,CDC42,UPC2 |
| NC_032090.1 | 1315000 | 1320000 | 22 | 3 | 19 | 14% | 4.8 | RTA3,RTA2,CAALFM_C206480WA,CAALFM_C206490WA |
| NC_032089.1 | 505000 | 510000 | 22 | 2 | 20 | 9% | 3.3 | CAALFM_C102410CA,GSC1 |
| NC_032091.1 | 700000 | 705000 | 22 | 2 | 20 | 9% | 6.8 | CAALFM_C303330CA,CAALFM_C303340CA,tE(UUC)1,FCY2 |
| NC_032091.1 | 845000 | 850000 | 22 | 2 | 20 | 9% | 6.2 | CAALFM_C304040WA,tA(AGC)2,HEM13,CDR11 |
| NC_032092.1 | 315000 | 320000 | 22 | 2 | 20 | 9% | 4.6 | CAALFM_C401510WA,RPL20B,ERG251 |
| NC_032093.1 | 415000 | 420000 | 22 | 2 | 20 | 9% | 11.0 | TAC1 |

## Per-contig summary

| contig | recurrent windows | median LOH rate | fixed LOH (>=90%) |
|---|---:|---:|---:|
| NC_032089.1 | 638 | 9.1% | 0 |
| NC_032090.1 | 446 | 9.1% | 0 |
| NC_032091.1 | 360 | 18.2% | 0 |
| NC_032092.1 | 321 | 9.1% | 0 |
| NC_032093.1 | 239 | 13.6% | 0 |
| NC_032094.1 | 207 | 18.2% | 0 |
| NC_032095.1 | 190 | 18.2% | 0 |
| NC_032096.1 | 458 | 13.6% | 14 |

## Method

1. Download each run from ENA over HTTPS, verifying the gzip stream.
2. Uniformly subsample to 3,000,000 pairs.
3. Align with bwa mem to SC5314 (GCF_000182965.3); sort and index.
4. Call with bcftools mpileup/call; retain QUAL >= 30, DP >= 10.
5. Count covered bases and heterozygous/homozygous-alt sites per 5,000 bp window.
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

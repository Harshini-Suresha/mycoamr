# LOH-prone atlas pilot — kernel A-5kb-1

Generated 2026-12-22 04:10 UTC.

## Scope

- 23 runs, one per study, frozen from ENA on 2026-12-12.
- 7 completed, 6 usable at >= 90% genome coverage.
- Excluded for coverage: ERR263535 (67.5%)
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
- Recurrent windows: 2,853
- Median LOH rate among recurrent windows: 0.0%
- Windows at >= 90% LOH: 12
- Polymorphic LOH windows (>=2 LOH, >=2 heterozygous observations): 536
- Recurrent windows overlapping panel genes: 22

## Top recurrent windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032096.1 | 1910000 | 1915000 | 6 | 6 | 0 | 100% | 0.0 | RPN7,CAALFM_CR08920WA,CAALFM_CR08930CA,CAALFM_CR08940WA |
| NC_032096.1 | 1960000 | 1965000 | 6 | 6 | 0 | 100% | 0.0 | UGA33,SUC1,LIP7,CAALFM_CR09230CA |
| NC_032096.1 | 2085000 | 2090000 | 6 | 6 | 0 | 100% | 0.0 | - |
| NC_032096.1 | 2095000 | 2100000 | 6 | 6 | 0 | 100% | 0.0 | CAALFM_CR09800CA,CAALFM_CR09810WA,CAALFM_CR09830WA,CAALFM_CR09840CA |
| NC_032096.1 | 2100000 | 2105000 | 6 | 6 | 0 | 100% | 0.0 | FGR46,YTA6 |
| NC_032096.1 | 2130000 | 2135000 | 6 | 6 | 0 | 100% | 0.0 | UGA3,UBC4 |
| NC_032096.1 | 2140000 | 2145000 | 6 | 6 | 0 | 100% | 0.0 | CAALFM_CR09990WA,CAALFM_CR10000CA,MSS51 |
| NC_032096.1 | 2220000 | 2225000 | 6 | 6 | 0 | 100% | 0.0 | CAALFM_CR10420WA,CAALFM_CR10430CA,CAALFM_CR10440WA |
| NC_032096.1 | 2230000 | 2235000 | 6 | 6 | 0 | 100% | 0.0 | EIF4E,CAALFM_CR10500CA,CAALFM_CR10510WA |
| NC_032096.1 | 2240000 | 2245000 | 6 | 6 | 0 | 100% | 0.0 | DRS1,YHB4 |
| NC_032096.1 | 2250000 | 2255000 | 6 | 6 | 0 | 100% | 0.0 | CAALFM_CR10600CA,CAALFM_CR10610CA,CAALFM_CR10620CA,CAALFM_CR10630WA,CAALFM_CR10640WA |
| NC_032096.1 | 2275000 | 2280000 | 6 | 6 | 0 | 100% | 0.0 | CAALFM_CR10770WA,IAH1,MAL2,CAALFM_CR10800CA |
| NC_032095.1 | 935000 | 940000 | 6 | 5 | 1 | 83% | 1.1 | SPT6,CAALFM_C704310CA |
| NC_032096.1 | 1900000 | 1905000 | 6 | 5 | 1 | 83% | 0.0 | NIT2,PDK2,PEX13 |
| NC_032096.1 | 1905000 | 1910000 | 6 | 5 | 1 | 83% | 0.0 | PEX13,CAALFM_CR08880CA,ASR2,CAALFM_CR08900CA |

## Polymorphic LOH candidates

These are windows seen both as LOH and as heterozygous in different
isolates: the cleanest candidates for an association analysis.

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032089.1 | 60000 | 65000 | 6 | 3 | 3 | 50% | 1.2 | ENA2,SVF1,CAALFM_C100410CA |
| NC_032089.1 | 80000 | 85000 | 6 | 3 | 3 | 50% | 2.4 | CAALFM_C100510WA,CAALFM_C100520WA,CAALFM_C100530CA |
| NC_032089.1 | 180000 | 185000 | 6 | 3 | 3 | 50% | 4.4 | CAALFM_C100910WA,CAALFM_C100920WA |
| NC_032089.1 | 525000 | 530000 | 6 | 3 | 3 | 50% | 5.3 | CAALFM_C102490CA,CAALFM_C102500WA,CAALFM_C102510WA |
| NC_032089.1 | 2140000 | 2145000 | 6 | 3 | 3 | 50% | 2.3 | CAALFM_C109750WA,SHY1,CAALFM_C109770WA,CAALFM_C109780CA |
| NC_032089.1 | 2605000 | 2610000 | 6 | 3 | 3 | 50% | 5.4 | CAALFM_C111900CA,CAALFM_C111910WA,CAALFM_C111920WA |
| NC_032089.1 | 2615000 | 2620000 | 6 | 3 | 3 | 50% | 6.7 | CAALFM_C111940CA,CAALFM_C111950WA,CAALFM_C111960CA,CAALFM_C111970CA |
| NC_032089.1 | 3130000 | 3135000 | 6 | 3 | 3 | 50% | 2.2 | IML2,FTR2 |
| NC_032089.1 | 3140000 | 3145000 | 6 | 3 | 3 | 50% | 2.0 | CAALFM_C114240WA,CAALFM_C114250CA,TIF35 |
| NC_032089.1 | 3145000 | 3150000 | 6 | 3 | 3 | 50% | 3.6 | CAALFM_C114270WA,NPL3,MDG1 |
| NC_032089.1 | 3160000 | 3165000 | 6 | 3 | 3 | 50% | 3.9 | RIM101,CAALFM_C114350WA,WSC4 |
| NC_032089.1 | 3165000 | 3170000 | 6 | 3 | 3 | 50% | 1.6 | CAALFM_C114380CA,RPC10,MLH3,CAALFM_C114410WA,DDI1 |
| NC_032090.1 | 295000 | 300000 | 6 | 3 | 3 | 50% | 1.6 | SLA1,CAALFM_C201650WA,CAALFM_C201660CA,STT3 |
| NC_032090.1 | 1255000 | 1260000 | 6 | 3 | 3 | 50% | 1.5 | CAALFM_C206160WA,ECM17 |
| NC_032091.1 | 20000 | 25000 | 6 | 3 | 3 | 50% | 2.7 | CAALFM_C300130CA,CAALFM_C300140WA,CAALFM_C300150WA,CAALFM_C300160CA,CAALFM_C300170CA,DAL1,CAALFM_C300190WA |

## Panel-gene windows

| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| NC_032091.1 | 1050000 | 1055000 | 6 | 3 | 3 | 50% | 5.1 | CDR2,NOP14 |
| NC_032091.1 | 1325000 | 1330000 | 6 | 3 | 3 | 50% | 2.9 | ZCF35,MRR1 |
| NC_032091.1 | 1045000 | 1050000 | 6 | 2 | 4 | 33% | 4.6 | CAALFM_C304870WA,PIN3,CDR2 |
| NC_032091.1 | 1150000 | 1155000 | 6 | 2 | 4 | 33% | 3.0 | CDR1,SAP3,RPL8B,CAALFM_C305250CA |
| NC_032091.1 | 1330000 | 1335000 | 6 | 2 | 4 | 33% | 5.9 | MRR1,CTA4 |
| NC_032094.1 | 110000 | 115000 | 6 | 2 | 4 | 33% | 3.4 | YHM2,FCA1,CAALFM_C600630WA,CAALFM_C600640CA,RPS13 |
| NC_032094.1 | 665000 | 670000 | 6 | 2 | 4 | 33% | 10.8 | BMT6,MDR1,CAALFM_C603180CA |
| NC_032092.1 | 315000 | 320000 | 5 | 1 | 4 | 20% | 4.4 | CAALFM_C401510WA,RPL20B,ERG251 |
| NC_032093.1 | 145000 | 150000 | 5 | 1 | 4 | 20% | 7.1 | SAM51,THR1,ERG11 |
| NC_032089.1 | 505000 | 510000 | 6 | 1 | 5 | 17% | 2.5 | CAALFM_C102410CA,GSC1 |
| NC_032089.1 | 510000 | 515000 | 6 | 1 | 5 | 17% | 5.5 | GSC1 |
| NC_032089.1 | 990000 | 995000 | 6 | 1 | 5 | 17% | 6.2 | SYG1,ERG3,CAALFM_C104780CA |
| NC_032091.1 | 705000 | 710000 | 6 | 1 | 5 | 17% | 7.5 | FCY2,CAALFM_C303370CA |
| NC_032091.1 | 850000 | 855000 | 6 | 1 | 5 | 17% | 5.9 | CDR11,CAALFM_C304080WA |
| NC_032093.1 | 415000 | 420000 | 6 | 1 | 5 | 17% | 11.6 | TAC1 |
| NC_032089.1 | 1855000 | 1860000 | 6 | 0 | 6 | 0% | 4.8 | CAF16,CAALFM_C108440CA,CDC42,UPC2 |
| NC_032089.1 | 1860000 | 1865000 | 6 | 0 | 6 | 0% | 6.2 | UPC2,CAALFM_C108470WA,APS3,CAALFM_C108490WA,ENO1 |
| NC_032090.1 | 1315000 | 1320000 | 6 | 0 | 6 | 0% | 5.2 | RTA3,RTA2,CAALFM_C206480WA,CAALFM_C206490WA |
| NC_032091.1 | 700000 | 705000 | 6 | 0 | 6 | 0% | 8.0 | CAALFM_C303330CA,CAALFM_C303340CA,tE(UUC)1,FCY2 |
| NC_032091.1 | 845000 | 850000 | 6 | 0 | 6 | 0% | 6.5 | CAALFM_C304040WA,tA(AGC)2,HEM13,CDR11 |

## Per-contig summary

| contig | recurrent windows | median LOH rate | fixed LOH (>=90%) |
|---|---:|---:|---:|
| NC_032089.1 | 638 | 0.0% | 0 |
| NC_032090.1 | 446 | 0.0% | 0 |
| NC_032091.1 | 360 | 16.7% | 0 |
| NC_032092.1 | 319 | 0.0% | 0 |
| NC_032093.1 | 238 | 0.0% | 0 |
| NC_032094.1 | 206 | 16.7% | 0 |
| NC_032095.1 | 188 | 16.7% | 0 |
| NC_032096.1 | 458 | 0.0% | 12 |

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

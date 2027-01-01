# New-cohort sweep for the MIC null — 2027-01-01

*Availability screen only, extended from `new_cohort_screen.md`
(2026-12-26). No association was computed in any cohort below except the
Fan alt-dosage reparameterisation in `fan_erg11_alt_dosage_protocol.md`,
which is registered there as exploratory. Floor unchanged throughout:
per-stratum claims require ≥8 buffered + ≥8 unbuffered at CN=2.*

## Method

ENA portal enumeration of WGS runs by species (`Candida albicans`:
3,781 runs / 189 studies; `Candida tropicalis`: 1,724 runs / 57 studies),
ranked by study size with already-used projects excluded; EuropePMC
searches for serial-isolate and experimental-evolution cohorts with
per-isolate MICs, 2026-12-26 to 2027-01-01. Candidate papers' full texts
and supplements were read where open access allowed.

## Local loose ends closed first

- **Fan 2023 (tropicalis) Supplementary Data 2 is the whole 629-isolate
  collection**: 119 *ERG11* key-substitution carriers (all with MICs) +
  510 WT. v1.38 already used every carrier. No hidden carriers.
- **Gong/CHIF-NET 370 → v1.24's 48** is the published-functional-support
  subset (12 substitutions), fixed by criterion, not by MIC. The other
  322 isolates carry no functional *ERG11* substitution to stratify on.

## Candidates checked and why each fails

| candidate | what's there | why it cannot settle the MIC null |
|---|---|---|
| Scott 2026 serial bloodstream (101) | Table S1 FLC MIC50 per isolate; Table S4 CN | MIC50 = 0.5 µg/mL for 97/101, 1 for one; all susceptible. Zero phenotype variance |
| mgen 2026 serial bloodstream LOH paper (10.1099/mgen.0.001659) | 101 bloodstream isolates, 55 patients, serials from 19 — the same Minnesota collection (MEC study codes overlap Scott Table S1 and Cap1 S2 Data) | Same flat-MIC cohort as Scott |
| Cap1 bloodstream (PLOS Biol 2026, PRJNA1068683) | CAP1 variants + AFs for 300 genomes (S2 Data); MICs measured only for nonsense mutants | Nonsense clinical isolates are MEC218/MEC219/MEC079 — Scott isolates at MIC50 0.5. Missense carriers (the strata with counts, e.g. Ala390Thr hom34/het8) have no MICs |
| MBE 2023 in-vitro evolution (PRJNA741683) | 96 lineages phenotyped (MIC50/SMG), 48 sequenced, SNV/LOH tables in main text | Population sequencing: evolved SNV AFs are mostly 0.06–0.3 (subclonal), no recurrent fixed substitution, no het/hom isolate strata |
| KSR1 stepwise evolution (PRJNA1071177, PLOS Pathog 2024) | Single lineage AMS4058, passages + single colonies, MIC50 per passage/colony (S1 Table) | Mechanism is KSR1 LOH/CNV in one lineage (n per state ≈ 1–5), not a panel resistance substitution; supports mechanism, cannot test the registered prediction |
| Nat Microbiol 2024 single-cell CNV (PRJNA973218) | Engineered BFP/GFP reporter strains, CNV dynamics | MICs for ~8 engineered derivatives (0.5→1 µg/mL); not a clinical or evolution cohort |
| Oral mother–infant dyads (PRJNA926612) | 126 isolates, 4 species, MICs measured | Mostly susceptible WT; dyads are related pairs; no *ERG11* zygosity data; albicans subset small |
| Lancet Microbe 2026 tropicalis, east China (PRJNA1221074) | 1,184 isolates, 356 azole-resistant, 297 public WGS runs, phenotypic assays | Supplement (per-isolate MICs) is paywalled — not accessed 2027-01-01 (403). DST849 clonal expansion (92/98 MDR) also threatens independence. **Revisit if supplement is obtained** |
| Mycopathologia 2026 tropicalis (10.1007/s11046-026-01128-8) | 152 isolates, AFST on all, 66 FLC-non-susceptible (59 Y132F+S154F), ERG11 point mutations functionally validated | No WGS deposit found (targeted ERG11/FKS1/MLST sequencing); supplement inaccessible (403). Sanger-only zygosity would break the read-posterior instrument |
| PRJNA1452242 (CHIF-NET 2022–23, 604 tropicalis) | — | Still **0 runs** in ENA and SRA on 2027-01-01 recheck. Remains the trigger cohort |

## What was done instead with existing data

`fan_erg11_alt_dosage` (protocol in `fan_erg11_alt_dosage_protocol.md`):
alt-copy and WT-copy dosage at *ERG11* Y132F across all 110 Fan carriers
with Y132F read depths. Alt dosage +0.35/copy [0.20, 0.52] holding WT
copies constant; WT dosage +0.57 [−0.17, 1.26] — wrong-signed for
protection and including 0; given total CN, composition is null
(−0.22 [−1.04, 0.59]) while CN itself carries +0.57/copy. In words: the
pooled signal is total *ERG11* copy number (and lineage/aneuploidy,
comparator aneuploidy β=+1.49), not WT-copy protection. The CN=2 stratum
effect (v1.54) does not generalise across CN as a dosage effect. This
decomposition explains the v1.38-null/v1.54-positive coexistence
mechanically; it does not revise either verdict.

## Standing conclusion

No public cohort found in this sweep combines retained heterozygosity at
a resistance locus with per-isolate MIC variance at stratum size. The
two inaccessible supplements (Lancet Microbe tropicalis; Mycopathologia
tropicalis) and the still-embargoed PRJNA1452242 are the named triggers
for re-screening. Until one yields a stratum passing the unchanged
floor, the prospective design in
`carrier_stratified_tobit_pooled_protocol.md` remains the route.

# Scott et al. 2026 replication protocol — per-variant buffering vs tolerance (SMG)

**Status:** written 2026-12-15 before any `mycoamr` run on a Scott-cohort
isolate. No Scott VCF has been annotated at the time of writing (the atlas
contains window tables only, no annotation calls, for one Scott run). Any
deviation will be recorded here with date and reason, following the
convention in `ANALYSIS_PLAN.md`.

## Cohort

- Manifest: `data/scott2026_cohort.tsv` (101 isolates, 55 cases), built by
  `examples/build_scott2026_manifest.py` from Supplementary Table S1 of the
  Scott et al. preprint supplement (PMC12636581 `media-1.xlsx`,
  SHA-256 recorded in every manifest row; published version:
  *Microbial Genomics* 2026, doi:10.1099/mgen.0.001659, BioProject
  PRJNA1068683).
- Serial cases: 20 cases have >1 isolate in the manifest; 17 have numeric
  SMG for at least two isolates.
- Phenotype: mean fluconazole SMG (supra-MIC growth = tolerance). Scott et
  al. report all isolates susceptible by EUCAST MIC, and Table S1 confirms
  MIC50 = 0.5 mg/L for 100/101 isolates (1.0 for isolate 82). **There is no
  MIC variation to explain, so the Ford-cohort MIC endpoint cannot be
  replicated here and will not be attempted.** Tolerance (SMG) is the
  replication phenotype, analysed separately from MIC throughout.
- Isolate 120: highest SMG, carries heterozygous *ERG251* W145* (Scott et
  al., functionally validated by complementation in that study). Its SMG
  value in Table S1 (556) is on a different scale from all other rows;
  rank-based statistics only, and it is excluded from bulk correlations
  (see `examples/scott_bulk_replication.py`). It is retained as a
  labelled truth case (below).

## Calling (fixed before results)

- Per isolate: `examples/make_real_vcf.sh <RUN> <WORK> 7000000` (uniform
  7M-pair cap, as in the Ford cohort, so heterozygosity density is
  comparable across isolates), then `mycoamr annotate --loh --phase
  --coverage <depth>` with default thresholds.
- Coverage gate: genome-wide LOH quantities only for isolates with
  >= 95% of the reference covered, as in `ANALYSIS_PLAN.md`. Locus-level
  calls are retained below the gate and flagged.

## Endpoints (one primary, three secondary, one truth case)

1. **Primary (tolerance replication):** across the 17 serial cases with
   numeric SMG at first and last isolate, Spearman's rho between
   Δ(expected unbuffered count, probabilistic `buffering` sum, labelled
   sensitivity as in `ANALYSIS_PLAN.md` v1.2) and ΔSMG, with bootstrap CI
   and permutation p (same machinery and seed convention as the Ford
   analysis). Reported alongside the pre-registered-style hard-count
   analogue Δunbuffered; neither substitutes for the other.
2. **Secondary:** Δhard unbuffered vs ΔSMG (same cases).
3. **Secondary:** ΔLOH bp (counting scan, coverage-gated isolates only)
   vs ΔSMG.
4. **Secondary:** Δheterozygous-call density per covered Mb vs ΔSMG —
   the per-variant analogue of Scott et al.'s bulk heterozygosity
   analysis, testing whether bulk signal is driven by genome-wide
   density or by locus-specific state.
5. **Truth case (descriptive, single isolate):** isolate 120
   (SRR33436583) must be reported by `mycoamr` as *ERG251* W145\*
   heterozygous, panel-novel (FungAMR has no *ERG251* rows), **not** as a
   resistance match. This tests the panel-novel + zygosity reporting
   path on an independently validated tolerance allele. It is one case;
   no accuracy estimate is drawn from it alone.

Multiplicity: endpoints 2–4 are secondary and Benjamini–Hochberg-adjusted
as a family; endpoint 1 is reported unadjusted, mirroring
`ANALYSIS_PLAN.md`.

## What this replication can and cannot show

- It can test whether buffering/zygosity state tracks a *tolerance*
  phenotype in an independent clinical cohort with serial isolates.
- It cannot test the MIC thesis: MIC does not vary.
- A null primary result with a wide CI will be reported as an
  underpowered replication, with the minimum detectable effect stated,
  not as refutation — the same rule as the Ford analysis.
- *ERG251* tolerance biology is Scott et al.'s finding; this protocol
  replicates the measurement, it does not claim the mechanism.

## Deviations

- None at registration. (Pre-registration here means: fixed before any
  Scott annotation exists. It is not registered on an external registry;
  the SHA-256 recorded by `examples/scott_bulk_replication.py` at run
  time binds this text.)

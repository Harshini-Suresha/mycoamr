# Long-read validation of phase and the trans prior — feasibility plan

**Status: assessed feasible 2026-12-15; not yet executed.** This is the
optional stretch item in `STRATEGY.md` §9 (move 5): turn the
unresolved-trans prior (0.5) from an independence argument into a
measurement, and validate phase beyond short-read fragment length.

## Why now is possible
Short-read read-backed phasing resolved 53 cis / 0 trans pairs
(≤500 bp, Wilson 95% CI for trans fraction [0, 0.068]) — structurally
cis-dominated against a haploid reference. Long reads phase directly
over kilobases, including the longer-range pairs that short reads
leave unresolved — exactly the population the 0.5 prior serves.

## Datasets (public, no applications needed)
1. **Oggenfuss et al. 2025, PRJNA967712** (ONT MinION R9.4.1):
   SC5314 (SRR24449796), L26 (SRR24449795), P75063 (SRR24449794),
   plus matched Illumina for the same isolates (Hirakawa et al. 2015).
   SC5314 is ideal: we already have its short-read build
   (`SRR1635038`, `data/validation/sc5314/`), so short- vs long-read
   phasing resolves on the *same strain*.
2. **Hamlin et al. 2019, PRJNA533645 / PRJNA543321**: PacBio reads and
   FALCON-Unzip phased diploid assemblies for oak isolates
   NCYC 4144/4145/4146 — assembly haplotigs as independent phase
   ground truth for het sites.

## Protocol (per isolate)
1. Download ONT/PacBio reads (ENA/SRA FTP) + reference
   `data/reference/calb.fa`.
2. Map with minimap2 (`-ax map-ont` / `map-hifi`), sort/index
   (samtools). [minimap2 not yet in the project env — add via
   bioconda env or `environment.yml` dev deps when executing.]
3. Call het sites from the matched Illumina data (existing pipeline)
   or from the long reads (clair3/sniffles-class caller — record
   choice; het SNP calling from ONT at these depths is adequate for
   site ascertainment, phase is the measurement).
4. Phase het pairs in the same gene by co-occurrence on individual
   long reads (same read-name logic as
   `examples/readbacked_phase.py`, fragment→read): count cis/trans
   by distance bin (≤500 bp, 0.5–2 kb, 2–10 kb, >10 kb).
5. Compare against short-read unresolved pairs at the same loci:
   trans fraction by distance with Wilson intervals; test whether
   trans fraction rises with distance toward 0.5 (reference-block
   switch model) — the direct measurement of the prior's population.
6. For NCYC assemblies: lift haplotig coordinates to the reference,
   classify het pairs by assembly haplotype, cross-check step 4.

## Decision criteria
- If long-range trans fraction's CI includes 0.5: prior stands,
  now as a measurement. Update `DEFAULT_P_TRANS_UNRESOLVED` docs with
  the estimate + interval (value change only if CI excludes 0.5).
- If systematically below 0.5 at long range: replace prior with the
  distance-binned estimate (phase-distance-aware prior is itself a
  methodological contribution).
- Either outcome is publishable; the result strengthens the
  buffering calibration section regardless of direction.

## Effort/risk
Download ~2–6 GB/isolate (ENA), mapping minutes–tens of minutes per
isolate on this machine; no new wet-lab work. Main risk: ONT het
call accuracy at homopolymers — mitigated by using Illumina-called
sites for ascertainment and long reads only for linkage.

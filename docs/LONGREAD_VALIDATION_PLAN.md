# Long-read validation of phase and the trans prior — feasibility plan

**Status: assessed feasible 2026-12-15; executable half done, long-read
execution still pending.** The measurement script
(`examples/measure_trans_prior.py`) now works on any BAM — short-read
or long-read — and has been run on the four short-read BAM-retained
isolates (step-only same-gene fit q = 0.0271 over 46,641 resolved
pairs; see `data/validation/buffering_calibration.md`, v1.3). What
remains pending is the ONT/PacBio execution itself: minimap2 is not
yet available in this environment (`which minimap2` finds nothing,
checked 2026-12-15) and the Oggenfuss/Hamlin downloads have not been
made. This is the optional stretch item in `STRATEGY.md` §9 (move 5):
turn the unresolved-trans prior from an independence argument into a
measurement — now, at long range, a measurement of whether the
short-read step model extrapolates — and validate phase beyond
short-read fragment length.

## Why now is possible
Short-read read-backed phasing resolved 53 cis / 0 trans pairs
(≤500 bp, Wilson 95% CI for trans fraction [0, 0.068]) — structurally
cis-dominated against a haploid reference. The same phasing logic,
genome-wide (`examples/measure_trans_prior.py` on the four retained
BAMs, ≤600 bp / ≤8 het steps), now measures how the trans fraction
actually rises with het-site steps (same-gene 0.043 at steps = 1 to
0.141 at steps = 8; shipped step-only q = 0.0271, v1.3). Long reads
phase directly over kilobases, including the longer-range pairs that
short reads leave unresolved — exactly the population the 0.5
asymptote and the step-model extrapolation serve, and the range where
a per-bp block component (weak and off by default within ≤600 bp)
could be measured rather than extrapolated.

## Pending execution (2026-12-15)

- [x] Measurement script works on any BAM
  (`examples/measure_trans_prior.py`; run on the four short-read
  BAM-retained isolates, counts in `data/validation/trans_prior/`).
- [ ] Provide minimap2 (not installed in this environment; add via
  bioconda / `environment.yml` dev deps).
- [ ] Download ONT SC5314 (and L26/P75063 if wanted) reads.
- [ ] Map with minimap2, then run the script on the long-read BAMs
  with enlarged `--max-distance`/`--max-steps`.
- [ ] Fit (flat/step/bp/both, `fit_trans_switch_models`) and compare
  against the short-read v1.3 fit under the decision criteria below.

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
   (samtools). **[Pending: minimap2 is not yet in this environment —
   add via bioconda env or `environment.yml` dev deps when executing,
   and download the reads in step 1. Neither has been done yet.]**
3. Call het sites from the matched Illumina data (existing pipeline)
   or from the long reads (clair3/sniffles-class caller — record
   choice; het SNP calling from ONT at these depths is adequate for
   site ascertainment, phase is the measurement).
4. Phase het pairs in the same gene by co-occurrence on individual
   long reads. **[Ready: `examples/measure_trans_prior.py` already
   implements this — one samtools-mpileup pass per chromosome over
   any BAM (short- or long-read), `--max-distance`/`--max-steps`
   raised for long reads (e.g. `--max-distance 20000`), aggregated
   counts by (distance, steps) genome-wide and same-gene.]** Count
   cis/trans by distance bin (≤500 bp, 0.5–2 kb, 2–10 kb, >10 kb).
5. Compare against short-read unresolved pairs at the same loci:
   trans fraction by distance with Wilson intervals; test whether
   trans fraction rises with distance toward 0.5 (reference-block
   switch model) — the direct measurement of the prior's population.
6. For NCYC assemblies: lift haplotig coordinates to the reference,
   classify het pairs by assembly haplotype, cross-check step 4.

## Decision criteria
- If long-range trans fraction follows the v1.3 step model toward
  the 0.5 asymptote (CI includes the model prediction / 0.5 at large
  separation): the shipped prior stands, now measured at long range.
  Update `DEFAULT_TRANS_SWITCH_Q` / per-bp docs with the estimate +
  interval (value change only if the long-range fit excludes the
  short-read fit).
- If systematically below the step-model prediction at long range:
  refit with the per-bp block component the long reads now measure
  (phase-distance-aware prior is itself a methodological
  contribution) and update the defaults accordingly.
- Either outcome is publishable; the result strengthens the
  buffering calibration section regardless of direction.

## Effort/risk
Download ~2–6 GB/isolate (ENA), mapping minutes–tens of minutes per
isolate on this machine; no new wet-lab work. Main risk: ONT het
call accuracy at homopolymers — mitigated by using Illumina-called
sites for ascertainment and long reads only for linkage.

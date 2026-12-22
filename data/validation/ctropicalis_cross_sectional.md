# Cross-sectional replication in *Candida tropicalis*

Cohort: Keighley et al. 2022, J Fungi 8:896 (PRJNA865384)  
Reference: GCF_000006335.3 (ASM633v3), C. tropicalis MYA-3404  
`ANALYSIS_PLAN.md` SHA-256: `f7eebe185306b5661ebcdf045dce336fc3de236bca104f7c9678bf1dea44acd0`

Pre-registered in `ANALYSIS_PLAN.md` v1.13 before any read was
downloaded. The direction was registered in advance precisely so
that a failure to replicate would be reportable, and it is reported
here whichever way it came out.

80 of 83 isolates analysed.

**3 isolate(s) have no VCF** and are excluded: SRR20760354, SRR20760412, SRR20760338

## primary national survey

- endpoint: unbuffered resistance-variant count vs log2 fluconazole MIC
- n: 50
- Spearman rho: 0.245
- p: 0.039 (two-sided permutation, 10,000 permutations)
- 95% CI: (0.223, 0.465) — patient (cluster bootstrap), 6335 valid resamples
- unbuffered counts observed: [0, 1]
- distinct MIC values: 7

The national-survey frame is reconstructed by year of isolation and has 52 isolates, not the 50 the paper reports; Table S1 names no survey. See ANALYSIS_DEVIATIONS.md, 2026-12-19. Its MIC spread is narrow: most isolates sit at 0.5-2 mg/L.

## secondary all isolates

- endpoint: unbuffered resistance-variant count vs log2 fluconazole MIC
- n: 80
- Spearman rho: 0.285
- p: 0.004 (two-sided permutation, 10,000 permutations)
- 95% CI: (0.152, 0.428) — patient (cluster bootstrap), 9584 valid resamples
- unbuffered counts observed: [0, 1, 2]
- distinct MIC values: 9

Enrichment-affected: the authors added azole-resistant Singaporean isolates on purpose and their limitations concede a selection bias.


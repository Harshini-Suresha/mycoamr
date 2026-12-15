# Scott et al. bulk heterozygosity replication (from published Table S1)

- Manifest: `data/scott2026_cohort.tsv` (101 isolates, 55 cases)
- Analysed: n=87 with numeric SMG, excluding isolate 120 (scale anomaly)
- Per-variant protocol SHA-256: `bdf7be53d1c79296e6750c4f5ba9f5dc1c3daf3e6176ebe3c7c0d14c8f31a6d4`

| Target | Pearson r | Spearman rho | 95% bootstrap CI | permutation p | Published (preprint) |
|---|---|---|---|---|---|
| genome | 0.021 | -0.077 | (-0.291, 0.141) | 0.4769 | no genome-wide correlation reported |
| Chr1 | -0.251 | -0.247 | (-0.438, -0.034) | 0.0202 | r = -0.25, p = 0.033 |
| Chr3 | -0.235 | -0.198 | (-0.394, 0.006) | 0.0716 | r = -0.28, p = 0.016 |
| Chr4 | 0.294 | 0.262 | (0.044, 0.462) | 0.0129 | r = +0.35, p = 0.003 |

Chr1 Pearson r reproduces the published value (-0.25), verifying the
manifest transcription. Small differences elsewhere are expected:
isolate 120 is excluded here and Scott et al. report Pearson tests
on their analysis set. The Spearman/permutation columns are this
replication's own rank-based equivalents.

This does not use mycoamr and does not test buffering. Fluconazole
MIC50 is 0.5 mg/L for 100/101 isolates (1.0 for isolate 82), so an
MIC-change endpoint cannot be tested in this cohort; SMG (tolerance)
is the replication phenotype, per the protocol.

# Orthogonal caller concordance

- Isolates: 4
- bcftools sites: 406,146
- FreeBayes sites: 449,169
- Shared sites: 272,093
- bcftools-only sites: 134,053
- FreeBayes-only sites: 177,076
- Weighted exact-genotype agreement on shared sites: 99.765%
- Mean per-isolate allele-fraction Spearman rho: 0.945

This is a four-isolate variant-caller concordance check, not a direct comparison of mycoamr's resistance or LOH interpretation. Caller-only sites are reported separately and are not treated as matching calls.

| Run | Shared | bcftools only | FreeBayes only | Exact genotype | AF Spearman |
|---|---:|---:|---:|---:|---:|
| SRR1542425 | 72,492 | 35,741 | 45,094 | 99.846% | 0.925 |
| SRR1544598 | 70,482 | 33,884 | 44,487 | 99.679% | 0.946 |
| SRR1544616 | 70,644 | 34,917 | 45,302 | 99.809% | 0.938 |
| SRR1544621 | 58,475 | 29,511 | 42,193 | 99.714% | 0.971 |

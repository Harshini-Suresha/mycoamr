# Orthogonal caller concordance

- BAM: `data/batch4/bam/SRR1544598.bam`
- Primary: `data/batch4/vcf/SRR1544598.csq.vcf.gz`

| comparison | shared | exact GT | allele-level | primary-only | caller-only | het primary/caller | AF rho |
|---|---:|---:|---:|---:|---:|---|---:|
| primary_vs_freebayes | 421 | 0.997624703087886 | 0.997624703087886 | 218 | 220 | 547/477 | 0.9640988502027338 |
| primary_vs_gatk | 570 | 0.9982456140350877 | 0.9982456140350877 | 69 | 89 | 547/568 | 0.9290514830219643 |
| freebayes_vs_gatk | 419 | 1.0 | 1.0 | 222 | 240 | 477/568 | 0.9922356002291484 |

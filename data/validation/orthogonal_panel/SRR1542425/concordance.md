# Orthogonal caller concordance

- BAM: `data/batch4/bam/SRR1542425.bam`
- Primary: `data/batch4/vcf/SRR1542425.csq.vcf.gz`

| comparison | shared | exact GT | allele-level | primary-only | caller-only | het primary/caller | AF rho |
|---|---:|---:|---:|---:|---:|---|---:|
| primary_vs_freebayes | 591 | 1.0 | 1.0 | 297 | 277 | 822/713 | 0.913970541602772 |
| primary_vs_gatk | 789 | 1.0 | 1.0 | 99 | 136 | 822/858 | 0.8843167793177202 |
| freebayes_vs_gatk | 586 | 1.0 | 1.0 | 282 | 339 | 713/858 | 0.9669872261132997 |

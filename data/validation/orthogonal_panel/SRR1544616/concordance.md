# Orthogonal caller concordance

- BAM: `data/batch4/bam/SRR1544616.bam`
- Primary: `data/batch4/vcf/SRR1544616.csq.vcf.gz`

| comparison | shared | exact GT | allele-level | primary-only | caller-only | het primary/caller | AF rho |
|---|---:|---:|---:|---:|---:|---|---:|
| primary_vs_freebayes | 422 | 1.0 | 1.0 | 225 | 221 | 558/482 | 0.9706357329005685 |
| primary_vs_gatk | 571 | 1.0 | 1.0 | 76 | 91 | 558/573 | 0.9484577381618587 |
| freebayes_vs_gatk | 421 | 0.997624703087886 | 0.997624703087886 | 222 | 241 | 482/573 | 0.9856605062865109 |

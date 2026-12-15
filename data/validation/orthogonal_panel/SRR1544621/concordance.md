# Orthogonal caller concordance

- BAM: `data/batch4/bam/SRR1544621.bam`
- Primary: `data/batch4/vcf/SRR1544621.csq.vcf.gz`

| comparison | shared | exact GT | allele-level | primary-only | caller-only | het primary/caller | AF rho |
|---|---:|---:|---:|---:|---:|---|---:|
| primary_vs_freebayes | 312 | 1.0 | 1.0 | 181 | 190 | 303/262 | 0.9604195864978295 |
| primary_vs_gatk | 434 | 1.0 | 1.0 | 59 | 78 | 303/307 | 0.9477459571375324 |
| freebayes_vs_gatk | 313 | 1.0 | 1.0 | 189 | 199 | 262/307 | 0.9768992405079995 |

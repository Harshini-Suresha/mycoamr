# Orthogonal caller concordance

- BAM: `data/validation/sc5314/align/SRR1635038.bam`
- Primary: `data/validation/sc5314/align/SRR1635038.csq.vcf`

| comparison | shared | exact GT | allele-level | primary-only | caller-only | het primary/caller | AF rho |
|---|---:|---:|---:|---:|---:|---|---:|
| primary_vs_freebayes | 422 | 1.0 | 1.0 | 201 | 333 | 623/561 | 0.9426206115147109 |
| primary_vs_gatk | 556 | 1.0 | 1.0 | 67 | 103 | 623/659 | 0.9013248364306075 |
| freebayes_vs_gatk | 421 | 1.0 | 1.0 | 334 | 238 | 561/659 | 0.9721977024997587 |

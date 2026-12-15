# Orthogonal caller concordance

- BAM: `data/batch5/bam/SRR1554310.bam`
- Primary: `data/validation/kaggle_batch3/vcf/SRR1554310.csq.vcf.gz`

| comparison | shared | exact GT | allele-level | primary-only | caller-only | het primary/caller | AF rho |
|---|---:|---:|---:|---:|---:|---|---:|
| primary_vs_freebayes | 717 | 0.99721059972106 | 0.99721059972106 | 395 | 318 | 324/275 | 0.8840488875447824 |
| primary_vs_gatk | 966 | 0.9968944099378882 | 0.9968944099378882 | 146 | 173 | 324/334 | 0.921407160051276 |
| freebayes_vs_gatk | 717 | 0.99302649930265 | 0.99302649930265 | 318 | 422 | 275/334 | 0.892879471577505 |

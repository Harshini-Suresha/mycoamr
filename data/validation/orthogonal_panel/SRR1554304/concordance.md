# Orthogonal caller concordance

- BAM: `data/batch5/bam/SRR1554304.bam`
- Primary: `data/validation/kaggle_repair2/vcf/SRR1554304.csq.vcf.gz`

| comparison | shared | exact GT | allele-level | primary-only | caller-only | het primary/caller | AF rho |
|---|---:|---:|---:|---:|---:|---|---:|
| primary_vs_freebayes | 915 | 0.9814207650273225 | 0.9814207650273225 | 452 | 427 | 1202/1042 | 0.9874767846636947 |
| primary_vs_gatk | 1232 | 0.9862012987012987 | 0.9862012987012987 | 135 | 239 | 1202/1305 | 0.9764221957953625 |
| freebayes_vs_gatk | 921 | 0.9782844733984799 | 0.9782844733984799 | 421 | 550 | 1042/1305 | 0.994352365122952 |

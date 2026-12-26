# Average precision on the ERG11 substitution set

**Post hoc and descriptive. Not a registered endpoint, no threshold, no hypothesis test.** The v1.28 verdict was decided on AUROC against a pre-committed margin and is not revisited here. Produced by `examples/erg11_auprc.py`.

The set is imbalanced: 712 resistance against 2,551 sensitivity substitutions, so a no-skill classifier scores 0.2182, not 0.5.

| method | AUPRC | AUROC |
|---|---:|---:|
| ESM-2 650M, zero-shot masked-marginal LLR | 0.2675 | 0.6108 |
| control: shuffled labels | 0.2222 | 0.5097 |
| control: wild-type residue alone | 0.3285 | 0.6220 |
| control: residue position alone | 0.8651 | 0.9415 |
| no-skill floor (class prevalence) | 0.2182 | 0.5000 |

Model AUPRC 95% bootstrap CI 0.2452 to 0.2925, 10,000 replicates, seed 20261225.

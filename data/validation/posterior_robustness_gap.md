# Where independent callers disagree, the posterior does not

Derived by `examples/posterior_robustness_gap.py` from `comparative_benchmark.json`. No new measurement: this contrasts two columns the comparative benchmark already reports.

| isolate | shared sites | hard-call GT agreement | posterior MAP vs other GT | gap | ECE |
|---|---:|---:|---:|---:|---:|
| SRR1542425 | 9,442 | 0.8603 | 0.9836 | **+0.1233** | 0.0114 |
| SRR1544598 | 12,538 | 0.8855 | 0.9778 | **+0.0923** | 0.0085 |
| SRR1544616 | 19,384 | 0.9302 | 0.9908 | **+0.0606** | 0.0057 |
| SRR1544621 | 40,447 | 0.9750 | 0.9927 | **+0.0177** | 0.0031 |
| **pooled** | **81,811** | **0.9375** | **0.9889** | **+0.0515** | |

## What this shows

Two independent callers, one classical (bcftools) and one deep learning (DeepVariant), disagree on hard genotype calls at 6.3% of shared sites pooled. The read-count posterior's MAP matches the other caller's genotype at 98.9% of the same sites. The posterior therefore agrees with an independent caller better than that caller's hard calls agree with the primary's, and it does so in every isolate examined. This is agreement, not accuracy: neither caller is a reference standard, and no precision or recall is derived from it.

The gap is positive in **every** isolate, and it is largest where the two callers agree least: ordering isolates by hard-call agreement gives Spearman -1.000 against the gap. Four isolates. A perfect rank correlation on four points occurs by chance with probability 1/12 (0.083) under random ordering, so this is suggestive and is not a significant trend. It is reported because the direction is the one the representation predicts, not because four points establish it.

ECE moves with it, from 0.0031 in the best-agreeing isolate to 0.0114 in the worst, so the posterior is not merely agreeing more often but remains calibrated while doing it.

## Why it matters for the argument

The disagreement between the two callers is concentrated at heterozygous sites the primary calls het and DeepVariant calls hom-alt. That is precisely the boundary this library exists to resolve, and precisely where a hard call has to commit and a posterior does not. The quantity being argued for is therefore more stable across independent callers than the representation it is proposed to replace, measured on an external tool nobody here wrote.

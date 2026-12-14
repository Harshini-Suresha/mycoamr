# Cohort primary-endpoint design sensitivity

- Series: 10
- Observed Spearman rho: 0.464
- Observed permutation p: 0.1800
- Observed 95% bootstrap CI: [-0.16788513371506436, 0.8866586276648859]
- Two-sided alpha: 0.05
- Estimated critical |rho|: 0.645
- Null permutations: 200,000
- Simulations per coarse point: 50,000
- Simulations at the MDE refinement point: 100,000

## Detectable effect

At the first simulated point reaching 80% power, the latent Gaussian correlation was 0.893, the mean sample Spearman rho was 0.753, and estimated power was 0.804 (Monte Carlo 95% CI 0.801-0.806).

The simulation uses a Gaussian copula and fixes the empirical endpoint
margins, preserving the ties in the ten observed series. The table shows
selected points from the model-based power curve:

| Latent Gaussian correlation | Mean sample Spearman rho | Estimated power |
|---:|---:|---:|
| 0.000 | -0.004 | 0.048 |
| 0.376 | 0.297 | 0.130 |
| 0.614 | 0.494 | 0.316 |
| 0.832 | 0.690 | 0.665 |
| 0.931 | 0.795 | 0.891 |

This is a post hoc design-sensitivity analysis, not observed power. Its result
depends on the Gaussian-copula assumption and the observed marginal
distributions. The observed effect estimate is below the estimated 80% MDE;
the null primary test therefore does not rule out moderate associations.
Permutation and power estimates are Monte Carlo approximations. The
pre-registered endpoint and test are unchanged.

Input report SHA-256: `11a0cb084a704fa5e5d83b6219ea1efe3f44fe63f4154cbcd9c9c7284c402cc9`

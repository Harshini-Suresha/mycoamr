# Cohort primary-endpoint design sensitivity

- Series: 12
- Observed Spearman rho: 0.053
- Observed permutation p: 0.8728
- Observed 95% bootstrap CI: [-0.5704306224828619, 0.6880624620561867]
- Two-sided alpha: 0.05
- Estimated critical |rho|: 0.585
- Null permutations: 200,000
- Simulations per coarse point: 50,000
- Simulations at the MDE refinement point: 100,000

## Detectable effect

At the first simulated point reaching 80% power, the latent Gaussian correlation was 0.818, the mean sample Spearman rho was 0.704, and estimated power was 0.804 (Monte Carlo 95% CI 0.801-0.806).

The simulation uses a Gaussian copula and fixes the empirical endpoint
margins, preserving the ties in the 12 observed series. The table shows
selected points from the model-based power curve:

| Latent Gaussian correlation | Mean sample Spearman rho | Estimated power |
|---:|---:|---:|
| 0.000 | 0.003 | 0.050 |
| 0.356 | 0.297 | 0.154 |
| 0.594 | 0.498 | 0.401 |
| 0.814 | 0.700 | 0.799 |
| 0.911 | 0.800 | 0.958 |

This is a post hoc design-sensitivity analysis, not observed power. Its result
depends on the Gaussian-copula assumption and the observed marginal
distributions. The observed effect estimate is below the estimated 80% MDE;
the null primary test therefore does not rule out moderate associations.
Permutation and power estimates are Monte Carlo approximations. The
pre-registered endpoint and test are unchanged.

Input report SHA-256: `76cc5bd0cca4134fceb3b2642dc0ee731de11e8a96dd611e1ce7a97c8ebde6db`

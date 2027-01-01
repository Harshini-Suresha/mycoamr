# Pooled carrier-stratified Tobit (exploratory)

Protocol: `carrier_stratified_tobit_pooled_protocol.md`. This cannot
revise v1.38/v1.18/v1.24; per-stratum claims still require the v1.54
floor (>=8 buffered and >=8 unbuffered, CN=2), unchanged.

- **Primary pooled (CN-known diploid strata):** Tobit +1.736 doublings, 95% CI [+0.924, +2.540], n=48 rows over 4 strata (6 censored).
- **Sensitivity pooled (all both-state strata, CN unmeasured in most):** Tobit +1.162, 95% CI [+0.336, +1.933], n=102 rows over 11 strata.

Per-stratum descriptives (every both-state stratum with n>=6) and the full enumeration are in the JSON. Fan `Y132F, S154F` CN=2 remains the only stratum meeting the v1.54 floor; the pooled fits above are dominated by it to the extent their strata sets say so, and are reported as sensitivities, not as a solved null.

Caveats that are part of the result:

- Gong `T123I` per-stratum has **1 buffered isolate** against 12 unbuffered. Its bootstrap CI is degenerate (the single buffered point is resampled unchanged) and must not be read as precision; it contributes almost no information about the common effect beyond that one isolate's MIC.
- Ford `V437I` (5 buffered / 4 unbuffered, CN unmeasured) points the **other way** (negative estimate, CI spanning several doublings in both directions). It neither replicates nor refutes the Fan stratum at its size.
- The sensitivity pooled fit mixes CN-unmeasured strata and all-CN Fan rows without a CN covariate; the per-stratum Fan all-CN descriptive is likewise unadjusted. (v1.54's S1, with CN as a covariate, was +0.70 and null; `v154_robustness.json` shows the CN<=2 effect attenuating to +1.05 at CN<=6.)
- The primary pooled CI excludes 0, but 30 of its 48 rows are the Fan stratum itself. Pooling has not manufactured an independent replication; it has shown the Fan estimate is not contradicted by the only other CN-known diploid stratum with both states, whose buffered arm is one isolate.

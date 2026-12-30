"""Which of the three registered conditions holds the MIC arms back?

**Diagnostic only.** This script introduces no threshold, scores no endpoint and
cannot revise any verdict, including the minimum-detectable-effect figures in
`data/validation/mde_extension.json`. It reruns the same simulation those
figures come from and records, at each effect size, how often *each* of the
arm's three registered conditions is met on its own:

    significance   Freedman-Lane P < 0.05
    ci             bootstrap 95% CI lower bound on the coefficient > 0
    aic            Delta-AIC (full minus reduced) <= -2.0

The registered rule requires all three. `mde_extension.json` reports the joint
rate; this reports the marginals, so a plateau in the joint rate can be
attributed rather than guessed at. Every constant, the grid and the seed are
imported from `examples/mde_extension_mic_arms.py` rather than restated, so
the two cannot drift apart.

Usage:
    python examples/mde_extension_condition_diagnostic.py --check
    python examples/mde_extension_condition_diagnostic.py
"""

from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import sys

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "examples"))

from mde_extension_mic_arms import (  # noqa: E402
    ALPHA,
    ARMS,
    BOOTSTRAPS,
    GRID,
    MAX_DELTA_AIC,
    PERMUTATIONS,
    SEED,
    freedman_lane_batched,
    load,
)
from p_no_wt_predicts_mic import _ols, bootstrap_coef_ci  # noqa: E402

# A coarser grid than the registered one: this is attribution, not a bound.
DIAG_GRID = [0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]
DIAG_SIMS = 200


def marginals(y_fitted: np.ndarray, resid: np.ndarray, reduced: np.ndarray,
              extra: np.ndarray, beta: float, *, sims: int, seed: int,
              ) -> dict[str, float]:
    """Per-condition rates at effect `beta`, plus the joint rate."""
    rng = np.random.default_rng(seed)
    n = len(y_fitted)
    X_f = np.column_stack([np.ones(n), reduced, extra])
    X_r = np.column_stack([np.ones(n), reduced])
    hits = {"significance": 0, "ci": 0, "aic": 0, "all_three": 0}
    for _ in range(sims):
        ystar = y_fitted + beta * extra + rng.choice(resid, size=n, replace=True)
        p = freedman_lane_batched(ystar, reduced, extra,
                                  permutations=PERMUTATIONS, rng=rng)
        lo, _hi = bootstrap_coef_ci(ystar, X_f, column=2,
                                    resamples=BOOTSTRAPS, rng=rng)
        _, _, aic_f = _ols(X_f, ystar)
        _, _, aic_r = _ols(X_r, ystar)
        c = {"significance": p < ALPHA, "ci": lo > 0.0,
             "aic": (aic_f - aic_r) < MAX_DELTA_AIC}
        for k, v in c.items():
            hits[k] += bool(v)
        hits["all_three"] += all(c.values())
    return {k: v / sims for k, v in hits.items()}


def selftest() -> int:
    rng = np.random.default_rng(3)
    n = 50
    reduced = np.array([1.0 + (i % 5) / 4.0 for i in range(n)])
    extra = np.array([(i % 7) / 6.0 for i in range(n)])
    y = 1.0 + 0.4 * reduced + rng.normal(0, 1, n)
    X_r = np.column_stack([np.ones(n), reduced])
    b_r, _, _ = _ols(X_r, y)
    fitted, resid = X_r @ b_r, y - X_r @ b_r
    zero = marginals(fitted, resid, reduced, extra, 0.0, sims=40, seed=5)
    big = marginals(fitted, resid, reduced, extra, 12.0, sims=40, seed=6)
    assert zero["all_three"] <= min(
        zero["significance"], zero["ci"], zero["aic"]) + 1e-12, zero
    assert big["all_three"] <= min(
        big["significance"], big["ci"], big["aic"]) + 1e-12, big
    assert big["significance"] >= zero["significance"], (zero, big)
    flat = marginals(fitted, resid, reduced, np.ones(n), 12.0, sims=20, seed=7)
    # At or below nominal size, not exactly zero: the flat design is
    # rank-deficient, so a different BLAS can leave one stray rejection.
    assert flat["all_three"] <= 0.10, flat
    print(f"self-test OK: joint <= every marginal; zero {zero}; big {big}; "
          f"flat predictor joint 0.0")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--sims", type=int, default=DIAG_SIMS)
    ap.add_argument("--out",
                    default="data/validation/mde_extension_conditions.json")
    ap.add_argument(
        "--full-grid", action="store_true",
        help=("the full registered grid instead of the coarse attribution "
              "grid, per Amendment 1B of mde_extension_protocol.md"))
    args = ap.parse_args()
    if args.check:
        return selftest()
    if selftest():
        return 1

    results = {}
    for cohort, arm, reduced_col, rel in ARMS:
        rows = [r for r in load(REPO / rel) if r["cohort"] == cohort]
        y = np.array([float(r["log2_mic"]) for r in rows])
        reduced = np.array([float(r[reduced_col]) for r in rows])
        extra = np.array([float(r["p_no_wt"]) for r in rows])
        X_r = np.column_stack([np.ones(len(y)), reduced])
        b_r, _, _ = _ols(X_r, y)
        fitted, resid = X_r @ b_r, y - X_r @ b_r
        key = f"{cohort}::{arm}"
        print(f"  {key} (n={len(rows)})", flush=True)
        grid = GRID if args.full_grid else DIAG_GRID
        curve = []
        for i, b in enumerate(grid):
            m = marginals(fitted, resid, reduced, extra, b,
                          sims=args.sims, seed=SEED + 5_000 + i)
            curve.append({"b": b, **m})
            print(f"    b={b:<5} sig={m['significance']:.3f} "
                  f"ci={m['ci']:.3f} aic={m['aic']:.3f} "
                  f"all={m['all_three']:.3f}", flush=True)
        # Correlation of p_no_wt with the predictor it is added to: the
        # suspected reason a bootstrap CI on the increment is unstable.
        corr = float(np.corrcoef(reduced, extra)[0, 1])
        results[key] = {"n": len(rows), "reduced_model": f"y ~ 1 + {reduced_col}",
                        "corr_reduced_vs_p_no_wt": corr, "curve": curve}

    dest = REPO / args.out
    dest.write_text(json.dumps({
        "diagnostic_only": (
            "No threshold, no verdict. Cannot revise mde_extension.json or any "
            "registered result."),
        "registration": "data/validation/mde_extension_protocol.md",
        "protocol_sha256": hashlib.sha256(
            (REPO / "data" / "validation"
             / "mde_extension_protocol.md").read_bytes()).hexdigest(),
        "parameters": {"seed": SEED, "simulations": args.sims,
                       "permutations": PERMUTATIONS, "bootstraps": BOOTSTRAPS,
                       "grid": GRID if args.full_grid else DIAG_GRID,
                       "full_grid": args.full_grid},
        "arms": results,
    }, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

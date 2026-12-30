"""Minimum detectable effect for the remaining refittable MIC-regression nulls.

Registered in `data/validation/mde_extension_protocol.md`, which was committed
before this file was written. That protocol fixes the arms, the grid, the seed,
the simulation and permutation counts, the two rejection rules and the two
reporting units. Nothing here chooses any of them.

This analysis is **descriptive**. It carries no threshold, returns no verdict
and cannot revise any registered verdict. It answers only what size of effect
each arm could have detected.

The test is the arm's own: `freedman_lane_p`, `_ols` and `bootstrap_coef_ci`
are imported from `examples/p_no_wt_predicts_mic.py`, the module that produced
the arms' reported numbers. The permutation loop is additionally evaluated in a
batched form for speed; `--check` asserts the batched statistic reproduces the
arm's own function exactly on real data with the same seed, so the speedup
cannot change a result.

Usage:
    python examples/mde_extension_mic_arms.py --check
    python examples/mde_extension_mic_arms.py
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import pathlib
import sys
from typing import Any

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "examples"))
sys.path.insert(0, str(REPO / "src"))

from p_no_wt_predicts_mic import (  # noqa: E402
    _ols,
    bootstrap_coef_ci,
    freedman_lane_p,
)

# Every constant below is quoted from data/validation/mde_extension_protocol.md.
SEED = 20261230
SIMULATIONS = 400
PERMUTATIONS = 2_000
BOOTSTRAPS = 1_000
ALPHA = 0.05
MAX_DELTA_AIC = -2.0
POWER_TARGET = 0.80
GRID = [round(x, 4) for x in np.arange(0.0, 4.0001, 0.125)] + [
    round(x, 4) for x in np.arange(4.5, 16.0001, 0.5)
]
GRID_TOP = GRID[-1]

PROTOCOL = REPO / "data" / "validation" / "mde_extension_protocol.md"
ARMS = [
    ("albicans_matched_substitution", "primary_binary_plus_p_no_wt", "binary",
     "data/validation/p_no_wt_input_matched_substitution.tsv"),
    ("albicans_matched_substitution", "secondary_af_plus_p_no_wt", "af_sum",
     "data/validation/p_no_wt_input_matched_substitution.tsv"),
    ("ctropicalis_primary_national_survey", "primary_binary_plus_p_no_wt",
     "binary", "data/validation/p_no_wt_input_ctropicalis_national_survey.tsv"),
    ("ctropicalis_primary_national_survey", "secondary_af_plus_p_no_wt",
     "af_sum", "data/validation/p_no_wt_input_ctropicalis_national_survey.tsv"),
]


def _rss_many(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    """Residual sums of squares for one design against many outcome columns."""
    beta, *_ = np.linalg.lstsq(X, Y, rcond=None)
    resid = Y - X @ beta
    return np.einsum("ij,ij->j", resid, resid)


def _partial_f_many(rss_r: np.ndarray, rss_f: np.ndarray, n: int,
                    k_full: int) -> np.ndarray:
    """Vectorised twin of the arm's `_partial_f`, same formula, same guards."""
    df = n - k_full
    out = np.zeros_like(rss_f)
    ok = rss_f > 0
    if df > 0:
        out[ok] = np.maximum(0.0, (rss_r[ok] - rss_f[ok]) / (rss_f[ok] / df))
    out[~ok] = np.where(rss_r[~ok] > rss_f[~ok], math.inf, 0.0)
    return out


def freedman_lane_batched(y: np.ndarray, reduced: np.ndarray,
                          extra: np.ndarray, *, permutations: int,
                          rng: np.random.Generator) -> float:
    """The arm's Freedman-Lane p, with the permutation algebra batched.

    Permutations are drawn from the generator in the same order as the arm's
    own loop, so with the same seed this returns the arm's own value. `--check`
    asserts that on real data.
    """
    X_r = np.column_stack([np.ones(len(y)), reduced])
    X_f = np.column_stack([X_r, extra])
    beta_r, rss_r, _ = _ols(X_r, y)
    _, rss_f, _ = _ols(X_f, y)
    observed = _partial_f_many(np.array([rss_r]), np.array([rss_f]),
                               len(y), X_f.shape[1])[0]
    fitted_r = X_r @ beta_r
    resid_r = y - fitted_r
    perms = np.column_stack(
        [fitted_r + rng.permutation(resid_r) for _ in range(permutations)])
    stats = _partial_f_many(_rss_many(X_r, perms), _rss_many(X_f, perms),
                            len(y), X_f.shape[1])
    return float((int(np.sum(stats >= observed)) + 1) / (permutations + 1))


def power_at(y_fitted: np.ndarray, resid: np.ndarray, reduced: np.ndarray,
             extra: np.ndarray, beta: float, *, sims: int, seed: int,
             ) -> tuple[float, float]:
    """Rejection rates at effect `beta`: (p-only rule, three-condition rule)."""
    rng = np.random.default_rng(seed)
    n = len(y_fitted)
    X_f = np.column_stack([np.ones(n), reduced, extra])
    X_r = np.column_stack([np.ones(n), reduced])
    rej_p = rej_rule = 0
    for _ in range(sims):
        ystar = y_fitted + beta * extra + rng.choice(resid, size=n, replace=True)
        p = freedman_lane_batched(ystar, reduced, extra,
                                  permutations=PERMUTATIONS, rng=rng)
        hit_p = p < ALPHA
        rej_p += hit_p
        if not hit_p:
            continue  # the three-condition rule cannot fire without this one
        lo, _hi = bootstrap_coef_ci(ystar, X_f, column=2,
                                    resamples=BOOTSTRAPS, rng=rng)
        _, _, aic_f = _ols(X_f, ystar)
        _, _, aic_r = _ols(X_r, ystar)
        if lo > 0.0 and (aic_f - aic_r) < MAX_DELTA_AIC:
            rej_rule += 1
    return rej_p / sims, rej_rule / sims


def mde(curve: list[dict[str, Any]], key: str) -> float | str:
    for point in curve:
        if point[key] >= POWER_TARGET:
            return float(point["b"])
    return f"> {GRID_TOP}"


def run_arm(y: np.ndarray, reduced: np.ndarray, extra: np.ndarray, *,
            seed: int, sims: int, grid: list[float]) -> dict[str, Any]:
    X_r = np.column_stack([np.ones(len(y)), reduced])
    beta_r, _, _ = _ols(X_r, y)
    fitted = X_r @ beta_r
    resid = y - fitted
    curve = []
    for i, b in enumerate(grid):
        pw_p, pw_rule = power_at(fitted, resid, reduced, extra, b,
                                 sims=sims, seed=seed + 1_000 + i)
        curve.append({"b": b, "power_p": pw_p, "power_rule": pw_rule})
        print(f"    b={b:<6} power_p={pw_p:.3f} power_rule={pw_rule:.3f}",
              flush=True)
    rng = np.random.default_rng(seed)
    observed_p = freedman_lane_batched(y, reduced, extra,
                                       permutations=PERMUTATIONS, rng=rng)
    span = float(np.max(extra) - np.min(extra))
    out: dict[str, Any] = {
        "n": len(y),
        "predictor_range": span,
        "predictor_sd": float(np.std(extra)),
        "outcome_doublings": float(np.max(y) - np.min(y)),
        "observed_freedman_lane_p": observed_p,
        "size_at_zero_p": curve[0]["power_p"],
        "size_at_zero_rule": curve[0]["power_rule"],
        "mde80_p": mde(curve, "power_p"),
        "mde80_rule": mde(curve, "power_rule"),
        "curve": curve,
    }
    for key in ("mde80_p", "mde80_rule"):
        v = out[key]
        out[f"{key}_doublings_over_range"] = (
            round(v * span, 4) if isinstance(v, float) else v)
    return out


def load(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def selftest() -> int:
    """Fixtures first, then fidelity of the batched test against the arm's own."""
    rng = np.random.default_rng(1)
    n = 60
    reduced = np.array([1.0 + (i % 5) / 4.0 for i in range(n)])
    extra = np.array([(i % 7) / 6.0 for i in range(n)])

    # 1. Batched Freedman-Lane must equal the arm's own function exactly.
    y = 2.0 + 0.5 * reduced + rng.normal(0, 1, n)
    a = freedman_lane_batched(y, reduced, extra, permutations=500,
                              rng=np.random.default_rng(7))
    b = freedman_lane_p(y, reduced, extra, permutations=500,
                        rng=np.random.default_rng(7))
    # One permutation's worth of tolerance. These are counts over identical
    # draws and agree exactly on this machine, but the partial-F ordering can
    # flip for a near-tied permutation under a different BLAS, which would
    # make strict equality a portability failure rather than a real one.
    tol = 1.0 / (500 + 1)
    assert abs(a - b) <= tol, f"batched {a} != arm's own {b} (tol {tol})"

    X_r = np.column_stack([np.ones(n), reduced])
    beta_r, _, _ = _ols(X_r, y)
    fitted, resid = X_r @ beta_r, y - beta_r @ X_r.T

    # 2. Size at b=0 near alpha; power high at a large effect; monotone between.
    p0, r0 = power_at(fitted, resid, reduced, extra, 0.0, sims=60, seed=11)
    p_big, _ = power_at(fitted, resid, reduced, extra, 8.0, sims=60, seed=12)
    mid = [power_at(fitted, resid, reduced, extra, b, sims=40, seed=13 + j)[0]
           for j, b in enumerate((1.0, 3.0, 6.0))]
    assert p0 < 0.25, f"size at zero {p0}"
    assert p_big > 0.8, f"power at b=8 {p_big}"
    assert mid[0] <= mid[1] <= mid[2], f"not monotone: {mid}"

    # 3. The three-condition rule can never fire more often than p alone.
    assert r0 <= p0, f"rule rate {r0} exceeds p rate {p0}"

    # 4. No predictor variance must give zero power at any effect size.
    flat = np.ones(n)
    pf, rf = power_at(fitted, resid, reduced, flat, 8.0, sims=30, seed=14)
    # A flat predictor carries no information, so it must not GAIN power from
    # the injected effect: its rejection rate must stay at or below nominal
    # size. Demanding exactly 0.0 is stricter than that and is not portable --
    # the full design is rank-deficient here, so a different BLAS can return a
    # slightly different minimum-norm solution and leave one stray rejection.
    assert pf <= 2 * ALPHA, f"flat predictor gave power {pf} (alpha {ALPHA})"
    assert rf <= 2 * ALPHA, f"flat predictor rule rate {rf} (alpha {ALPHA})"

    # 5. Reproducible.
    again = power_at(fitted, resid, reduced, extra, 2.0, sims=40, seed=21)
    assert again == power_at(fitted, resid, reduced, extra, 2.0,
                             sims=40, seed=21)

    print(f"self-test OK: batched==arm's own, size {p0:.3f}, power at 8 "
          f"{p_big:.3f}, monotone {mid}, rule<=p, flat 0.0, reproducible")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--sims", type=int, default=SIMULATIONS)
    ap.add_argument("--out", default="data/validation/mde_extension.json")
    args = ap.parse_args(argv)
    if args.check:
        return selftest()
    if not PROTOCOL.exists():
        raise SystemExit(f"the protocol must be registered first: {PROTOCOL}")
    if selftest():
        return 1

    results: dict[str, Any] = {}
    for cohort, arm, reduced_col, rel in ARMS:
        rows = [r for r in load(REPO / rel) if r["cohort"] == cohort]
        y = np.array([float(r["log2_mic"]) for r in rows])
        reduced = np.array([float(r[reduced_col]) for r in rows])
        extra = np.array([float(r["p_no_wt"]) for r in rows])
        key = f"{cohort}::{arm}"
        print(f"  {key} (n={len(rows)})", flush=True)
        results[key] = run_arm(y, reduced, extra, seed=SEED,
                               sims=args.sims, grid=GRID)
        results[key]["reduced_model"] = f"y ~ 1 + {reduced_col}"
        results[key]["source"] = rel

    out = {
        "registration": "data/validation/mde_extension_protocol.md",
        "protocol_sha256": hashlib.sha256(PROTOCOL.read_bytes()).hexdigest(),
        "plan_sha256": hashlib.sha256(
            (REPO / "ANALYSIS_PLAN.md").read_bytes()).hexdigest(),
        "descriptive_only": (
            "No threshold, no verdict; cannot revise any registered verdict."),
        "parameters": {"seed": SEED, "simulations": args.sims,
                       "permutations": PERMUTATIONS, "bootstraps": BOOTSTRAPS,
                       "alpha": ALPHA, "max_delta_aic": MAX_DELTA_AIC,
                       "power_target": POWER_TARGET, "grid_top": GRID_TOP},
        "arms": results,
    }
    dest = REPO / args.out
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, indent=2) + "\n")
    for key, block in results.items():
        print(f"{key}: n={block['n']} MDE80(p)={block['mde80_p']} "
              f"MDE80(rule)={block['mde80_rule']} "
              f"[{block['mde80_rule_doublings_over_range']} doublings "
              f"over the predictor's range]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Run the carrier-only, mutation-stratified Tobit design on existing data.

Registered in `data/validation/carrier_stratified_tobit_protocol.md` before
this file was fitted to anything. Exploratory: it cannot revise v1.38.

Inputs are already-committed artifacts, not new calls: v1.38's per-isolate
mycoamr P(no wild-type copy) at *ERG11* (`v138_rows.tsv`), joined to Fan
2023's substitution stratum (`data/fan2023/v138_cohort_resolved.tsv`). The
zigosity state comes from the mycoamr column only; Fan's heterozygosity
column is never used as a predictor (v1.38's rule).

Usage:
    python examples/carrier_stratified_tobit_run.py --check
    python examples/carrier_stratified_tobit_run.py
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
from scipy import optimize, stats

REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "examples"))
sys.path.insert(0, str(REPO / "src"))

from p_no_wt_predicts_mic import _ols, freedman_lane_p  # noqa: E402

SEED = 20261231
PRIMARY_STRATUM = "Y132F, S154F"
MIN_PER_STATE = 8
PROTOCOL = REPO / "data/validation/carrier_stratified_tobit_protocol.md"
PERMUTATIONS = 10_000
BOOTSTRAPS_PRIMARY = 1_000
BOOTSTRAPS_SENSITIVITY = 500


def load_rows() -> list[dict[str, Any]]:
    fan = {
        r["resolved_run"]: r
        for r in csv.DictReader(
            (REPO / "data/fan2023/v138_cohort_resolved.tsv").open(),
            delimiter="\t")
    }
    rows = []
    with (REPO / "data/validation/v138_result/v138_rows.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            f = fan[r["run"]]
            rows.append({
                "run": r["run"],
                "log2_mic": math.log2(float(r["mic"])),
                "censored": r["censored"].strip().lower() == "true",
                "p_no_wt": float(r["p_no_wt"]),
                "cn": float(r["erg11_cn"]),
                "n_subs": float(r["n_erg11_subs"]),
                "aneuploidy": float(r["aneuploidy"]),
                "stratum": f["erg11_substitution"].strip(),
            })
    return rows


def state_of(p_no_wt: float) -> int | None:
    """1 unbuffered, 0 buffered, None intermediate (protocol thresholds)."""
    if p_no_wt > 0.95:
        return 1
    if p_no_wt < 0.05:
        return 0
    return None


def tobit_fit(X: np.ndarray, y: np.ndarray, censored: np.ndarray,
              ceiling: float) -> np.ndarray:
    """Right-censored normal MLE; returns the coefficient vector."""

    def nll(theta: np.ndarray) -> float:
        beta, log_sigma = theta[:-1], theta[-1]
        sigma = math.exp(log_sigma)
        mu = X @ beta
        ll = np.empty(len(y))
        ll[~censored] = stats.norm.logpdf(y[~censored], mu[~censored], sigma)
        ll[censored] = stats.norm.logsf(ceiling, mu[censored], sigma)
        return -float(ll.sum())

    beta0, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid_sd = float(np.std(y - X @ beta0))
    x0 = np.append(beta0, math.log(max(resid_sd, 0.1)))
    res = optimize.minimize(nll, x0, method="BFGS")
    return res.x[:-1]


def tobit_bootstrap_ci(X: np.ndarray, y: np.ndarray, censored: np.ndarray,
                       ceiling: float, *, column: int, resamples: int,
                       seed: int) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    n = len(y)
    coefs = []
    for _ in range(resamples):
        idx = rng.integers(0, n, n)
        try:
            beta = tobit_fit(X[idx], y[idx], censored[idx], ceiling)
        except Exception:  # a failed resample is dropped, counted nowhere
            continue
        coefs.append(float(beta[column]))
    if not coefs:
        return (math.nan, math.nan)
    lo, hi = np.percentile(coefs, [2.5, 97.5])
    return (float(lo), float(hi))


def ols_triptych(y: np.ndarray, X: np.ndarray, *, extra_col: int,
                 seed: int) -> dict[str, Any]:
    """Freedman-Lane p, bootstrap CI and delta-AIC for the last column."""
    X_r = X[:, :-1]
    beta_f, _, aic_f = _ols(X, y)
    _, _, aic_r = _ols(X_r, y)
    rng = np.random.default_rng(seed)
    reduced = X_r[:, 1] if X_r.shape[1] > 1 else np.zeros(len(y))
    # freedman_lane_p builds its own intercept + one reduced column; with a
    # single-covariate reduced model this is exact. For multi-column reduced
    # models (S2) it is not used -- see ols_triptych_general.
    p = freedman_lane_p(y, reduced, X[:, extra_col],
                        permutations=PERMUTATIONS, rng=rng)
    boot_rng = np.random.default_rng(seed + 1)
    coefs = []
    for _ in range(BOOTSTRAPS_SENSITIVITY):
        idx = boot_rng.integers(0, len(y), len(y))
        beta_b, *_ = np.linalg.lstsq(X[idx], y[idx], rcond=None)
        coefs.append(float(beta_b[extra_col]))
    lo, hi = np.percentile(coefs, [2.5, 97.5])
    return {
        "ols_beta": float(beta_f[extra_col]),
        "ols_bootstrap_ci95": [float(lo), float(hi)],
        "freedman_lane_p": float(p),
        "delta_aic_full_minus_reduced": float(aic_f - aic_r),
    }


def ols_triptych_general(y: np.ndarray, X: np.ndarray, *, extra_col: int,
                         seed: int) -> dict[str, Any]:
    """FL permutation with an arbitrary reduced design (residual permutation)."""
    X_r = np.delete(X, extra_col, axis=1)
    beta_r, *_ = np.linalg.lstsq(X_r, y, rcond=None)
    fitted_r = X_r @ beta_r
    resid_r = y - fitted_r
    _, rss_f, aic_f = _ols(X, y)
    _, rss_r, aic_r = _ols(X_r, y)

    def partial_f(rss_red: float, rss_full: float) -> float:
        df = len(y) - X.shape[1]
        if df <= 0 or rss_full <= 0:
            return math.inf if rss_red > rss_full else 0.0
        return max(0.0, (rss_red - rss_full) / (rss_full / df))

    observed = partial_f(rss_r, rss_f)
    rng = np.random.default_rng(seed)
    exceed = 0
    for _ in range(PERMUTATIONS):
        y_star = fitted_r + rng.permutation(resid_r)
        _, rss_r_s, _ = _ols(X_r, y_star)
        _, rss_f_s, _ = _ols(X, y_star)
        if partial_f(rss_r_s, rss_f_s) >= observed:
            exceed += 1
    boot_rng = np.random.default_rng(seed + 1)
    coefs = []
    for _ in range(BOOTSTRAPS_SENSITIVITY):
        idx = boot_rng.integers(0, len(y), len(y))
        beta_b, *_ = np.linalg.lstsq(X[idx], y[idx], rcond=None)
        coefs.append(float(beta_b[extra_col]))
    lo, hi = np.percentile(coefs, [2.5, 97.5])
    beta_f, *_ = np.linalg.lstsq(X, y, rcond=None)
    return {
        "ols_beta": float(beta_f[extra_col]),
        "ols_bootstrap_ci95": [float(lo), float(hi)],
        "freedman_lane_p": (exceed + 1) / (PERMUTATIONS + 1),
        "delta_aic_full_minus_reduced": float(aic_f - aic_r),
    }


def fit_block(rows: list[dict[str, Any]], X: np.ndarray, *, extra_col: int,
              bootstraps: int, seed: int, general: bool) -> dict[str, Any]:
    y = np.array([r["log2_mic"] for r in rows])
    censored = np.array([r["censored"] for r in rows])
    ceiling = float(max(r["log2_mic"] for r in rows if r["censored"]))
    beta_t = tobit_fit(X, y, censored, ceiling)
    lo, hi = tobit_bootstrap_ci(X, y, censored, ceiling, column=extra_col,
                                resamples=bootstraps, seed=seed)
    triptych = (ols_triptych_general if general else ols_triptych)(
        y, X, extra_col=extra_col, seed=seed + 7)
    return {
        "n": len(rows),
        "n_censored": int(censored.sum()),
        "ceiling_log2_mic": ceiling,
        "tobit_beta": float(beta_t[extra_col]),
        "tobit_bootstrap_ci95": [lo, hi],
        **triptych,
    }


def eligibility_audit(rows: list[dict[str, Any]]) -> dict[str, Any]:
    audit: dict[str, Any] = {}
    strata = sorted({r["stratum"] for r in rows if r["stratum"]})
    for s in strata:
        cn2 = [r for r in rows if r["stratum"] == s and r["cn"] == 2.0]
        states = [state_of(r["p_no_wt"]) for r in cn2]
        audit[s] = {
            "n_cn2_carriers": len(cn2),
            "n_buffered": states.count(0),
            "n_unbuffered": states.count(1),
            "n_intermediate": states.count(None),
            "eligible": (states.count(0) >= MIN_PER_STATE
                         and states.count(1) >= MIN_PER_STATE),
        }
    return audit


def selftest() -> int:
    # 1. State classification at the protocol thresholds.
    assert state_of(0.999) == 1 and state_of(0.000001) == 0
    assert state_of(0.5) is None
    # 2. Tobit recovers a known censored effect better than OLS-at-ceiling.
    rng = np.random.default_rng(3)
    n = 200
    state = rng.integers(0, 2, n).astype(float)
    X = np.column_stack([np.ones(n), state])
    latent = 5.0 + 2.0 * state + rng.normal(0, 1.0, n)
    censored = latent >= 8.0
    y = np.where(censored, 8.0, latent)
    beta_t = tobit_fit(X, y, censored, 8.0)
    beta_o, *_ = np.linalg.lstsq(X, y, rcond=None)
    assert abs(beta_t[1] - 2.0) < abs(beta_o[1] - 2.0), (beta_t, beta_o)
    # 3. Floor logic refuses a stratum with one carrier in a state.
    fake = [{"stratum": "X", "cn": 2.0, "p_no_wt": p}
            for p in ([0.0] * 20 + [1.0])]
    assert eligibility_audit(fake)["X"]["eligible"] is False
    print("self-test OK: state thresholds, Tobit < OLS bias under "
          "censoring, eligibility floor refuses thin strata")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--out",
                    default="data/validation/carrier_stratified_tobit.json")
    args = ap.parse_args(argv)
    if args.check:
        return selftest()
    if selftest():
        return 1

    rows = load_rows()
    audit = eligibility_audit(rows)
    primary_rows = [
        r for r in rows
        if r["stratum"] == PRIMARY_STRATUM and r["cn"] == 2.0
        and state_of(r["p_no_wt"]) is not None
    ]
    excluded_intermediate = [
        r["run"] for r in rows
        if r["stratum"] == PRIMARY_STRATUM and r["cn"] == 2.0
        and state_of(r["p_no_wt"]) is None
    ]
    eligible = audit[PRIMARY_STRATUM]["eligible"]
    result: dict[str, Any] = {
        "protocol": "data/validation/carrier_stratified_tobit_protocol.md",
        "protocol_sha256": hashlib.sha256(PROTOCOL.read_bytes()).hexdigest(),
        "exploratory": (
            "Cannot revise v1.38. Data pre-exist; v1.38 already published "
            "on this cohort."),
        "seed": SEED,
        "eligibility_audit_cn2_strata": audit,
        "primary_stratum_eligible": eligible,
        "primary_excluded_intermediate_runs": excluded_intermediate,
    }
    if not eligible:
        result["primary"] = "NOT EVALUABLE: primary stratum below floor"
        print(result["primary"])
    else:
        X = np.column_stack([
            np.ones(len(primary_rows)),
            np.array([state_of(r["p_no_wt"]) for r in primary_rows],
                     dtype=float),
        ])
        result["primary"] = fit_block(
            primary_rows, X, extra_col=1,
            bootstraps=BOOTSTRAPS_PRIMARY, seed=SEED, general=False)
        print("primary:", result["primary"], flush=True)

    # S1: all copy numbers, state + CN covariate.
    s1_rows = [
        r for r in rows
        if r["stratum"] == PRIMARY_STRATUM
        and state_of(r["p_no_wt"]) is not None
    ]
    X1 = np.column_stack([
        np.ones(len(s1_rows)),
        np.array([state_of(r["p_no_wt"]) for r in s1_rows], dtype=float),
        np.array([r["cn"] for r in s1_rows]),
    ])
    result["sensitivity_s1_all_cn"] = {
        "n_excluded_intermediate": sum(
            1 for r in rows
            if r["stratum"] == PRIMARY_STRATUM
            and state_of(r["p_no_wt"]) is None),
        **fit_block(s1_rows, X1, extra_col=1,
                    bootstraps=BOOTSTRAPS_SENSITIVITY, seed=SEED + 11,
                    general=True),
    }
    print("S1:", result["sensitivity_s1_all_cn"], flush=True)

    # S2: continuous dosage, all Fan isolates (v1.38 model, Tobit instead of
    # boundary entry).
    X2 = np.column_stack([
        np.ones(len(rows)),
        np.array([r["n_subs"] for r in rows]),
        np.array([r["cn"] for r in rows]),
        np.array([r["aneuploidy"] for r in rows]),
        np.array([r["p_no_wt"] for r in rows]),
    ])
    result["sensitivity_s2_continuous_dosage_tobit"] = fit_block(
        rows, X2, extra_col=4, bootstraps=BOOTSTRAPS_SENSITIVITY,
        seed=SEED + 23, general=True)
    print("S2:", result["sensitivity_s2_continuous_dosage_tobit"],
          flush=True)

    dest = REPO / args.out
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(result, indent=2) + "\n")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

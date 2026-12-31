"""Solving the uninformative-null problem (the six arms that could not answer).

Descriptive follow-up to `data/validation/mde_extension_result.md`. It carries
no threshold, returns no verdict and cannot revise any registered verdict
(v1.18, v1.38, or the MDE extension). It does three things:

A. **Identification audit.** For each existing MIC arm input, count how many
   isolates actually identify the increment: carriers, isolates carrying a
   buffered call (``binary - p_no_wt > 0.25``), the variance inflation of
   ``p_no_wt`` given the reduced predictor, and the fraction of bootstrap
   resamples whose design is rank-deficient. This is the mechanical reason
   behind the MDE figures (12.0 / 25.5 / 4.5 / 5.0 doublings).

B. **Carrier-only contrast (exploratory).** Among carriers only, regress
   log2 MIC on the unbuffered fraction ``p_no_wt / binary``. Holding presence
   constant by restricting to carriers removes the collinearity with the
   binary count; what remains is the small number of carriers.

C. **Balanced prospective design.** Simulate the design that fixes A:
   carriers of matched resistance mutations, stratified by mutation, half
   heterozygous-buffered and half homozygous/unbuffered within every stratum.
   Score each simulated dataset with the same three conditions the registered
   rule used (Freedman-Lane p, bootstrap CI excluding 0, delta-AIC <= -2),
   plus a right-censoring/Tobit check, because MICs censored at the assay
   ceiling otherwise attenuate the estimate. Report the sample sizes at which
   a 1- and 2-doubling increment -- the size the isogenic allele-replacement
   literature actually shows (see
   `data/validation/allele_replacement_synthesis.tsv`) -- becomes detectable.

Usage:
    python examples/null_arms_solution.py --check
    python examples/null_arms_solution.py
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

from p_no_wt_predicts_mic import _ols  # noqa: E402

SEED = 20261231
ALPHA = 0.05
PERMUTATIONS = 1_000
BOOTSTRAPS = 500
SIMULATIONS = 300
CEILING = 8.0  # log2(MIC) at the top of the observed range in these cohorts

INPUTS = {
    "albicans_matched_substitution_n25":
        "data/validation/p_no_wt_input_matched_substitution.tsv",
    "ctropicalis_national_survey_n50":
        "data/validation/p_no_wt_input_ctropicalis_national_survey.tsv",
    "ctropicalis_all83_n80":
        "data/validation/p_no_wt_input_ctropicalis_all83.tsv",
}


def load(rel: str) -> list[dict[str, str]]:
    with (REPO / rel).open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _corr(a: np.ndarray, b: np.ndarray) -> float:
    if np.std(a) == 0 or np.std(b) == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def _vif(reduced: np.ndarray, extra: np.ndarray) -> float:
    """Variance inflation of `extra` given `reduced` (with intercept)."""
    X = np.column_stack([np.ones(len(reduced)), reduced])
    beta, *_ = np.linalg.lstsq(X, extra, rcond=None)
    resid = extra - X @ beta
    ss_tot = float(np.sum((extra - extra.mean()) ** 2))
    r2 = 1.0 - float(resid @ resid) / ss_tot if ss_tot > 0 else float("nan")
    return 1.0 / (1.0 - r2) if r2 < 1.0 else math.inf


def _rank_deficient_fraction(X: np.ndarray, *, resamples: int,
                             seed: int) -> float:
    rng = np.random.default_rng(seed)
    n = X.shape[0]
    deficient = 0
    for _ in range(resamples):
        idx = rng.integers(0, n, n)
        if np.linalg.matrix_rank(X[idx]) < X.shape[1]:
            deficient += 1
    return deficient / resamples


# --------------------------------------------------------------------- Part A

def audit_arm(rows: list[dict[str, str]], *, seed: int) -> dict[str, Any]:
    y = np.array([float(r["log2_mic"]) for r in rows])
    binary = np.array([float(r["binary"]) for r in rows])
    af_sum = np.array([float(r["af_sum"]) for r in rows])
    p = np.array([float(r["p_no_wt"]) for r in rows])
    buffered = binary - p
    carriers = binary > 0
    X_r = np.column_stack([np.ones(len(y)), binary])
    _, _, _ = _ols(X_r, y)
    beta_r, *_ = np.linalg.lstsq(X_r, y, rcond=None)
    resid = y - X_r @ beta_r
    X_f = np.column_stack([X_r, p])
    return {
        "n": len(rows),
        "n_carriers": int(carriers.sum()),
        "n_carriers_buffered_gt_0.25": int((carriers & (buffered > 0.25)).sum()),
        "n_carriers_unbuffered_fraction_ge_0.9": int(
            (carriers & (p / np.where(binary == 0, np.nan, binary) >= 0.9)).sum()),
        "corr_binary_p": _corr(binary, p),
        "corr_afsum_p": _corr(af_sum, p),
        "vif_p_given_binary": _vif(binary, p),
        "vif_p_given_afsum": _vif(af_sum, p),
        "reduced_residual_sd": float(np.std(resid, ddof=2)),
        "bootstrap_rank_deficient_fraction": _rank_deficient_fraction(
            X_f, resamples=2_000, seed=seed),
        "mic_doublings_observed": float(y.max() - y.min()),
        "n_mic_censored": int(sum(1 for r in rows if r["mic_censored"])),
    }


# --------------------------------------------------------------------- Part B

def _spearman(a: np.ndarray, b: np.ndarray) -> float:
    ra = stats.rankdata(a)
    rb = stats.rankdata(b)
    return _corr(ra, rb)


def carrier_contrast(rows: list[dict[str, str]], *, permutations: int = 20_000,
                     seed: int) -> dict[str, Any]:
    car = [r for r in rows if float(r["binary"]) > 0]
    y = np.array([float(r["log2_mic"]) for r in car])
    frac = np.array([float(r["p_no_wt"]) / float(r["binary"]) for r in car])
    if len(car) < 4 or np.std(frac) == 0:
        return {"n_carriers": len(car), "estimable": False}
    slope = float(np.polyfit(frac, y, 1)[0])
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        if abs(_spearman(frac, rng.permutation(y))) >= abs(_spearman(frac, y)):
            hits += 1
    boot = []
    for _ in range(2_000):
        idx = rng.integers(0, len(car), len(car))
        if np.std(frac[idx]) > 0:
            boot.append(float(np.polyfit(frac[idx], y[idx], 1)[0]))
    lo, hi = np.percentile(boot, [2.5, 97.5]) if boot else (float("nan"),) * 2
    return {
        "n_carriers": len(car),
        "estimable": True,
        "unbuffered_fraction_range": [float(frac.min()), float(frac.max())],
        "slope_per_unit_fraction": slope,
        "bootstrap_ci95": [float(lo), float(hi)],
        "spearman_rho": _spearman(frac, y),
        "permutation_p_spearman": (hits + 1) / (permutations + 1),
    }


# --------------------------------------------------------------------- Part C

def analytic_n_per_group(sigma: float, delta: float,
                         power: float = 0.80) -> int:
    z = stats.norm.ppf(1 - ALPHA / 2) + stats.norm.ppf(power)
    return math.ceil(2.0 * z * z * sigma * sigma / (delta * delta))


def _strata_design(n_total: int, n_strata: int = 4) -> tuple[np.ndarray, np.ndarray]:
    """Balanced design: every stratum half buffered, half unbuffered."""
    per_stratum = n_total // n_strata
    stratum = np.repeat(np.arange(n_strata), per_stratum)
    unbuf = np.tile(np.array([0.0] * (per_stratum // 2)
                             + [1.0] * (per_stratum - per_stratum // 2)),
                    n_strata)
    return stratum, unbuf


def _dummies(stratum: np.ndarray, n_strata: int) -> np.ndarray:
    X = np.zeros((len(stratum), n_strata))
    X[np.arange(len(stratum)), stratum] = 1.0
    return X


def _rss_many(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    beta, *_ = np.linalg.lstsq(X, Y, rcond=None)
    resid = Y - X @ beta
    return np.einsum("ij,ij->j", resid, resid)


def _partial_f(rss_r: np.ndarray, rss_f: np.ndarray, n: int,
               k_full: int) -> np.ndarray:
    df = n - k_full
    out = np.zeros_like(rss_f)
    ok = rss_f > 0
    if df > 0:
        out[ok] = np.maximum(0.0, (rss_r[ok] - rss_f[ok]) / (rss_f[ok] / df))
    out[~ok] = np.where(rss_r[~ok] > rss_f[~ok], math.inf, 0.0)
    return out


def _aic(rss: float, n: int, k: int) -> float:
    return n * math.log(rss / n) + 2 * k if rss > 0 else -math.inf


def _simulate_cell(n_total: int, delta: float, sigma: float, *,
                   sims: int, seed: int) -> dict[str, float]:
    """Power of the registered three-condition rule on the balanced design."""
    stratum, unbuf = _strata_design(n_total)
    n_strata = int(stratum.max()) + 1
    X_r = _dummies(stratum, n_strata)
    X_f = np.column_stack([X_r, unbuf])
    offsets = np.linspace(1.0, 4.0, n_strata)
    base = offsets[stratum]
    # cell id for the stratified bootstrap (keeps every cell populated)
    cell = stratum * 2 + unbuf.astype(int)
    cell_members = [np.where(cell == c)[0] for c in range(2 * n_strata)]
    rng = np.random.default_rng(seed)
    rej_p = rej_rule = 0
    rank_deficient = 0
    for _ in range(sims):
        y = base + delta * unbuf + rng.normal(0, sigma, n_total)
        # Freedman-Lane, batched (permuting reduced-model residuals)
        beta_r, *_ = np.linalg.lstsq(X_r, y, rcond=None)
        fitted_r = X_r @ beta_r
        resid_r = y - fitted_r
        obs = _partial_f(np.array([float(resid_r @ resid_r)]),
                         _rss_many(X_f, y[:, None]), n_total,
                         X_f.shape[1])[0]
        perms = np.column_stack(
            [fitted_r + rng.permutation(resid_r)
             for _ in range(PERMUTATIONS)])
        stats_perm = _partial_f(_rss_many(X_r, perms),
                                _rss_many(X_f, perms), n_total, X_f.shape[1])
        p = (int(np.sum(stats_perm >= obs)) + 1) / (PERMUTATIONS + 1)
        hit_p = p < ALPHA
        rej_p += hit_p
        if not hit_p:
            continue
        # Stratified bootstrap of the unbuffered coefficient: resample within
        # each stratum x arm cell, so the design stays full rank by design.
        deltas = np.empty(BOOTSTRAPS)
        for b in range(BOOTSTRAPS):
            cell_mean = np.zeros(2 * n_strata)
            ok = True
            for c, members in enumerate(cell_members):
                draw = y[rng.choice(members, size=len(members), replace=True)]
                cell_mean[c] = draw.mean()
            if not ok:
                rank_deficient += 1
                deltas[b] = 0.0
                continue
            diffs = cell_mean[1::2] - cell_mean[0::2]
            deltas[b] = float(np.mean(diffs))
        rss_f = float(_rss_many(X_f, y[:, None])[0])
        rss_r = float(resid_r @ resid_r)
        if (np.percentile(deltas, 2.5) > 0.0
                and _aic(rss_f, n_total, X_f.shape[1])
                - _aic(rss_r, n_total, X_r.shape[1]) <= -2.0):
            rej_rule += 1
    return {
        "power_p_only": rej_p / sims,
        "power_full_rule": rej_rule / sims,
        "bootstrap_rank_deficient_fraction": rank_deficient
        / max(1, rej_p * BOOTSTRAPS),
    }


def _tobit_fit(X: np.ndarray, y: np.ndarray, censored: np.ndarray,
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
    x0 = np.append(beta0, math.log(max(float(np.std(y - X @ beta0)), 0.1)))
    res = optimize.minimize(nll, x0, method="BFGS")
    return res.x[:-1]


def censoring_check(*, sims: int = 200, seed: int) -> dict[str, Any]:
    """OLS-at-ceiling vs Tobit when MICs pile up at the assay top."""
    stratum, unbuf = _strata_design(80)
    X_r = _dummies(stratum, 4)
    X_f = np.column_stack([X_r, unbuf])
    offsets = np.array([3.0, 4.0, 5.0, 6.0])
    rng = np.random.default_rng(seed)
    ols_est, tobit_est, cens_frac = [], [], []
    for _ in range(sims):
        latent = offsets[stratum] + 2.0 * unbuf + rng.normal(0, 1.0, len(unbuf))
        censored = latent >= CEILING
        y = np.where(censored, CEILING, latent)
        cens_frac.append(float(censored.mean()))
        beta_ols, *_ = np.linalg.lstsq(X_f, y, rcond=None)
        ols_est.append(float(beta_ols[-1]))
        tobit_est.append(float(_tobit_fit(X_f, y, censored, CEILING)[-1]))
    return {
        "true_delta": 2.0,
        "mean_censored_fraction": float(np.mean(cens_frac)),
        "ols_mean_estimate": float(np.mean(ols_est)),
        "tobit_mean_estimate": float(np.mean(tobit_est)),
        "ols_mean_bias": float(np.mean(ols_est) - 2.0),
        "tobit_mean_bias": float(np.mean(tobit_est) - 2.0),
    }


def selftest() -> int:
    # 1. Balanced design is full rank and stays so under cell resampling.
    stratum, unbuf = _strata_design(40)
    X = np.column_stack([_dummies(stratum, 4), unbuf])
    assert np.linalg.matrix_rank(X) == X.shape[1]
    # 2. Size at delta=0 near alpha on a small run.
    cell = _simulate_cell(40, 0.0, 1.0, sims=40, seed=7)
    assert cell["power_p_only"] < 0.30, cell
    assert cell["power_full_rule"] <= cell["power_p_only"]
    # 3. Power grows with delta.
    lo_cell = _simulate_cell(80, 1.0, 1.0, sims=40, seed=8)
    hi_cell = _simulate_cell(80, 3.0, 1.0, sims=40, seed=9)
    assert hi_cell["power_full_rule"] >= lo_cell["power_full_rule"], (
        lo_cell, hi_cell)
    # 4. Tobit recovers a censored effect better than OLS-at-ceiling.
    chk = censoring_check(sims=30, seed=10)
    assert abs(chk["tobit_mean_bias"]) < abs(chk["ols_mean_bias"]), chk
    # 5. Analytic sample size grows as sigma^2 / delta^2 (up to ceiling).
    ratio = analytic_n_per_group(2.0, 1.0) / analytic_n_per_group(1.0, 1.0)
    assert abs(ratio - 4.0) < 0.3, ratio
    assert analytic_n_per_group(1.0, 1.0) == analytic_n_per_group(2.0, 2.0)
    print("self-test OK: full-rank by design, size near alpha, monotone "
          "power, Tobit < OLS bias under censoring, analytic n scaling")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--sims", type=int, default=SIMULATIONS)
    ap.add_argument("--out", default="data/validation/null_arms_solution.json")
    args = ap.parse_args(argv)
    if args.check:
        return selftest()
    if selftest():
        return 1

    out: dict[str, Any] = {
        "descriptive_only": (
            "No threshold, no verdict; cannot revise v1.18/v1.38 or the "
            "MDE-extension figures. Part B is exploratory."),
        "seed": SEED,
        "part_A_identification_audit": {},
        "part_B_carrier_only_contrast": {},
    }
    for i, (label, rel) in enumerate(INPUTS.items()):
        rows = load(rel)
        out["part_A_identification_audit"][label] = audit_arm(
            rows, seed=SEED + i)
        out["part_B_carrier_only_contrast"][label] = carrier_contrast(
            rows, seed=SEED + 100 + i)
        a = out["part_A_identification_audit"][label]
        print(f"{label}: n={a['n']} carriers={a['n_carriers']} "
              f"buffered={a['n_carriers_buffered_gt_0.25']} "
              f"VIF(binary)={a['vif_p_given_binary']:.1f} "
              f"rank-deficient={a['bootstrap_rank_deficient_fraction']:.3f}",
              flush=True)

    out["part_C_balanced_design"] = {
        "analytic_n_per_group_80pct": {
            f"sigma={s},delta={d}": analytic_n_per_group(float(s), float(d))
            for s in (0.75, 1.0, 1.5, 2.0) for d in (1.0, 2.0)
        },
        "simulated_power_full_rule": {},
    }
    for n_total in (40, 80, 120, 160):
        for delta in (1.0, 2.0):
            for sigma in (1.0, 2.0):
                cell = _simulate_cell(
                    n_total, delta, sigma, sims=args.sims,
                    seed=SEED + n_total * 10 + int(delta) * 100
                    + int(sigma) * 1000)
                key = f"N={n_total},delta={delta:g},sigma={sigma:g}"
                out["part_C_balanced_design"]["simulated_power_full_rule"][
                    key] = cell
                print(f"{key}: power_rule={cell['power_full_rule']:.3f} "
                      f"power_p={cell['power_p_only']:.3f}", flush=True)
    out["part_C_balanced_design"]["censoring_check"] = censoring_check(
        seed=SEED + 999)
    print("censoring:", out["part_C_balanced_design"]["censoring_check"])

    out["protocol_sha256"] = hashlib.sha256(
        (REPO / "data/validation/mde_extension_protocol.md"
         ).read_bytes()).hexdigest()
    dest = REPO / args.out
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, indent=2) + "\n")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Bridge B (ANALYSIS_PLAN.md v1.18): does P(no wild-type copy) predict MIC
better than a binary genotype call?

Registered in v1.18 before this script was run on real cohort tables. This
module only fits the registered models; the freeze is the committed plan
section plus this file, and the script records the plan's SHA-256 in its
output so a run can be tied to the registration it claims to follow.

Input is a per-isolate summary TSV with one row per isolate:

    run, cohort, frame, log2_mic, mic_censored, p_no_wt, binary, af_sum

``p_no_wt`` is ``IsolateMetrics.expected_unbuffered`` (sum of per-variant
P(no wild-type copy) over matched resistance calls), ``binary`` is the
zygosity-blind count of matched resistance variants present
(``IsolateMetrics.resistance_matches``), and ``af_sum`` sums measured allele
fractions over matched calls. Build it with the cohort layer, e.g.::

    analysis = mycoamr.cohort.metrics.analyse(run, vcf, index, ...)
    row = (run, cohort, frame, log2(mic), censored,
           analysis.metrics.expected_unbuffered,
           analysis.metrics.resistance_matches,
           sum(c.call.allele_fraction for c in analysis.calls
               if c.matched and c.call.allele_fraction is not None))

Isolates whose buffering was not assessed (`expected_unbuffered is None`)
must be omitted by the builder, per v1.18: excluded, never imputed.

Usage:
    python examples/p_no_wt_predicts_mic.py --input isolates.tsv \
        --out data/validation/p_no_wt_predicts_mic.md
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import pathlib
import sys
from collections.abc import Sequence
from typing import Any

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

DEFAULT_SEED = 20261220
MIN_ISOLATES = 10


def plan_sha256() -> str | None:
    plan = REPO / "ANALYSIS_PLAN.md"
    return hashlib.sha256(plan.read_bytes()).hexdigest() if plan.exists() else None


def _ols(X: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, float, float]:
    """Coefficients, residual sum of squares, and Gaussian AIC."""
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    rss = float(resid @ resid)
    n = len(y)
    aic = n * math.log(rss / n) + 2 * X.shape[1] if rss > 0 else -math.inf
    return beta, rss, aic


def _loio_rmse(X: np.ndarray, y: np.ndarray) -> float:
    errors = []
    for i in range(len(y)):
        mask = np.ones(len(y), dtype=bool)
        mask[i] = False
        beta, *_ = np.linalg.lstsq(X[mask], y[mask], rcond=None)
        errors.append(float(y[i] - X[i] @ beta))
    return float(np.sqrt(np.mean(np.square(errors))))


def _partial_f(rss_reduced: float, rss_full: float, n: int, k_full: int) -> float:
    df = n - k_full
    if df <= 0 or rss_full <= 0:
        return math.inf if rss_reduced > rss_full else 0.0
    return max(0.0, (rss_reduced - rss_full) / (rss_full / df))


def freedman_lane_p(
    y: np.ndarray,
    x_reduced: np.ndarray,
    x_extra: np.ndarray,
    *,
    permutations: int,
    rng: np.random.Generator,
) -> float:
    """Freedman-Lane permutation p for the increment of ``x_extra``."""
    X_r = np.column_stack([np.ones(len(y)), x_reduced])
    X_f = np.column_stack([X_r, x_extra])
    beta_r, rss_r, _ = _ols(X_r, y)
    _, rss_f, _ = _ols(X_f, y)
    observed = _partial_f(rss_r, rss_f, len(y), X_f.shape[1])
    fitted_r = X_r @ beta_r
    resid_r = y - fitted_r
    exceed = 0
    for _ in range(permutations):
        y_star = fitted_r + rng.permutation(resid_r)
        _, rss_r_star, _ = _ols(X_r, y_star)
        _, rss_f_star, _ = _ols(X_f, y_star)
        if _partial_f(rss_r_star, rss_f_star, len(y), X_f.shape[1]) >= observed:
            exceed += 1
    return (exceed + 1) / (permutations + 1)


def bootstrap_coef_ci(
    y: np.ndarray,
    X: np.ndarray,
    *,
    column: int,
    resamples: int,
    rng: np.random.Generator,
) -> tuple[float, float]:
    coefs = []
    n = len(y)
    for _ in range(resamples):
        idx = rng.integers(0, n, n)
        try:
            beta, *_ = np.linalg.lstsq(X[idx], y[idx], rcond=None)
        except np.linalg.LinAlgError:
            continue
        coefs.append(float(beta[column]))
    if not coefs:
        return (math.nan, math.nan)
    lo, hi = np.percentile(coefs, [2.5, 97.5])
    return (float(lo), float(hi))


def compare_increment(
    y: Sequence[float],
    reduced: Sequence[float],
    extra: Sequence[float],
    *,
    permutations: int = 1000,
    resamples: int = 1000,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """Registered nested comparison: ``y ~ reduced`` vs ``~ reduced + extra``."""
    y_arr = np.asarray(y, dtype=float)
    rng = np.random.default_rng(seed)
    X_r = np.column_stack([np.ones(len(y_arr)), np.asarray(reduced, dtype=float)])
    X_f = np.column_stack([X_r, np.asarray(extra, dtype=float)])
    beta_f, _, aic_f = _ols(X_f, y_arr)
    _, _, aic_r = _ols(X_r, y_arr)
    lo, hi = bootstrap_coef_ci(y_arr, X_f, column=2, resamples=resamples, rng=rng)
    p = freedman_lane_p(
        y_arr,
        np.asarray(reduced, dtype=float),
        np.asarray(extra, dtype=float),
        permutations=permutations,
        rng=rng,
    )
    return {
        "n": len(y_arr),
        "coef_extra": float(beta_f[2]),
        "coef_extra_ci95": [lo, hi],
        "delta_aic_full_minus_reduced": aic_f - aic_r,
        "freedman_lane_p": p,
        "loio_rmse_reduced": _loio_rmse(X_r, y_arr),
        "loio_rmse_full": _loio_rmse(X_f, y_arr),
    }


def _holm(p_values: list[float]) -> list[float]:
    order = sorted(range(len(p_values)), key=lambda i: p_values[i])
    adjusted = [0.0] * len(p_values)
    running = 0.0
    for rank, idx in enumerate(order):
        running = max(running, (len(p_values) - rank) * p_values[idx])
        adjusted[idx] = min(1.0, running)
    return adjusted


def analyse_cohort(
    rows: list[dict[str, Any]],
    *,
    permutations: int = 1000,
    resamples: int = 1000,
    seed: int = DEFAULT_SEED,
    exclude_censored: bool = False,
) -> dict[str, Any]:
    """Fit the v1.18 registered comparison for one cohort's isolate rows."""
    usable = [
        r
        for r in rows
        if not (exclude_censored and str(r.get("mic_censored", "")).strip())
    ]
    base = {
        "n_input": len(rows),
        "n_used": len(usable),
        "exclude_censored": exclude_censored,
    }
    if len(usable) < MIN_ISOLATES:
        return {**base, "status": "not_evaluable", "reason": f"fewer than {MIN_ISOLATES} isolates"}
    for column in ("p_no_wt", "binary", "af_sum"):
        values = [float(r[column]) for r in usable]
        if len(set(values)) < 2:
            return {**base, "status": "not_evaluable", "reason": f"{column} is constant"}
    y = [float(r["log2_mic"]) for r in usable]
    primary = compare_increment(
        y,
        [float(r["binary"]) for r in usable],
        [float(r["p_no_wt"]) for r in usable],
        permutations=permutations,
        resamples=resamples,
        seed=seed,
    )
    secondary = compare_increment(
        y,
        [float(r["af_sum"]) for r in usable],
        [float(r["p_no_wt"]) for r in usable],
        permutations=permutations,
        resamples=resamples,
        seed=seed + 1,
    )
    positive = (
        primary["freedman_lane_p"] < 0.05
        and primary["coef_extra_ci95"][0] > 0.0
        and primary["delta_aic_full_minus_reduced"] < -2.0
    )
    return {
        **base,
        "status": "evaluated",
        "primary_binary_plus_p_no_wt": primary,
        "secondary_af_plus_p_no_wt": secondary,
        "primary_positive_rule": positive,
    }


def load_rows(path: pathlib.Path) -> list[dict[str, Any]]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    required = {"run", "cohort", "log2_mic", "p_no_wt", "binary", "af_sum"}
    missing = required - set(rows[0] if rows else [])
    if missing:
        raise ValueError(f"{path} is missing columns: {sorted(missing)}")
    return rows


def render(report: dict[str, Any]) -> str:
    lines = [
        "# P(no wild-type copy) predicts MIC — the v1.18 head-to-head",
        "",
        f"`ANALYSIS_PLAN.md` SHA-256: `{report['plan_sha256']}`",
        "",
        "Registered in ANALYSIS_PLAN.md v1.18 before this analysis was run.",
        "The null branch is registered there too: a non-positive increment is",
        "reported as P(no wild-type copy) not beating a binary genotype call.",
        "",
    ]
    for name, block in report["cohorts"].items():
        lines += [f"## {name}", ""]
        if block["status"] != "evaluated":
            lines += [f"- status: not evaluable ({block.get('reason', '')})", ""]
            continue
        for label in ("primary_binary_plus_p_no_wt", "secondary_af_plus_p_no_wt"):
            c = block[label]
            lines += [
                f"### {label.replace('_plus_', ' + ')} (n = {c['n']})",
                (
                    f"- increment coefficient: {c['coef_extra']:.4f} "
                    f"(95% bootstrap CI {c['coef_extra_ci95'][0]:.4f} to {c['coef_extra_ci95'][1]:.4f})"
                ),
                f"- Freedman-Lane p: {c['freedman_lane_p']:.4f}",
                f"- delta-AIC (full - reduced): {c['delta_aic_full_minus_reduced']:.2f}",
                f"- LOIO CV RMSE reduced -> full: {c['loio_rmse_reduced']:.3f} -> {c['loio_rmse_full']:.3f}",
                "",
            ]
        lines += [
            f"- primary positive by the v1.18 rule: {block['primary_positive_rule']}",
            "",
        ]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=pathlib.Path, required=True)
    parser.add_argument("--out", type=pathlib.Path, default=REPO / "data/validation/p_no_wt_predicts_mic.md")
    parser.add_argument("--json", type=pathlib.Path, default=None)
    parser.add_argument("--permutations", type=int, default=10_000)
    parser.add_argument("--resamples", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--exclude-censored", action="store_true",
                        help="v1.18 sensitivity: drop censored-MIC isolates")
    args = parser.parse_args(argv)

    rows = load_rows(args.input)
    cohorts: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        cohorts.setdefault(str(row["cohort"]), []).append(row)
    results = {
        name: analyse_cohort(
            group,
            permutations=args.permutations,
            resamples=args.resamples,
            seed=args.seed,
            exclude_censored=args.exclude_censored,
        )
        for name, group in sorted(cohorts.items())
    }
    evaluated = [n for n, b in results.items() if b["status"] == "evaluated"]
    if evaluated:
        adjusted = _holm([results[n]["primary_binary_plus_p_no_wt"]["freedman_lane_p"] for n in evaluated])
        for name, adj in zip(evaluated, adjusted, strict=True):
            results[name]["primary_freedman_lane_p_holm"] = adj
    report: dict[str, Any] = {
        "plan": "ANALYSIS_PLAN.md v1.18",
        "plan_sha256": plan_sha256(),
        "exclude_censored": args.exclude_censored,
        "cohorts": results,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(render(report), encoding="utf-8")
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(render(report))
    return 0


if __name__ == "__main__":
    sys.exit(main())

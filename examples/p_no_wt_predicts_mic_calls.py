"""v1.19: does per-call P(no wild-type copy) explain MIC beyond the hard call?

Registered in ANALYSIS_PLAN.md v1.19 for the C. tropicalis cohort 1 primary
frame, before any C. tropicalis VCF existed. Isolate-level sums made
P(no WT) nearly redundant with the binary count whenever calls are
homozygous (v1.18, C. albicans secondary: Spearman 0.83, 92% within 0.05);
the increment is identified at the level of individual calls, where a
heterozygous call has P(no WT) below 1.

Inputs (both written by examples/build_p_no_wt_input.py):
    --calls     per-call TSV   run, gene, mutation, hard_het, af, p_no_wt_call
    --isolates  per-isolate TSV  run, ..., log2_mic (the frame's file)

Registered model, per isolate i, call j:
    reduced:  log2_mic_i ~ 1 + hard_het_ij
    full:     log2_mic_i ~ 1 + hard_het_ij + p_no_wt_call_ij
with CR1 cluster-robust standard errors by isolate (one isolate per patient
in the Keighley frame), a Freedman-Lane permutation that sign-flips reduced-
model residuals at the isolate level (within-isolate permutation preserves
cluster totals and cannot see an increment that lives between isolates,
since MIC is constant within one), an isolate bootstrap for the increment's
coefficient, and delta-AIC from the unclustered fits (stated, because AIC
ignores clustering).

Decision rule (registered): positive when Freedman-Lane p < 0.05, the
bootstrap CI excludes zero, and delta-AIC < -2. Not evaluable when fewer
than 10 isolates, fewer than 3 heterozygous calls with p < 0.95 (without
which the increment is not identified), or Spearman(hard_het, p) > 0.95.
The null branch is registered too: report that P(no WT) does not explain
MIC beyond the hard genotype call.

Usage:
    python examples/p_no_wt_predicts_mic_calls.py \
        --calls /tmp/ctp_calls.tsv --isolates /tmp/ctp_isolates.tsv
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
sys.path.insert(0, str(REPO / "src"))

DEFAULT_SEED = 20261221
MIN_ISOLATES = 10
MIN_INFORMATIVE_HET = 3
COLLINEARITY_LIMIT = 0.95


def plan_sha256() -> str | None:
    plan = REPO / "ANALYSIS_PLAN.md"
    return hashlib.sha256(plan.read_bytes()).hexdigest() if plan.exists() else None


def load_calls(path: pathlib.Path) -> list[dict[str, Any]]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    required = {"run", "hard_het", "p_no_wt_call"}
    missing = required - set(rows[0] if rows else [])
    if missing:
        raise ValueError(f"{path} is missing columns: {sorted(missing)}")
    for row in rows:
        row["hard_het"] = int(row["hard_het"])
        row["p_no_wt_call"] = float(row["p_no_wt_call"])
    return rows


def load_mic(path: pathlib.Path) -> dict[str, float]:
    with path.open(newline="") as handle:
        return {
            row["run"]: float(row["log2_mic"])
            for row in csv.DictReader(handle, delimiter="\t")
            if row.get("log2_mic")
        }


def _ols(X: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, float]:
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    return beta, float(resid @ resid)


def cluster_robust_se(
    X: np.ndarray, y: np.ndarray, groups: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Coefficients and CR1 cluster-robust standard errors."""
    n, k = X.shape
    beta, _ = _ols(X, y)
    resid = y - X @ beta
    bread = np.linalg.inv(X.T @ X)
    meat = np.zeros((k, k))
    unique = np.unique(groups)
    for group in unique:
        mask = groups == group
        score = X[mask].T @ resid[mask]
        meat += np.outer(score, score)
    n_groups = len(unique)
    correction = (n_groups / (n_groups - 1)) * ((n - 1) / (n - k))
    covariance = bread @ meat @ bread * correction
    return beta, np.sqrt(np.diag(covariance))


def _auc(scores: np.ndarray, positive: np.ndarray) -> float:
    """Mann-Whitney AUC with average ranks for ties."""
    n_pos = int(positive.sum())
    n_neg = len(positive) - n_pos
    if n_pos == 0 or n_neg == 0:
        return math.nan
    order = np.argsort(scores, kind="mergesort")
    ranks = np.empty(len(scores))
    sorted_scores = scores[order]
    i = 0
    while i < len(scores):
        j = i
        while j + 1 < len(scores) and sorted_scores[j + 1] == sorted_scores[i]:
            j += 1
        ranks[order[i : j + 1]] = (i + j) / 2 + 1
        i = j + 1
    return float((ranks[positive].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def analyse(
    calls: list[dict[str, Any]],
    mic_by_run: dict[str, float],
    *,
    permutations: int = 10_000,
    resamples: int = 10_000,
    seed: int = DEFAULT_SEED,
    resistant_log2_mic: float = 3.0,
) -> dict[str, Any]:
    rows = [r for r in calls if r["run"] in mic_by_run]
    runs = sorted({r["run"] for r in rows})
    base: dict[str, Any] = {"n_isolates": len(runs), "n_calls": len(rows)}
    if len(runs) < MIN_ISOLATES:
        return {**base, "status": "not_evaluable", "reason": f"fewer than {MIN_ISOLATES} isolates"}
    y = np.array([mic_by_run[r["run"]] for r in rows])
    hard = np.array([r["hard_het"] for r in rows], dtype=float)
    prob = np.array([r["p_no_wt_call"] for r in rows])
    groups = np.array([r["run"] for r in rows])
    informative = int(((hard == 1) & (prob < 0.95)).sum())
    from mycoamr.cohort.stats import spearman

    collinearity = spearman(hard.tolist(), prob.tolist())
    base.update(
        {
            "informative_het_calls": informative,
            "spearman_hard_vs_p": collinearity,
            "frac_calls_within_0.05": float(np.mean(np.abs(prob - hard) < 0.05)),
        }
    )
    if informative < MIN_INFORMATIVE_HET:
        return {**base, "status": "not_evaluable", "reason": "too few informative het calls"}
    if abs(collinearity) > COLLINEARITY_LIMIT:
        return {**base, "status": "not_evaluable", "reason": "predictors are collinear"}

    X_r = np.column_stack([np.ones(len(y)), hard])
    X_f = np.column_stack([X_r, prob])
    beta_f, se_f = cluster_robust_se(X_f, y, groups)
    _, rss_r = _ols(X_r, y)
    _, rss_f = _ols(X_f, y)
    n, k = X_f.shape
    delta_aic = n * math.log(rss_f / n) + 2 * k - (n * math.log(rss_r / n) + 2 * (k - 1))

    rng = np.random.default_rng(seed)
    beta_r, _ = _ols(X_r, y)
    fitted_r = X_r @ beta_r
    resid_r = y - fitted_r

    def increment_f() -> float:
        if rss_f <= 0:
            return math.inf if rss_r > rss_f else 0.0
        return max(0.0, (rss_r - rss_f) / (rss_f / (n - k)))

    observed_f = increment_f()
    exceed = 0
    unique_groups = np.unique(groups)
    # Cluster-level sign flips, not within-cluster residual permutation:
    # the outcome is constant within an isolate, so permuting residuals
    # inside one preserves every cluster's residual total and leaves the
    # between-isolate increment invisible (a real effect came back p=0.79
    # in the synthetic tests). Sign flipping whole clusters is a valid
    # randomization under symmetry and copes with unequal cluster sizes.
    group_index = {g: i for i, g in enumerate(unique_groups)}
    row_group = np.array([group_index[g] for g in groups])
    for _ in range(permutations):
        signs = rng.choice([-1.0, 1.0], size=len(unique_groups))[row_group]
        y_star = fitted_r + resid_r * signs
        _, rss_r_star = _ols(X_r, y_star)
        _, rss_f_star = _ols(X_f, y_star)
        f_star = (
            max(0.0, (rss_r_star - rss_f_star) / (rss_f_star / (n - k)))
            if rss_f_star > 0
            else 0.0
        )
        if f_star >= observed_f:
            exceed += 1
    p_perm = (exceed + 1) / (permutations + 1)

    coefs = []
    for _ in range(resamples):
        drawn = rng.choice(unique_groups, len(unique_groups))
        idx = np.concatenate([np.flatnonzero(groups == g) for g in drawn])
        try:
            beta_b, _ = _ols(X_f[idx], y[idx])
        except np.linalg.LinAlgError:
            continue
        coefs.append(beta_b[2])
    lo, hi = np.percentile(coefs, [2.5, 97.5]) if coefs else (math.nan, math.nan)

    # Secondary: AUC for resistant (fluconazole MIC >= 8 mg/L, log2 >= 3)
    # against each isolate-level score, with a paired isolate bootstrap.
    per_isolate: dict[str, dict[str, float]] = {}
    for r in rows:
        entry = per_isolate.setdefault(
            r["run"], {"p": 0.0, "count": 0.0, "af": 0.0, "n_af": 0.0}
        )
        entry["p"] += r["p_no_wt_call"]
        entry["count"] += 1
        if r.get("af"):
            entry["af"] += float(r["af"])
            entry["n_af"] += 1
    iso = sorted(per_isolate)
    label = np.array([mic_by_run[r] >= resistant_log2_mic for r in iso], dtype=bool)
    scores = {key: np.array([per_isolate[r][key] for r in iso]) for key in ("p", "count", "af")}
    aucs = {key: _auc(value, label) for key, value in scores.items()}
    diffs = []
    for _ in range(resamples):
        idx = rng.integers(0, len(iso), len(iso))
        if label[idx].all() or not label[idx].any():
            continue
        diffs.append(_auc(scores["p"][idx], label[idx]) - _auc(scores["count"][idx], label[idx]))
    d_lo, d_hi = np.percentile(diffs, [2.5, 97.5]) if diffs else (math.nan, math.nan)

    positive = p_perm < 0.05 and lo > 0.0 and delta_aic < -2.0
    return {
        **base,
        "status": "evaluated",
        "increment_coef": float(beta_f[2]),
        "increment_se_cluster": float(se_f[2]),
        "increment_ci95_bootstrap": [float(lo), float(hi)],
        "freedman_lane_p": p_perm,
        "delta_aic": float(delta_aic),
        "primary_positive_rule": bool(positive),
        "auc_secondary": {
            "n_resistant": int(label.sum()),
            "auc_p_sum": aucs["p"],
            "auc_count": aucs["count"],
            "auc_af_sum": aucs["af"],
            "auc_diff_p_minus_count_ci95": [float(d_lo), float(d_hi)],
        },
    }


def render(report: dict[str, Any]) -> str:
    lines = [
        "# Call-level P(no wild-type copy) vs the hard genotype call (v1.19)",
        "",
        f"`ANALYSIS_PLAN.md` SHA-256: `{report['plan_sha256']}`",
        "",
        "Registered in ANALYSIS_PLAN.md v1.19 for the C. tropicalis primary",
        "frame before any C. tropicalis VCF existed. The null branch is",
        "registered: a non-positive increment is reported as P(no WT) not",
        "explaining MIC beyond the hard call.",
        "",
    ]
    block = report["cohort"]
    if block["status"] != "evaluated":
        lines += [f"- status: not evaluable ({block.get('reason', '')})", ""]
        return "\n".join(lines)
    lines += [
        f"- isolates: {block['n_isolates']}, calls: {block['n_calls']}",
        (
            f"- informative het calls: {block['informative_het_calls']}; "
            f"Spearman(hard, p) = {block['spearman_hard_vs_p']:.3f}; "
            f"{block['frac_calls_within_0.05']:.0%} of calls within 0.05"
        ),
        (
            f"- increment coefficient: {block['increment_coef']:.4f} "
            f"(cluster-robust SE {block['increment_se_cluster']:.4f}; "
            f"bootstrap 95% CI {block['increment_ci95_bootstrap'][0]:.4f} "
            f"to {block['increment_ci95_bootstrap'][1]:.4f})"
        ),
        f"- Freedman-Lane p: {block['freedman_lane_p']:.4f}",
        f"- delta-AIC: {block['delta_aic']:.2f}",
        (
            f"- secondary AUC (resistant, n = {block['auc_secondary']['n_resistant']}): "
            f"P-sum {block['auc_secondary']['auc_p_sum']:.3f}, "
            f"count {block['auc_secondary']['auc_count']:.3f}, "
            f"AF-sum {block['auc_secondary']['auc_af_sum']:.3f}; "
            f"AUC(P-sum) - AUC(count) CI "
            f"{block['auc_secondary']['auc_diff_p_minus_count_ci95'][0]:.3f} to "
            f"{block['auc_secondary']['auc_diff_p_minus_count_ci95'][1]:.3f}"
        ),
        f"- primary positive by the v1.19 rule: {block['primary_positive_rule']}",
        "",
    ]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calls", type=pathlib.Path, required=True)
    parser.add_argument("--isolates", type=pathlib.Path, required=True)
    parser.add_argument("--out", type=pathlib.Path, default=REPO / "data/validation/p_no_wt_predicts_mic_calls.md")
    parser.add_argument("--json", type=pathlib.Path, default=None)
    parser.add_argument("--permutations", type=int, default=10_000)
    parser.add_argument("--resamples", type=int, default=10_000)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    args = parser.parse_args(argv)

    report: dict[str, Any] = {
        "plan": "ANALYSIS_PLAN.md v1.19",
        "plan_sha256": plan_sha256(),
        "cohort": analyse(
            load_calls(args.calls),
            load_mic(args.isolates),
            permutations=args.permutations,
            resamples=args.resamples,
            seed=args.seed,
        ),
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

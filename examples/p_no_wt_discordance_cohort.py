"""v1.23: does P(no wild-type copy) explain MIC among discordant calls?

Registered in ANALYSIS_PLAN.md v1.23 before this script was run on the cohort,
with what was known at registration disclosed there in full -- including that
the cohort's marginal MIC distribution was seen during the feasibility scan,
which makes this weaker than v1.18's or v1.19's registrations.

v1.18 and v1.19 both failed for the same structural reason from opposite
directions: a resistant-enriched cohort saturates with homozygous calls, where
P(no wild-type copy) equals the count; a survey frame is dominated by isolates
with no resistance call, where both predictors are zero. This cohort is
assembled on v1.19's own pre-existing criterion -- a heterozygous matched
resistance call with P(no WT) < 0.95 -- so that the identifying variation is
present by construction.

Because every call is heterozygous by selection, ``hard_het`` is constant and
the reduced model collapses to an intercept. v1.23 states this before the fit:
the question is not "does P(no WT) add to a hard genotype call" but "does
P(no WT) explain MIC among calls a hard genotype call cannot distinguish at
all".

Clustering is by **patient**, not isolate, because Ford's series are
within-host and serial isolates from one patient are not independent. That is
stricter than v1.19, which clusters by isolate because the Keighley frame has
one isolate per patient.

The CR1 and Freedman-Lane machinery is imported from the frozen v1.19 script
rather than reimplemented, so the two sections share one implementation.

Usage:
    python examples/p_no_wt_discordance_cohort.py \
        --calls data/validation/discordance_cohort_calls.tsv \
        --out data/validation/discordance_cohort.md \
        --json data/validation/discordance_cohort.json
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
sys.path.insert(0, str(REPO / "examples"))

from p_no_wt_predicts_mic_calls import (  # noqa: E402
    _ols,
    cluster_robust_se,
)

SEED = 20261224
MIN_ISOLATES = 10
MIN_CALLS = 3
MIN_PATIENTS = 3


def plan_sha256() -> str | None:
    plan = REPO / "ANALYSIS_PLAN.md"
    return hashlib.sha256(plan.read_bytes()).hexdigest() if plan.exists() else None


def load(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def analyse(rows: list[dict[str, str]], permutations: int, resamples: int) -> dict[str, Any]:
    runs = {r["run"] for r in rows}
    patients = {r["patient"] for r in rows}
    report: dict[str, Any] = {
        "n_calls": len(rows),
        "n_isolates": len(runs),
        "n_patients": len(patients),
    }
    if len(runs) < MIN_ISOLATES or len(rows) < MIN_CALLS or len(patients) < MIN_PATIENTS:
        report["status"] = "not_evaluable"
        report["reason"] = (
            f"{len(runs)} isolates, {len(rows)} calls, {len(patients)} patients "
            f"against minima of {MIN_ISOLATES}, {MIN_CALLS}, {MIN_PATIENTS}"
        )
        return report

    y = np.array([float(r["log2_mic"]) for r in rows], dtype=float)
    p = np.array([float(r["p_no_wt_call"]) for r in rows], dtype=float)
    groups = np.array([r["patient"] for r in rows])
    unique_groups = np.unique(groups)
    row_group = np.searchsorted(unique_groups, groups)

    # hard_het is constant by construction (v1.23 states this before the fit),
    # so the reduced model is the intercept rather than a zygosity-blind
    # comparator.
    het = np.array([float(r["hard_het"]) for r in rows], dtype=float)
    report["hard_het_constant"] = bool(np.all(het == het[0]))
    X_red = np.ones((len(rows), 1), dtype=float)
    X_full = np.column_stack([np.ones(len(rows)), p])

    beta_f, se_f = cluster_robust_se(X_full, y, groups)
    report["increment_coefficient"] = float(beta_f[-1])
    report["increment_cluster_robust_se"] = float(se_f[-1])

    # delta-AIC exactly as v1.19 computes it, from the unclustered fits.
    beta_r, rss_r = _ols(X_red, y)
    _, rss_f = _ols(X_full, y)
    n = len(rows)
    k = X_full.shape[1]
    delta_aic = (
        n * math.log(rss_f / n) + 2 * k - (n * math.log(rss_r / n) + 2 * (k - 1))
    )
    report["delta_aic_full_minus_reduced"] = float(delta_aic)

    # Cluster-level sign flips at the PATIENT level, v1.19's procedure with the
    # stricter grouping: MIC is constant within an isolate and within a
    # patient's series, so permuting residuals inside a cluster preserves its
    # total and cannot see an increment living between clusters.
    rng = np.random.default_rng(SEED)
    fitted_r = X_red @ beta_r
    resid_r = y - fitted_r
    observed = abs(float(beta_f[-1]))
    exceed = 0
    for _ in range(permutations):
        signs = rng.choice([-1.0, 1.0], size=len(unique_groups))[row_group]
        y_star = fitted_r + resid_r * signs
        b_star, _ = _ols(X_full, y_star)
        if abs(float(b_star[-1])) >= observed:
            exceed += 1
    report["freedman_lane_p"] = float((exceed + 1) / (permutations + 1))

    # Patient bootstrap for the increment's CI.
    draws: list[float] = []
    for _ in range(resamples):
        drawn = rng.choice(unique_groups, len(unique_groups))
        idx = np.concatenate([np.flatnonzero(groups == g) for g in drawn])
        if np.ptp(p[idx]) == 0:
            continue
        b, _ = _ols(np.column_stack([np.ones(len(idx)), p[idx]]), y[idx])
        draws.append(float(b[-1]))
    if draws:
        lo, hi = np.percentile(draws, [2.5, 97.5])
        report["increment_ci95"] = [float(lo), float(hi)]
        report["n_bootstrap_draws"] = len(draws)
    else:
        report["increment_ci95"] = None
        report["n_bootstrap_draws"] = 0

    ci = report.get("increment_ci95")
    # v1.19's rule verbatim: p < 0.05, a strictly positive lower bound, and
    # delta-AIC < -2.
    report["positive_by_rule"] = bool(
        report["freedman_lane_p"] < 0.05
        and ci is not None
        and ci[0] > 0.0
        and delta_aic < -2.0
    )
    report["status"] = "evaluated"
    return report


def render(report: dict[str, Any]) -> str:
    c = report["cohort"]
    lines = [
        "# v1.23: P(no wild-type copy) among discordant calls",
        "",
        f"Plan: {report['plan']} (SHA-256 {report['plan_sha256']})",
        "",
        "Registered before this fit. The cohort's marginal MIC distribution was",
        "seen during the feasibility scan that motivated the section, which is",
        "disclosed in the plan and makes this weaker than a blind registration.",
        "",
        f"- calls: {c['n_calls']}, isolates: {c['n_isolates']}, patients: {c['n_patients']}",
    ]
    if c.get("status") != "evaluated":
        lines += ["", f"**Not evaluable**: {c.get('reason')}"]
        return "\n".join(lines) + "\n"
    ci = c.get("increment_ci95")
    lines += [
        f"- hard_het constant by construction: {c.get('hard_het_constant')}",
        (
            f"- increment coefficient: {c['increment_coefficient']:.4f} "
            f"(cluster-robust SE {c['increment_cluster_robust_se']:.4f})"
        ),
        "- patient-bootstrap 95% CI: "
        + ("none" if ci is None else f"{ci[0]:.4f} to {ci[1]:.4f}"),
        f"- Freedman-Lane p (patient sign-flip): {c['freedman_lane_p']:.4f}",
        f"- delta-AIC (full - reduced): {c['delta_aic_full_minus_reduced']:+.2f}",
        "",
        f"**Positive by the v1.23 rule: {c['positive_by_rule']}**",
        "",
        "The rule requires all three: p < 0.05, a CI excluding zero, and",
        "delta-AIC < -2. A non-positive result is reported as the registered",
        "null branch, not reinterpreted.",
    ]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--calls", type=pathlib.Path, required=True)
    ap.add_argument("--out", type=pathlib.Path, required=True)
    ap.add_argument("--json", type=pathlib.Path)
    ap.add_argument("--permutations", type=int, default=10000)
    ap.add_argument("--resamples", type=int, default=10000)
    args = ap.parse_args(argv)

    rows = load(args.calls)
    if not rows:
        raise SystemExit("no call rows")
    report = {
        "plan": "ANALYSIS_PLAN.md v1.23",
        "plan_sha256": plan_sha256(),
        "seed": SEED,
        "clustering": "patient",
        "cohort": analyse(rows, args.permutations, args.resamples),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(render(report), encoding="utf-8")
    if args.json:
        args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(render(report))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

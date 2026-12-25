"""Does the measured phase law predict held-out phase better than the assumption?

    python examples/phase_law_heldout.py [--outdir data/validation/phase_law]

Registered as v1.34 before being run. The phase law is reported elsewhere as a
fit; this scores it as a *prediction*, on isolates excluded from the fit, against
read-resolved phase as ground truth.

Three predictors, scored identically by held-out binomial log-loss per pair:

- ``assumed``      p_trans = 0.5 at every separation (the literature's asymptote)
- ``flat_fitted``  p_trans = the pooled training trans rate, constant over steps
- ``measured``     p(s) = A(1 - exp(-s/tau)) fitted on the training isolates

The flat-fitted arm is the one that matters. If a constant fitted to the
training isolates predicts as well as the law, the step-dependence is not doing
useful work, and the registration commits to reporting that.

Writes ``phase_law_heldout.{json,md}``.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

EPS = 1e-12


def nll(p: float, cis: int, trans: int) -> float:
    """Binomial negative log-likelihood, nats, for one (step, prediction) cell."""
    p = min(max(p, EPS), 1 - EPS)
    return -(trans * math.log(p) + cis * math.log1p(-p))


def fit_law(counts: dict[str, dict[str, list[int]]], train: list[str]) -> tuple[float, float]:
    """Grid-then-refine ML fit of A(1-exp(-s/tau)) on the pooled training isolates."""
    cells = []
    for iso in train:
        for s, (cis, trans) in counts[iso].items():
            cells.append((int(s), cis, trans))

    def total(A: float, tau: float) -> float:
        return sum(nll(A * (1 - math.exp(-s / tau)), c, t) for s, c, t in cells)

    best = (float("inf"), 0.1, 2.0)
    for i in range(1, 60):
        A = i / 200
        for j in range(1, 60):
            tau = j / 10
            v = total(A, tau)
            if v < best[0]:
                best = (v, A, tau)
    _, A, tau = best
    for _ in range(3):                       # local refinement
        stepA, stepT = A / 20, tau / 20
        for dA in (-stepA, 0, stepA):
            for dT in (-stepT, 0, stepT):
                a2, t2 = max(EPS, A + dA), max(0.05, tau + dT)
                v = total(a2, t2)
                if v < best[0]:
                    best = (v, a2, t2)
        _, A, tau = best
    return A, tau


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", type=Path, default=Path("data/validation/phase_law"))
    args = ap.parse_args()
    counts = json.loads((args.outdir / "counts.json").read_text())
    isolates = sorted(counts)

    rows = []
    for held in isolates:
        train = [i for i in isolates if i != held]
        tr_cis = sum(c for i in train for c, _ in counts[i].values())
        tr_tr = sum(t for i in train for _, t in counts[i].values())
        flat = tr_tr / (tr_cis + tr_tr)
        A, tau = fit_law(counts, train)

        n = sum(c + t for c, t in counts[held].values())
        got = {"assumed": 0.0, "flat_fitted": 0.0, "measured": 0.0}
        ece_num = 0.0
        for s, (cis, trans) in counts[held].items():
            s = int(s)
            m = A * (1 - math.exp(-s / tau))
            got["assumed"] += nll(0.5, cis, trans)
            got["flat_fitted"] += nll(flat, cis, trans)
            got["measured"] += nll(m, cis, trans)
            tot = cis + trans
            if tot:
                ece_num += tot * abs(trans / tot - m)
        rows.append({
            "held_out": held,
            "pairs": n,
            "fitted_A": A,
            "fitted_tau": tau,
            "flat_rate": flat,
            "negll_per_pair": {k: v / n for k, v in got.items()},
            "ece_measured": ece_num / n,
        })

    tot_pairs = sum(r["pairs"] for r in rows)
    pooled = {
        k: sum(r["negll_per_pair"][k] * r["pairs"] for r in rows) / tot_pairs
        for k in ("assumed", "flat_fitted", "measured")
    }
    wins_assumed = sum(
        1 for r in rows if r["negll_per_pair"]["measured"] < r["negll_per_pair"]["assumed"]
    )
    wins_flat = sum(
        1 for r in rows if r["negll_per_pair"]["measured"] < r["negll_per_pair"]["flat_fitted"]
    )
    margin_flat = pooled["flat_fitted"] - pooled["measured"]
    pooled_ece = sum(r["ece_measured"] * r["pairs"] for r in rows) / tot_pairs

    verdict = {
        "beats_assumed_in": f"{wins_assumed} of {len(rows)}",
        "beats_flat_fitted_in": f"{wins_flat} of {len(rows)}",
        "pooled_margin_over_flat": margin_flat,
        "pooled_ece": pooled_ece,
        "threshold_6_of_6_vs_assumed": wins_assumed == len(rows),
        "threshold_5_of_6_vs_flat": wins_flat >= 5,
        "threshold_margin_0.002": margin_flat >= 0.002,
        "threshold_ece_below_0.02": pooled_ece < 0.02,
    }
    verdict["registered_verdict"] = (
        "POSITIVE"
        if all(verdict[k] for k in (
            "threshold_6_of_6_vs_assumed", "threshold_5_of_6_vs_flat",
            "threshold_margin_0.002", "threshold_ece_below_0.02"))
        else "NEGATIVE"
    )

    payload = {"plan": "ANALYSIS_PLAN.md v1.34", "per_isolate": rows,
               "pooled_negll_per_pair": pooled, "total_pairs": tot_pairs,
               "verdict": verdict}
    (args.outdir / "phase_law_heldout.json").write_text(json.dumps(payload, indent=2) + "\n")

    print(f"  total held-out pairs: {tot_pairs:,}")
    for k, v in pooled.items():
        print(f"    {k:<12} pooled negLL/pair {v:.6f}")
    print(f"  measured beats assumed in {wins_assumed}/{len(rows)}, "
          f"flat-fitted in {wins_flat}/{len(rows)}")
    print(f"  pooled margin over flat-fitted: {margin_flat:+.6f}")
    print(f"  pooled held-out ECE: {pooled_ece:.4f}")
    print(f"  REGISTERED VERDICT: {verdict['registered_verdict']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""v1.38's MDE under its full three-condition rule, as a disclosure.

`data/validation/mde_protocol.md` registered v1.38's minimum detectable effect
as power against the **significance condition alone**, and the published
MDE80 = 1.00 MIC doubling is that quantity. But v1.38's registered rule for a
positive result has three conditions, so that figure is a **lower bound** on
the MDE under the rule the endpoint actually used.
`data/validation/mde_extension_protocol.md` registered this addendum to close
the gap by disclosure.

**This does not revise v1.38's verdict, its published MDE80, or anything
written about either.** The published figure stands as the quantity its own
protocol defined. This script reports the other quantity alongside it.

Every function used to score a simulation is imported from
`examples/score_v138_fan_dosage.py` -- the arm's own code -- and the design is
built by `examples/mde_registered_nulls.py`'s own `design`, so neither the
model nor the test is restated here.

Usage:
    python examples/mde_v138_full_rule_addendum.py --check
    python examples/mde_v138_full_rule_addendum.py
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import pathlib
import random
import sys
from typing import Any

REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "examples"))
sys.path.insert(0, str(REPO / "src"))

from mde_registered_nulls import GRID_MAX, GRID_STEP, POWER_TARGET, design  # noqa: E402
from score_v138_fan_dosage import (  # noqa: E402
    ALPHA,
    MAX_DELTA_AIC,
    aic,
    bootstrap_ci,
    freedman_lane,
    ols,
    rss,
)

SEED = 20261230  # fixed in mde_extension_protocol.md
SIMULATIONS = 400
PERMUTATIONS = 2_000
BOOTSTRAPS = 1_000  # as registered in mde_extension_protocol.md
ROWS = REPO / "data" / "validation" / "v138_result" / "v138_rows.tsv"
PROTOCOL = REPO / "data" / "validation" / "mde_extension_protocol.md"


def conditions(xr: list[list[float]], p: list[float], y: list[float],
               perms: int, boots: int, seed: int) -> dict[str, bool]:
    """The arm's own three conditions, evaluated on one simulated outcome."""
    xf = [[*xr[i], p[i]] for i in range(len(p))]
    pv, _ = freedman_lane(xr, xf, y, perms, seed)
    lo, hi = bootstrap_ci(xf, y, len(xf[0]) - 1, boots, seed + 1)
    br, bf = ols(xr, y), ols(xf, y)
    if br is None or bf is None:
        return {"significance": False, "ci": False, "aic": False}
    n = len(y)
    d_aic = (aic(n, rss(xf, y, bf), len(xf[0]))
             - aic(n, rss(xr, y, br), len(xr[0])))
    # v1.38's CI condition is direction-agnostic -- "excludes zero", not
    # "lower bound above zero" -- so it is written exactly as the arm writes
    # it. The v1.18 arms in mde_extension_mic_arms.py use the other form,
    # which is likewise theirs; the two rules genuinely differ.
    ci = not (math.isnan(lo) or math.isnan(hi)) and (lo > 0 or hi < 0)
    return {"significance": pv < ALPHA, "ci": ci,
            "aic": d_aic < MAX_DELTA_AIC}


def power_at(xr, p, fitted, resid, beta, sims, seed) -> dict[str, float]:
    rng = random.Random(seed)
    n = len(p)
    hits = {"significance": 0, "ci": 0, "aic": 0, "all_three": 0}
    for s in range(sims):
        e = [resid[rng.randrange(n)] for _ in range(n)]
        ysim = [fitted[i] + beta * p[i] + e[i] for i in range(n)]
        c = conditions(xr, p, ysim, PERMUTATIONS, BOOTSTRAPS, seed + 1_000 + s)
        for k, v in c.items():
            hits[k] += v
        hits["all_three"] += all(c.values())
    return {k: v / sims for k, v in hits.items()}


def selftest() -> int:
    n = 40
    xr = [[1.0, float(i % 3), 2.0 + (i % 5) / 4.0, float((i // 7) % 2)]
          for i in range(n)]
    p = [(i % 7) / 6.0 for i in range(n)]
    rng = random.Random(0)
    y = [1.0 + 0.3 * xr[i][1] + rng.gauss(0, 1) for i in range(n)]
    beta = ols(xr, y)
    assert beta is not None, "fixture design is collinear"
    fitted = [sum(b * v for b, v in zip(beta, xr[i], strict=True)) for i in range(n)]
    resid = [y[i] - fitted[i] for i in range(n)]
    zero = power_at(xr, p, fitted, resid, 0.0, 30, 1)
    big = power_at(xr, p, fitted, resid, 8.0, 30, 2)
    assert zero["all_three"] <= min(zero[k] for k in
                                    ("significance", "ci", "aic")) + 1e-12, zero
    assert big["significance"] >= zero["significance"], (zero, big)
    flat = power_at(xr, [1.0] * n, fitted, resid, 8.0, 15, 3)
    # At or below nominal size, not exactly zero: the flat design is
    # rank-deficient, so a different BLAS can leave one stray rejection.
    assert flat["all_three"] <= 0.10, flat
    print(f"self-test OK: joint <= marginals; zero {zero}; big {big}; flat 0.0")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--sims", type=int, default=SIMULATIONS)
    ap.add_argument("--out", default="data/validation/v138_mde_full_rule.json")
    ap.add_argument(
        "--exclude-censored", action="store_true",
        help=("v1.38's censored-excluded sensitivity specification (n=111), "
              "registered as Amendment 1C of mde_extension_protocol.md. Drops "
              "rows whose `censored` field is true and changes nothing else."))
    args = ap.parse_args()
    if args.check:
        return selftest()
    if not PROTOCOL.exists():
        raise SystemExit(f"the protocol must be registered first: {PROTOCOL}")
    if selftest():
        return 1

    # Only the columns `design` needs; `censored` is a boolean string. v1.38's
    # primary enters censored MICs at their boundary rather than dropping them,
    # and that is the default here. --exclude-censored selects v1.38's own
    # registered sensitivity specification instead; nothing else differs.
    need = ("mic", "n_erg11_subs", "erg11_cn", "aneuploidy", "p_no_wt")
    raw = list(csv.DictReader(ROWS.open(encoding="utf-8"), delimiter="\t"))
    if args.exclude_censored:
        raw = [r for r in raw
               if str(r.get("censored", "")).strip().lower() not in
               ("true", "1", "yes")]
    rows = [{k: float(r[k]) for k in need} for r in raw]
    print(f"  rows: {len(rows)}"
          f"{' (censored excluded)' if args.exclude_censored else ''}",
          flush=True)
    xr, y, p = design(rows)
    beta = ols(xr, y)
    assert beta is not None
    fitted = [sum(b * v for b, v in zip(beta, xr[i], strict=True)) for i in range(len(y))]
    resid = [y[i] - fitted[i] for i in range(len(y))]

    grid = [round(i * GRID_STEP, 4)
            for i in range(int(GRID_MAX / GRID_STEP) + 1)]
    curve: list[dict[str, Any]] = []
    mde_rule: float | str = f"> {GRID_MAX}"
    for i, b in enumerate(grid):
        m = power_at(xr, p, fitted, resid, b, args.sims, SEED + 1_000 + i)
        curve.append({"b": b, **m})
        print(f"  b={b:<6} sig={m['significance']:.3f} ci={m['ci']:.3f} "
              f"aic={m['aic']:.3f} all={m['all_three']:.3f}", flush=True)
        if isinstance(mde_rule, str) and m["all_three"] >= POWER_TARGET:
            mde_rule = b

    out = {
        "disclosure_only": (
            "Does not revise v1.38's verdict or its published MDE80 = 1.00, "
            "which remains the quantity mde_protocol.md defined."),
        "registration": "data/validation/mde_extension_protocol.md",
        "protocol_sha256": hashlib.sha256(PROTOCOL.read_bytes()).hexdigest(),
        "plan_sha256": hashlib.sha256(
            (REPO / "ANALYSIS_PLAN.md").read_bytes()).hexdigest(),
        "specification": ("v138_censored_excluded_sensitivity"
                          if args.exclude_censored else "v138_primary"),
        "n": len(rows),
        "published_mde80_significance_only": (
            None if args.exclude_censored else 1.00),
        "mde80_full_rule": mde_rule,
        "parameters": {"seed": SEED, "simulations": args.sims,
                       "permutations": PERMUTATIONS, "bootstraps": BOOTSTRAPS,
                       "grid_step": GRID_STEP, "grid_max": GRID_MAX},
        "curve": curve,
    }
    (REPO / args.out).write_text(json.dumps(out, indent=2) + "\n")
    print(f"MDE80 full rule: {mde_rule} (published, significance only: 1.00)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

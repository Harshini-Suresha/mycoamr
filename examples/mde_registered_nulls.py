"""Minimum detectable effect for the registered nulls.

    python examples/mde_registered_nulls.py --self-test
    python examples/mde_registered_nulls.py --rows <tsv> --out-dir <dir>

Implements `data/validation/mde_protocol.md`, which was registered before this
file was written. A null says the registered conditions were not met; it does
not say how large an effect the design could have caught. This computes that
bound so each null can be reported as "effects of at least X were detectable
and none was seen".

**Descriptive. No threshold, no verdict, no hypothesis test.** It cannot
change any registered verdict and no verdict may be revised in its light.

The arm's own registered test is imported and used unmodified rather than
reimplemented: a bound computed from a cleaner test than the one that produced
the null would overstate what the arm could see.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import random
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

from score_v138_fan_dosage import ALPHA, freedman_lane, ols

# Fixed by data/validation/mde_protocol.md. Never move these.
SEED = 20261229
SIMULATIONS = 400
PERMUTATIONS = 2_000
GRID_STEP = 0.125
GRID_MAX = 4.0
POWER_TARGET = 0.80


def design(rows: list[dict[str, float]]) -> tuple[list[list[float]], list[float], list[float]]:
    """The arm's registered reduced design, its outcome, and the predictor."""
    y = [math.log2(r["mic"]) for r in rows]
    xr = [[1.0, r["n_erg11_subs"], r["erg11_cn"], r["aneuploidy"]] for r in rows]
    p = [r["p_no_wt"] for r in rows]
    return xr, y, p


def power_at(
    xr: list[list[float]],
    p: list[float],
    fitted: list[float],
    resid: list[float],
    beta: float,
    sims: int,
    perms: int,
    seed: int,
) -> float:
    """Rejection rate of the arm's own test when an effect of `beta` is real."""
    rng = random.Random(seed)
    n = len(p)
    rejected = 0
    for s in range(sims):
        e = [resid[rng.randrange(n)] for _ in range(n)]
        ysim = [fitted[i] + beta * p[i] + e[i] for i in range(n)]
        xf = [[*xr[i], p[i]] for i in range(n)]
        pv, _ = freedman_lane(xr, xf, ysim, perms, seed + 1_000 + s)
        if pv < ALPHA:
            rejected += 1
    return rejected / sims


def curve(
    rows: list[dict[str, float]],
    sims: int = SIMULATIONS,
    perms: int = PERMUTATIONS,
    seed: int = SEED,
    grid_max: float = GRID_MAX,
    step: float = GRID_STEP,
) -> dict[str, object]:
    xr, y, p = design(rows)
    b_null = ols(xr, y)
    if b_null is None:
        return {"error": "reduced design matrix is singular"}
    fitted = [sum(c * v for c, v in zip(row, b_null, strict=True)) for row in xr]
    resid = [y[i] - fitted[i] for i in range(len(y))]

    points: list[dict[str, float]] = []
    mde = None
    b = 0.0
    while b <= grid_max + 1e-9:
        pw = power_at(xr, p, fitted, resid, b, sims, perms, seed)
        points.append({"beta": round(b, 6), "power": pw})
        if mde is None and b > 0 and pw >= POWER_TARGET:
            mde = round(b, 6)
        b += step

    spread = max(p) - min(p) if p else 0.0
    return {
        "n": len(rows),
        "predictor_range": round(spread, 6),
        "predictor_sd": round(
            (sum((x - sum(p) / len(p)) ** 2 for x in p) / len(p)) ** 0.5, 6),
        "outcome_doublings": round(max(y) - min(y), 6),
        "mde80": mde,
        "power_target": POWER_TARGET,
        "alpha": ALPHA,
        "simulations": sims,
        "permutations": perms,
        "seed": seed,
        "curve": points,
    }


def _synthetic(n: int, spread: float, noise: float, seed: int) -> list[dict[str, float]]:
    rng = random.Random(seed)
    rows = []
    for i in range(n):
        p = (i / (n - 1)) * spread
        # The covariates must vary or the reduced design is collinear with
        # its own intercept and OLS is singular, which is a property of the
        # synthetic fixture, not of the method under test.
        rows.append({
            "mic": 2 ** (4.0 + rng.gauss(0.0, noise)),
            "n_erg11_subs": float(1 + (i % 3)),
            "erg11_cn": 2.0 + (i % 5) / 4.0,
            "aneuploidy": float((i // 7) % 2),
            "p_no_wt": p,
        })
    return rows


def self_test() -> int:
    """Checks whose answers are known by construction, per the protocol."""
    ok = True
    rows = _synthetic(80, 1.0, 1.0, 7)
    xr, y, p = design(rows)
    b_null = ols(xr, y)
    fitted = [sum(c * v for c, v in zip(r, b_null, strict=True)) for r in xr]
    resid = [y[i] - fitted[i] for i in range(len(y))]

    # 1. at b = 0 the test must reject at about alpha, not more.
    p0 = power_at(xr, p, fitted, resid, 0.0, 200, 500, SEED)
    c1 = p0 <= 0.12
    print(f"  {'ok ' if c1 else 'FAIL'} power at b=0 is near alpha        -> {p0:.3f}")
    ok = ok and c1

    # 2. a large effect must be caught essentially always.
    pbig = power_at(xr, p, fitted, resid, 4.0, 120, 500, SEED)
    c2 = pbig >= 0.95
    print(f"  {'ok ' if c2 else 'FAIL'} power at b=4 is ~1               -> {pbig:.3f}")
    ok = ok and c2

    # 3. power must rise with b.
    mid = [power_at(xr, p, fitted, resid, b, 120, 500, SEED) for b in (0.5, 1.5, 2.5)]
    c3 = mid[0] <= mid[1] + 0.05 <= mid[2] + 0.10
    print(f"  {'ok ' if c3 else 'FAIL'} power rises with b               -> "
          f"{mid[0]:.2f} <= {mid[1]:.2f} <= {mid[2]:.2f}")
    ok = ok and c3

    # 4. a design with no predictor variance can detect nothing, whatever b is.
    flat = _synthetic(80, 0.0, 1.0, 7)
    fxr, fy, fp = design(flat)
    fb = ols(fxr, fy)
    if fb is None:
        c4, detail = True, "reduced design singular, nothing detectable"
    else:
        ffit = [sum(c * v for c, v in zip(r, fb, strict=True)) for r in fxr]
        fres = [fy[i] - ffit[i] for i in range(len(fy))]
        pflat = power_at(fxr, fp, ffit, fres, 4.0, 120, 500, SEED)
        c4, detail = pflat <= 0.12, f"{pflat:.3f}"
    print(f"  {'ok ' if c4 else 'FAIL'} no predictor variance, no power  -> {detail}")
    ok = ok and c4

    # 5. reproducible.
    a = power_at(xr, p, fitted, resid, 1.0, 100, 500, SEED)
    b2 = power_at(xr, p, fitted, resid, 1.0, 100, 500, SEED)
    c5 = a == b2
    print(f"  {'ok ' if c5 else 'FAIL'} reproducible across two runs")
    ok = ok and c5

    print("\nself-test:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rows", type=pathlib.Path)
    ap.add_argument("--out-dir", type=pathlib.Path)
    ap.add_argument("--label", default="v138")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        return self_test()
    if not args.rows or not args.out_dir:
        ap.error("--rows and --out-dir are required unless --self-test")

    rows: list[dict[str, float]] = []
    with args.rows.open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows.append({
                "mic": float(r["mic"]),
                "n_erg11_subs": float(r["n_erg11_subs"]),
                "erg11_cn": float(r["erg11_cn"]),
                "aneuploidy": float(r["aneuploidy"]),
                "p_no_wt": float(r["p_no_wt"]),
            })
    out = curve(rows)
    out["label"] = args.label
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / f"{args.label}_mde.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    brief = {k: v for k, v in out.items() if k != "curve"}
    print(json.dumps(brief, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

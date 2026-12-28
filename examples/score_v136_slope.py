"""Score ANALYSIS_PLAN.md v1.36: is the posterior attenuated against difficulty?

    python examples/score_v136_slope.py [--outdir data/validation]

Registered before any new isolate was called, plan SHA-256
``8b4830533a87c86a7d8b6078329cf4aed25da0e1328fc4242a4ed9cf93dccb0f`` -- the
plan at commit 90479132, "Register v1.36". The first scored run stamped
d9887f5d instead, which is the plan three minutes earlier, at v1.35's
registration: a state that does not contain v1.36's criteria at all. The
criteria implemented below were always v1.36's and the numbers do not change,
but a provenance stamp that points at the wrong document is worthless, so it
is corrected here and the scorer re-run. This
script implements that registration and nothing else. It was written before the
28-isolate inputs existed, so the protocol could not be shaped by the answer.

The obvious test -- regress the advantage ``map_agreement - gt_agreement`` on
difficulty ``1 - gt_agreement`` -- shares ``gt_agreement`` across both sides and
manufactures correlation from nothing. The registration rules it out. The
primary here regresses ``map_agreement`` on ``gt_agreement`` directly, so no
term is shared, and tests against a null of **slope = 1**, meaning the posterior
degrades on hard isolates exactly as the hard caller does.

Both pre-committed thresholds must hold for a positive verdict:

1. the upper bound of the 95% bootstrap CI on the slope falls **below 1**
   (10,000 resamples over isolates, seed 20261226);
2. the posterior holds its advantage in **at least 24 of 28** isolates.

Isolates whose kernel failed are reported as failures and are not replaced.
Per-study spread is reported alongside the pooled slope because the original 4
and the new 24 come from different studies, so a slope below 1 could track
library preparation rather than the representation.

Writes ``v136_slope.{json,md}`` under ``--outdir``.
"""

from __future__ import annotations

import argparse
import json
import random
from pathlib import Path

SEED = 20261226
RESAMPLES = 10_000
SLOPE_NULL = 1.0
MIN_ADVANTAGE = 24
EXPECTED_N = 28


def ols(xs: list[float], ys: list[float]) -> tuple[float, float]:
    """Least-squares slope and intercept of ys on xs."""
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    den = sum((x - mx) ** 2 for x in xs)
    if den == 0:
        return float("nan"), float("nan")
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys, strict=True)) / den
    return slope, my - slope * mx


def bootstrap_ci(
    xs: list[float], ys: list[float], seed: int, resamples: int
) -> tuple[float, float, list[float]]:
    """Percentile 95% CI on the slope, resampling isolates with replacement."""
    rng = random.Random(seed)
    n = len(xs)
    slopes = []
    for _ in range(resamples):
        idx = [rng.randrange(n) for _ in range(n)]
        s, _ = ols([xs[i] for i in idx], [ys[i] for i in idx])
        if s == s:  # drop degenerate resamples (all-identical x)
            slopes.append(s)
    slopes.sort()
    lo = slopes[int(0.025 * len(slopes))]
    hi = slopes[int(0.975 * len(slopes))]
    return lo, hi, slopes


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="data/validation")
    ap.add_argument("--inputs", default="v136_isolates.json")
    args = ap.parse_args()
    outdir = Path(args.outdir)

    src = json.loads((outdir / args.inputs).read_text())
    rows = src["isolates"]
    failures = src.get("failures", [])

    xs = [r["gt_agreement"] for r in rows]
    ys = [r["map_agreement"] for r in rows]
    slope, intercept = ols(xs, ys)
    lo, hi, _ = bootstrap_ci(xs, ys, SEED, RESAMPLES)

    n_adv = sum(1 for r in rows if r["map_agreement"] > r["gt_agreement"])
    t1 = hi < SLOPE_NULL
    t2 = n_adv >= MIN_ADVANTAGE
    verdict = "POSITIVE" if (t1 and t2) else "NEGATIVE"

    by_study: dict[str, dict[str, object]] = {}
    for r in rows:
        by_study.setdefault(r.get("study", "unknown"), {"xs": [], "ys": []})
        by_study[r["study"]]["xs"].append(r["gt_agreement"])
        by_study[r["study"]]["ys"].append(r["map_agreement"])
    studies = {}
    for k, v in sorted(by_study.items()):
        if len(v["xs"]) >= 3:
            s, _ = ols(v["xs"], v["ys"])
            studies[k] = {"n": len(v["xs"]), "slope": s}
        else:
            studies[k] = {"n": len(v["xs"]), "slope": None}

    out = {
        "registration": "ANALYSIS_PLAN.md v1.36",
        "plan_sha256": "8b4830533a87c86a7d8b6078329cf4aed25da0e1328fc4242a4ed9cf93dccb0f",
        "n_isolates": len(rows),
        "n_expected": EXPECTED_N,
        "failures": failures,
        "primary": {
            "model": "map_agreement ~ gt_agreement",
            "null_slope": SLOPE_NULL,
            "slope": slope,
            "intercept": intercept,
            "ci95": [lo, hi],
            "resamples": RESAMPLES,
            "seed": SEED,
        },
        "thresholds": {
            "ci_upper_below_1": {"required": True, "value": hi, "met": t1},
            "advantage_count": {
                "required": MIN_ADVANTAGE,
                "value": n_adv,
                "of": len(rows),
                "met": t2,
            },
        },
        "verdict": verdict,
        "per_study_slope": studies,
        "isolates": rows,
    }
    (outdir / "v136_slope.json").write_text(json.dumps(out, indent=2) + "\n")

    md = [
        ("# Is the posterior attenuated against isolate difficulty? "
        "The registered result"),
        "",
        ("**Registered as ANALYSIS_PLAN.md v1.36 before any new isolate was "
        f"called**, plan SHA-256 `{out['plan_sha256']}`. Produced by "
        "`examples/score_v136_slope.py`, written before the inputs existed."),
        "",
        f"## Verdict on the primary: {verdict}",
        "",
        (f"Regressing `map_agreement` on `gt_agreement` over {len(rows)} "
        f"isolates gives a slope of **{slope:.4f}** (95% bootstrap CI "
        f"{lo:.4f} to {hi:.4f}, {RESAMPLES:,} resamples, seed {SEED}). The "
        f"null is slope = 1."),
        "",
        "| threshold | required | observed | met |",
        "|---|---|---:|:--:|",
        f"| CI upper bound below 1 | < 1 | {hi:.4f} | {'yes' if t1 else 'NO'} |",
        (f"| isolates with an advantage | >= {MIN_ADVANTAGE} | "
        f"{n_adv} of {len(rows)} | {'yes' if t2 else 'NO'} |"),
        "",
    ]
    if failures:
        md += [
            f"{len(failures)} isolate(s) failed and were **not replaced**, as "
            "registered: " + ", ".join(f"`{f}`" for f in failures) + ".",
            "",
        ]
    md += ["## Per-study slope", "", "| study | n | slope |", "|---|---:|---:|"]
    for k, v in studies.items():
        s = f"{v['slope']:.4f}" if v["slope"] is not None else "n < 3"
        md.append(f"| {k} | {v['n']} | {s} |")
    md += [
        "",
        ("Agreement is agreement, not accuracy: neither caller is a reference "
        "truth, so this endpoint does not become an accuracy claim whichever "
        "way it lands."),
        "",
    ]
    (outdir / "v136_slope.md").write_text("\n".join(md))
    print(f"{verdict}: slope {slope:.4f}, CI {lo:.4f}-{hi:.4f}, "
          f"advantage {n_adv}/{len(rows)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

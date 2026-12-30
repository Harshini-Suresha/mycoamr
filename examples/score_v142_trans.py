"""Score ANALYSIS_PLAN.md v1.42: does the trans asymptote hold in the same
species, a different study?

    python examples/score_v142_trans.py [--indir data/v142/trans_prior]

Section 3.3 measures the unresolved-phase *trans* asymptote at 0.097 in six
*C. albicans* isolates, five of them from one study. That is two weaknesses:
one species and one source. v1.41 tests the species half in *C. tropicalis*;
this tests the source half, in the same species and a different study
(Scott 2026, SRR27719056/57/58).

The estimator is the one behind the published 0.097 and is not a choice made
here: the flat model's ``p_trans`` is the proportion of read-resolved pairs
that are in *trans*, so pooling across isolates is a sum of counts and the
interval is the Wilson interval on that proportion.

The thresholds are fixed by the registration and are not arguments:

* NOT EVALUABLE below 2 of 3 isolates at 100,000 read-resolved pairs;
* primary -- pooled 95% CI upper bound below 0.25;
* secondary -- pooled point estimate within [0.070, 0.130];
* held-out log-loss is **descriptive by registration**, not a criterion:
  three isolates cannot support the leave-one-out comparison v1.34 fixed at
  six, and scoring it would repeat the error the MDE extension exposed.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

MIN_PAIRS = 100_000         # per isolate, registered
MIN_ISOLATES = 2            # of 3, registered
CI_UPPER_BOUND = 0.25       # primary, registered
WINDOW = (0.070, 0.130)     # secondary, registered
ACCESSIONS = ("SRR27719056", "SRR27719057", "SRR27719058")


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """95% Wilson interval for a binomial proportion."""
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return centre - half, centre + half


def log_loss(k: int, n: int, q: float) -> float:
    """Binomial log-loss per pair for a constant prediction ``q``."""
    return -(k * math.log(q) + (n - k) * math.log(1 - q)) / n


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", type=Path,
                    default=REPO / "data/v142/trans_prior")
    ap.add_argument("--out", type=Path,
                    default=REPO / "data/validation/v142_trans_score.json")
    args = ap.parse_args()

    per = []
    for acc in ACCESSIONS:
        path = args.indir / f"{acc}.json"
        if not path.exists():
            per.append({"run": acc, "measured": False})
            continue
        o = json.loads(path.read_text())
        n = int(o["n_resolved_pairs"])
        p = float(o["fit"]["models"]["flat"]["p_trans"])
        per.append({
            "run": acc, "measured": True, "resolved_pairs": n,
            "flat_p_trans": p, "trans_pairs": round(p * n),
            "best_model": o["best_model"], "mean_depth": float(o["mean_depth"]),
            "warnings": list(o["warnings"]),
            "meets_pair_floor": n >= MIN_PAIRS,
            "commit": o["commit"], "plan_sha256": o["plan_sha256"],
        })

    usable = [r for r in per if r.get("meets_pair_floor")]
    result: dict = {
        "endpoint": "v1.42",
        "isolates_measured": sum(1 for r in per if r.get("measured")),
        "isolates_meeting_pair_floor": len(usable),
        "min_isolates": MIN_ISOLATES,
        "min_pairs": MIN_PAIRS,
        "per_isolate": per,
    }

    if len(usable) < MIN_ISOLATES:
        result["evaluable"] = False
        result["verdict"] = "NOT EVALUABLE"
    else:
        k = sum(r["trans_pairs"] for r in usable)
        n = sum(r["resolved_pairs"] for r in usable)
        lo, hi = wilson(k, n)
        point = k / n
        primary = hi < CI_UPPER_BOUND
        secondary = WINDOW[0] <= point <= WINDOW[1]
        result.update({
            "evaluable": True,
            "pooled_trans_pairs": k,
            "pooled_resolved_pairs": n,
            "pooled_p_trans": point,
            "ci95": [lo, hi],
            "primary_ci_upper_below": CI_UPPER_BOUND,
            "primary_met": primary,
            "secondary_window": list(WINDOW),
            "secondary_met": secondary,
            "descriptive_log_loss_assumed_0.5": log_loss(k, n, 0.5),
            "descriptive_log_loss_pooled": log_loss(k, n, point),
            "verdict": ("primary and secondary met" if primary and secondary
                        else "primary met, secondary failed" if primary
                        else "primary failed"),
        })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")

    print(f"v1.42  isolates with >= {MIN_PAIRS:,} pairs: "
          f"{len(usable)} of {len(per)} (need {MIN_ISOLATES})")
    for r in per:
        if r.get("measured"):
            print(f"  {r['run']}  {r['resolved_pairs']:>9,} pairs  "
                  f"p_trans {r['flat_p_trans']:.4f}  depth "
                  f"{r['mean_depth']:.1f}  warnings {len(r['warnings'])}")
    if result["evaluable"]:
        print(f"  pooled {result['pooled_p_trans']:.4f} "
              f"95% CI [{result['ci95'][0]:.4f}, {result['ci95'][1]:.4f}]")
        print(f"  primary   (CI upper < {CI_UPPER_BOUND}): "
              f"{'MET' if result['primary_met'] else 'NOT MET'}")
        print(f"  secondary (point in {list(WINDOW)}): "
              f"{'MET' if result['secondary_met'] else 'NOT MET'}")
        print(f"  descriptive log-loss: assumed 0.5 "
              f"{result['descriptive_log_loss_assumed_0.5']:.6f}, pooled "
              f"{result['descriptive_log_loss_pooled']:.6f}")
    print(f"  verdict: {result['verdict']}")
    shown = (args.out.relative_to(REPO)
             if args.out.is_relative_to(REPO) else args.out)
    print(f"  wrote {shown}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

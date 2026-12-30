"""Score ANALYSIS_PLAN.md v1.41: does the trans asymptote replicate in a
second species?

    python examples/score_v141_trans.py [--indir data/v141/trans_prior]

Section 3.3 measures the unresolved-phase *trans* asymptote at 0.097 in six
*C. albicans* isolates. This is the species arm of the generality test:
twelve *C. tropicalis* isolates, a different genome and a different
heterozygosity structure. v1.42 is the other arm.

The estimator is the one behind the published 0.097 and is not chosen here:
the flat model's ``p_trans`` is the proportion of read-resolved pairs in
*trans*, so pooling is a sum of counts and the interval is Wilson.

The thresholds are fixed by the registration and are not arguments:

* NOT EVALUABLE below 8 of 12 isolates at 100,000 read-resolved pairs;
* primary   -- pooled 95% CI upper bound below 0.25;
* secondary -- pooled point estimate within [0.070, 0.130], reported
  separately and explicitly **not** combined with the primary;
* tertiary  -- leave-one-isolate-out binomial log-loss per pair, fit on the
  others and scored on the held-out isolate, must beat the assumed 0.5 by at
  least 0.002 per pair in a majority of evaluable isolates.

Twelve isolates do support the leave-one-out design, which is why the
tertiary is a criterion here and descriptive in v1.42 at n = 3.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "examples"))

from score_v142_trans import log_loss, wilson  # noqa: E402

MIN_PAIRS = 100_000         # per isolate, registered
MIN_ISOLATES = 8            # of 12, registered
CI_UPPER_BOUND = 0.25       # primary, registered
WINDOW = (0.070, 0.130)     # secondary, registered
LOO_MARGIN = 0.002          # tertiary, registered; v1.34's margin unchanged
ACCESSIONS = (
    "SRR23915309", "SRR23915310", "SRR23915324", "SRR23915325",
    "SRR23915339", "SRR23915344", "SRR23915351", "SRR23915353",
    "SRR23915357", "SRR23915358", "SRR23915362", "SRR23915363",
)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", type=Path,
                    default=REPO / "data/v141/trans_prior")
    ap.add_argument("--out", type=Path,
                    default=REPO / "data/validation/v141_trans_score.json")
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
        "endpoint": "v1.41",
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
        K = sum(r["trans_pairs"] for r in usable)
        N = sum(r["resolved_pairs"] for r in usable)
        lo, hi = wilson(K, N)
        point = K / N

        # Tertiary: fit on the other isolates, score on the held-out one.
        loo = []
        for r in usable:
            k_i, n_i = r["trans_pairs"], r["resolved_pairs"]
            q = (K - k_i) / (N - n_i)
            assumed = log_loss(k_i, n_i, 0.5)
            measured = log_loss(k_i, n_i, q)
            loo.append({
                "run": r["run"], "fitted_on_others": q,
                "log_loss_assumed": assumed, "log_loss_measured": measured,
                "advantage": assumed - measured,
                "beats_margin": (assumed - measured) >= LOO_MARGIN,
            })
        wins = sum(1 for x in loo if x["beats_margin"])
        majority = wins > len(usable) / 2

        primary = hi < CI_UPPER_BOUND
        secondary = WINDOW[0] <= point <= WINDOW[1]
        result.update({
            "evaluable": True,
            "pooled_trans_pairs": K, "pooled_resolved_pairs": N,
            "pooled_p_trans": point, "ci95": [lo, hi],
            "primary_ci_upper_below": CI_UPPER_BOUND, "primary_met": primary,
            "secondary_window": list(WINDOW), "secondary_met": secondary,
            "loo_margin": LOO_MARGIN, "loo": loo,
            "loo_isolates_beating_margin": wins,
            "tertiary_met": majority,
            "verdict": ("primary met, secondary met" if primary and secondary
                        else "primary met, secondary failed" if primary
                        else "primary failed"),
        })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")

    print(f"v1.41  isolates with >= {MIN_PAIRS:,} pairs: "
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
        print(f"  tertiary  (LOO advantage >= {LOO_MARGIN} in a majority): "
              f"{result['loo_isolates_beating_margin']} of {len(usable)}, "
              f"{'MET' if result['tertiary_met'] else 'NOT MET'}")
        adv = [x["advantage"] for x in result["loo"]]
        print(f"            advantage per pair: min {min(adv):.6f}, "
              f"max {max(adv):.6f}")
    print(f"  verdict: {result['verdict']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Score ANALYSIS_PLAN.md v1.43: is 0.1908 C. tropicalis's number, or Fan 2023's?

    python examples/score_v143_trans.py [--indir data/v143/trans_prior]

v1.41 measured the *trans* asymptote at 0.1908 in 12 *C. tropicalis* isolates,
all from Fan 2023. That leaves the species claim resting on one study. v1.43
measures four further studies, three isolates each, and asks whether 0.1908 is
a property of the species or of that cohort.

The estimator is the one behind every earlier asymptote in this paper and is
not a choice made here: the flat model's ``p_trans`` is the proportion of
read-resolved pairs in *trans*, so pooling across isolates is a sum of counts
and the interval is the Wilson interval on that proportion.

Every threshold below is fixed by the registration and is not an argument:

* NOT EVALUABLE unless at least 3 of the 4 studies yield at least 2 isolates
  each with at least 100,000 read-resolved pairs;
* primary -- pooled 95% CI upper bound below 0.25;
* secondary -- pooled point estimate within [0.150, 0.230], an absolute window
  fixed around Fan 2023's 0.1908;
* tertiary -- at least 3 of 4 evaluable studies whose *own* pooled estimate
  falls inside that window, because a pooled estimate averaging studies
  scattered either side would not support a species-level constant.

Heterozygosity density is recorded and is descriptive by registration, never a
criterion: the asymptote and the het-site count were already seen together for
the 21 isolates of Section 3.3, v1.41 and v1.42, so any relationship fitted
including them is exploratory and gets its own registration if pursued.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

MIN_PAIRS = 100_000              # per isolate, registered
MIN_ISOLATES_PER_STUDY = 2       # registered
MIN_STUDIES = 3                  # of 4, registered
CI_UPPER_BOUND = 0.25            # primary, registered
WINDOW = (0.150, 0.230)          # secondary, registered
MIN_STUDIES_IN_WINDOW = 3        # tertiary, registered

STUDIES = {
    "PRJNA1334599": ("SRR35650153", "SRR35650154", "SRR35650155"),
    "PRJNA865384": ("SRR20760335", "SRR20760336", "SRR20760337"),
    "PRJNA604451": ("SRR10999803", "SRR12823702", "SRR12823703"),
    "PRJNA1261104": ("SRR33510693", "SRR33510695", "SRR33510696"),
}


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return centre - half, centre + half


def log_loss(k: int, n: int, q: float) -> float:
    return -(k * math.log(q) + (n - k) * math.log(1 - q)) / n


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", type=Path, default=REPO / "data/v143/trans_prior")
    ap.add_argument("--out", type=Path,
                    default=REPO / "data/validation/v143_trans_score.json")
    args = ap.parse_args()

    per: list[dict] = []
    for study, accs in STUDIES.items():
        for acc in accs:
            path = args.indir / f"{acc}.json"
            if not path.exists():
                per.append({"run": acc, "study": study, "measured": False})
                continue
            o = json.loads(path.read_text())
            n = int(o["n_resolved_pairs"])
            p = float(o["fit"]["models"]["flat"]["p_trans"])
            per.append({
                "run": acc, "study": study, "measured": True,
                "resolved_pairs": n, "flat_p_trans": p,
                "trans_pairs": round(p * n),
                "best_model": o["best_model"],
                "mean_depth": float(o["mean_depth"]),
                "n_het_sites": o.get("n_het_sites"),
                "warnings": list(o["warnings"]),
                "meets_pair_floor": n >= MIN_PAIRS,
                "commit": o.get("commit"), "plan_sha256": o.get("plan_sha256"),
            })

    usable = [r for r in per if r.get("meets_pair_floor")]
    by_study: dict[str, list[dict]] = {}
    for r in usable:
        by_study.setdefault(r["study"], []).append(r)
    evaluable_studies = {s: rs for s, rs in by_study.items()
                         if len(rs) >= MIN_ISOLATES_PER_STUDY}

    result: dict = {
        "endpoint": "v1.43",
        "isolates_measured": sum(1 for r in per if r.get("measured")),
        "isolates_meeting_pair_floor": len(usable),
        "criteria": {
            "min_pairs": MIN_PAIRS,
            "min_isolates_per_study": MIN_ISOLATES_PER_STUDY,
            "min_studies": MIN_STUDIES,
            "ci_upper_bound": CI_UPPER_BOUND,
            "window": list(WINDOW),
            "min_studies_in_window": MIN_STUDIES_IN_WINDOW,
        },
        "per_isolate": per,
        "evaluable_studies": sorted(evaluable_studies),
    }

    if len(evaluable_studies) < MIN_STUDIES:
        result["evaluable"] = False
        result["verdict"] = "NOT EVALUABLE"
    else:
        per_study = {}
        for study, rs in sorted(evaluable_studies.items()):
            k = sum(r["trans_pairs"] for r in rs)
            n = sum(r["resolved_pairs"] for r in rs)
            lo, hi = wilson(k, n)
            per_study[study] = {
                "isolates": len(rs), "trans_pairs": k, "resolved_pairs": n,
                "p_trans": k / n, "ci95": [lo, hi],
                "in_window": WINDOW[0] <= k / n <= WINDOW[1],
            }
        k = sum(r["trans_pairs"] for r in usable)
        n = sum(r["resolved_pairs"] for r in usable)
        lo, hi = wilson(k, n)
        point = k / n
        in_window = sum(1 for v in per_study.values() if v["in_window"])
        needed = min(MIN_STUDIES_IN_WINDOW, len(per_study))
        primary = hi < CI_UPPER_BOUND
        secondary = WINDOW[0] <= point <= WINDOW[1]
        tertiary = in_window >= needed
        result.update({
            "evaluable": True,
            "per_study": per_study,
            "pooled_trans_pairs": k, "pooled_resolved_pairs": n,
            "pooled_p_trans": point, "ci95": [lo, hi],
            "primary_met": primary,
            "secondary_met": secondary,
            "studies_in_window": in_window,
            "studies_in_window_needed": needed,
            "tertiary_met": tertiary,
            "descriptive_log_loss_assumed_0.5": log_loss(k, n, 0.5),
            "descriptive_log_loss_pooled": log_loss(k, n, point),
            "descriptive_v141_anchor": 0.1908,
            "verdict": (
                "primary, secondary and tertiary met" if primary and secondary and tertiary
                else "primary and secondary met, tertiary failed" if primary and secondary
                else "primary met, secondary failed" if primary
                else "primary failed"),
        })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")

    print(f"v1.43  isolates with >= {MIN_PAIRS:,} pairs: {len(usable)} of {len(per)}")
    for r in per:
        if r.get("measured"):
            flag = "" if r["meets_pair_floor"] else "  [below floor]"
            print(f"  {r['study']:14s} {r['run']}  {r['resolved_pairs']:>9,} pairs  "
                  f"p_trans {r['flat_p_trans']:.4f}{flag}")
    if result.get("evaluable"):
        print(f"\nevaluable studies: {len(result['per_study'])}")
        for s, v in result["per_study"].items():
            print(f"  {s:14s} n={v['isolates']} pairs={v['resolved_pairs']:>9,} "
                  f"p_trans {v['p_trans']:.4f}  in window: {v['in_window']}")
        print(f"\npooled {result['pooled_trans_pairs']:,}/"
              f"{result['pooled_resolved_pairs']:,} = {result['pooled_p_trans']:.4f} "
              f"[{result['ci95'][0]:.4f}, {result['ci95'][1]:.4f}]")
        print(f"primary={result['primary_met']} secondary={result['secondary_met']} "
              f"tertiary={result['tertiary_met']} "
              f"({result['studies_in_window']}/{len(result['per_study'])} studies in window)")
        print(f"verdict: {result['verdict']}")
    else:
        print("NOT EVALUABLE")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

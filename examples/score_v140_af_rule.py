"""Score ANALYSIS_PLAN.md v1.40: posterior versus a thresholding rule.

    python examples/score_v140_af_rule.py --isolates <json> [--outdir ...]

v1.39 beat climatology, but a crude allele-fraction rule beats climatology
too, so that bar cannot carry the claim. This endpoint pits the posterior
against the rule itself, on the v1.38 C. tropicalis cohort, whose posteriors
have not been scored by anyone.

The rule's constants are fixed by the registration and are not arguments:
AF < 0.2 is 0/0, AF >= 0.8 is 1/1, between is 0/1; chosen class 0.9, others
0.05; zero depth a flat third. Changing them here would change the test.

Written before any DeepVariant call for this cohort existed.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import statistics
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "examples"))

from score_v139_brier import (  # noqa: E402
    GT_ORDER,
    RESAMPLES,
    SEED,
    bootstrap_mean_ci,
    brier,
    load_sites,
)

MIN_ADVANTAGE = 24          # v1.36's and v1.39's bar, reused unchanged
MIN_SCORABLE = 24           # below this the endpoint is NOT EVALUABLE
N_ISOLATES = 28             # first 28 accessions in sorted order
AF_LOW, AF_HIGH = 0.2, 0.8
AF_HIT, AF_MISS = 0.9, 0.05


def af_rule(ref: int, alt: int) -> tuple[float, float, float]:
    """The registered comparator. Constants are fixed by v1.40."""
    depth = ref + alt
    if depth == 0:
        return (1 / 3, 1 / 3, 1 / 3)
    af = alt / depth
    idx = 0 if af < AF_LOW else (2 if af >= AF_HIGH else 1)
    return tuple(AF_HIT if i == idx else AF_MISS for i in range(3))  # type: ignore[return-value]


def paired_delta(posteriors, rules, truths) -> dict:
    """Brier(rule) - Brier(posterior): positive means the posterior wins."""
    if not truths:
        raise ValueError("no scored sites")
    b_post = statistics.fmean(brier(p, t) for p, t in zip(posteriors, truths, strict=True))
    b_rule = statistics.fmean(brier(r, t) for r, t in zip(rules, truths, strict=True))
    return {"n_sites": len(truths), "brier_posterior": b_post,
            "brier_af_rule": b_rule, "delta": b_rule - b_post}


def collect(primary: Path, orthogonal: Path):
    """Posterior and rule predictions, with proxy truth from the primary."""
    from mycoamr.zygosity.posterior import posterior_from_counts

    first = load_sites(orthogonal)
    second = load_sites(primary)
    cache: dict[tuple[int, int], tuple[float, float, float]] = {}
    posteriors, rules, truths = [], [], []
    for site in sorted(set(first) & set(second), key=repr):
        gt_o, ref, alt = first[site]
        gt_p, _, _ = second[site]
        if gt_o not in GT_ORDER or gt_p not in GT_ORDER:
            continue
        if (ref, alt) not in cache:
            cache[(ref, alt)] = posterior_from_counts(ref, alt).as_tuple()
        posteriors.append(cache[(ref, alt)])
        rules.append(af_rule(ref, alt))
        truths.append(GT_ORDER.index(gt_p))
    return posteriors, rules, truths


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--isolates", required=True,
                    help="JSON with isolate, primary and orthogonal paths")
    ap.add_argument("--outdir", default="data/validation")
    args = ap.parse_args()

    data = json.loads(Path(args.isolates).read_text())
    rows = data["isolates"] if isinstance(data, dict) and "isolates" in data else data
    rows = rows if isinstance(rows, list) else list(rows.values())
    rows = sorted(rows, key=lambda r: r["isolate"])[:N_ISOLATES]

    per_isolate, failures = {}, []
    for row in rows:
        try:
            per_isolate[row["isolate"]] = paired_delta(
                *collect(Path(row["primary"]), Path(row["orthogonal"])))
        except Exception as err:
            failures.append({"isolate": row["isolate"], "error": repr(err)[:200]})

    deltas = [v["delta"] for v in per_isolate.values()]
    if len(deltas) < MIN_SCORABLE:
        verdict, thresholds = "NOT EVALUABLE", {}
        lo = hi = None
    else:
        lo, hi = bootstrap_mean_ci(deltas)
        n_adv = sum(1 for d in deltas if d > 0)
        thresholds = {
            "ci_lower_above_0": {"required": True, "value": lo, "met": lo > 0},
            "advantage_count": {"required": MIN_ADVANTAGE, "value": n_adv,
                                "of": N_ISOLATES, "met": n_adv >= MIN_ADVANTAGE},
        }
        verdict = ("POSITIVE" if all(t["met"] for t in thresholds.values())
                   else "NEGATIVE")

    out = {
        "registration": "ANALYSIS_PLAN.md v1.40",
        "plan_sha256": hashlib.sha256(
            (REPO / "ANALYSIS_PLAN.md").read_bytes()).hexdigest(),
        "comparator": {"rule": "allele fraction", "low": AF_LOW, "high": AF_HIGH,
                       "hit": AF_HIT, "miss": AF_MISS},
        "n_isolates": len(per_isolate), "n_expected": N_ISOLATES,
        "failures": failures,
        "primary": {"metric": "paired multiclass Brier difference",
                    "mean_delta": statistics.fmean(deltas) if deltas else None,
                    "ci95": [lo, hi], "resamples": RESAMPLES, "seed": SEED},
        "thresholds": thresholds, "verdict": verdict,
        "per_isolate": per_isolate,
    }
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "v140_af_rule.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"{verdict}: {len(per_isolate)}/{N_ISOLATES} isolates"
          + (f", mean delta {out['primary']['mean_delta']:+.5f}" if deltas else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

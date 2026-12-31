"""Score ANALYSIS_PLAN.md v1.53: does 0.097 hold in C. albicans isolates
never used to fit it?

    python examples/score_v153_out_of_sample.py [--indir data/v153/trans_prior]

The shipped *C. albicans* ``p_trans`` of 0.097 was fitted on six isolates,
five of them consecutive samples from one study. v1.42 asked whether it
survives a change of study and found 0.1083, inside its window. This asks the
same question of a third study, on two isolates that played no part in any
fit.

The estimator is the one behind the published 0.097 and is not a choice made
here: the flat model's ``p_trans`` is the proportion of read-resolved pairs in
*trans*. It is read from ``fit.models.flat.p_trans``, and the pair count from
``n_resolved_pairs``.

**Do not read the kernel's own ``resolved_pairs`` or ``meets_pair_floor``
fields.** They are written by summing a ``genomewide`` list that
``mycoamr calibrate`` does not emit, so they are ``0`` and ``false`` in every
file. ANALYSIS_PLAN.md records this for v1.41 and v1.42; the v1.53 kernel
inherited the same defect by reusing v1.42's body verbatim. The measurement
is unaffected because nothing downstream derives from those two fields.

The thresholds are fixed by the registration and are not arguments:

* NOT EVALUABLE for any isolate below 100,000 read-resolved pairs;
* the endpoint is met only if **both** isolates' flat ``p_trans`` fall within
  [0.080, 0.115];
* one in and one out is reported as "did not replicate in 1 of 2" and is not
  rounded to either verdict;
* both out is a failure to replicate.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

MIN_PAIRS = 100_000                  # per isolate, registered
WINDOW = (0.080, 0.115)              # registered before any read was fetched
ACCESSIONS = ("SRR36384959", "SRR36384891")
PUBLISHED = 0.097                    # the value under test; never updated here


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """95% Wilson interval for a binomial proportion."""
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return centre - half, centre + half


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", type=Path,
                    default=REPO / "data/v153/trans_prior")
    ap.add_argument("--out", type=Path,
                    default=REPO / "data/validation/v153_out_of_sample.json")
    args = ap.parse_args()

    rows = []
    for acc in ACCESSIONS:
        f = args.indir / f"{acc}.json"
        if not f.exists():
            raise SystemExit(f"{acc}: no measurement; the cohort is incomplete "
                             "and the registration forbids scoring a part of it")
        o = json.loads(f.read_text())
        n = int(o["n_resolved_pairs"])
        p = float(o["fit"]["models"]["flat"]["p_trans"])
        k = round(p * n)
        lo, hi = wilson(k, n)
        rows.append({
            "run": acc, "resolved_pairs": n, "trans_pairs": k,
            "flat_p_trans": p, "ci95": [lo, hi],
            "mean_depth": o.get("mean_depth"),
            "n_het_sites": o.get("n_het_sites"),
            "p_trans_adjacent": o.get("p_trans_adjacent"),
            "clears_floor": n >= MIN_PAIRS,
            "inside_window": WINDOW[0] <= p <= WINDOW[1],
        })

    evaluable = all(r["clears_floor"] for r in rows)
    inside = [r["inside_window"] for r in rows]
    if not evaluable:
        verdict = "NOT EVALUABLE"
    elif all(inside):
        verdict = "REPLICATED"
    elif any(inside):
        verdict = "did not replicate in 1 of 2"
    else:
        verdict = "FAILED TO REPLICATE"

    result = {
        "endpoint": "v1.53 out-of-sample C. albicans trans prior",
        "registered_window": list(WINDOW),
        "min_pairs": MIN_PAIRS,
        "published_value_under_test": PUBLISHED,
        "evaluable": evaluable,
        "verdict": verdict,
        "per_isolate": rows,
        "note": ("The published 0.097 is not updated by this endpoint. The "
                 "registration states the six-isolate fit is not re-pooled "
                 "with these isolates."),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=1) + "\n")

    print(f"v1.53 — window {list(WINDOW)}, floor {MIN_PAIRS:,} pairs")
    for r in rows:
        mark = "inside" if r["inside_window"] else "OUTSIDE"
        print(f"  {r['run']}: {r['resolved_pairs']:,} pairs, "
              f"p_trans {r['flat_p_trans']:.4f} "
              f"[{r['ci95'][0]:.4f}, {r['ci95'][1]:.4f}]  {mark}")
    print(f"  VERDICT: {verdict}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

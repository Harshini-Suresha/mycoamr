"""EXPLORATORY, NOT REGISTERED: does the adjacent-site trans fraction predict
the near-range flat ``p_trans``?

    python examples/explore_adjacent_predicts_flat.py

**Read the label before the numbers.** This analysis was written after
v1.53 returned a failure to replicate, to understand that failure. It was not
registered in advance, no threshold was fixed before the answer was known,
and nothing in the manuscript's confirmatory claims rests on it. It is
reported as exploration, and it would need prospective registration on
isolates not used here before it could support a claim.

The question it asks is practical. v1.53 established that the published
0.097 does not describe all of *C. albicans*: two out-of-sample isolates
returned about 0.29. If the long-range value cannot be assumed, can it at
least be predicted from something cheap? ``p_trans_adjacent`` -- the trans
fraction among heterozygous sites one step apart -- is the cheapest statistic
in the measurement, and ``mycoamr calibrate`` already emits it.

Every isolate this project has measured with both quantities is pooled here,
across species and across registered endpoints. The flat model's ``p_trans``
is the quantity v1.42 and v1.53 were scored on.
"""

from __future__ import annotations

import argparse
import glob
import json
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

SPECIES = {
    "v141": "C. tropicalis", "v142": "C. albicans", "v143": "C. tropicalis",
    "v144": "P. kudriavzevii", "v146": "C. albicans",
    "v152": "P. kudriavzevii", "v153": "C. albicans",
}
PUBLISHED = 0.097          # the constant v1.53 showed does not always apply
ASSUMED = 0.5              # the convention the paper argues against


def collect() -> list[dict]:
    rows = []
    for f in sorted(glob.glob(str(REPO / "data/v1*/trans_prior/*.json"))):
        d = json.loads(Path(f).read_text())
        ep = Path(f).parts[-3]
        adj = d.get("p_trans_adjacent")
        try:
            flat = float(d["fit"]["models"]["flat"]["p_trans"])
        except (KeyError, TypeError):
            continue
        if adj is None:
            continue
        rows.append({
            "endpoint": ep, "species": SPECIES.get(ep, "unknown"),
            "run": d.get("run") or Path(f).stem,
            "p_trans_adjacent": float(adj), "flat_p_trans": flat,
            "n_resolved_pairs": int(d.get("n_resolved_pairs") or 0),
        })
    return rows


def ols(rows: list[dict]) -> tuple[float, float, float]:
    xs = [r["p_trans_adjacent"] for r in rows]
    ys = [r["flat_p_trans"] for r in rows]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys, strict=True))
    slope = sxy / sxx
    return my - slope * mx, slope, sxy / math.sqrt(sxx * syy)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path,
                    default=REPO / "data/validation/adjacent_predicts_flat.json")
    args = ap.parse_args()

    rows = collect()
    icpt, slope, r = ols(rows)

    within = {}
    for sp in sorted({r_["species"] for r_ in rows}):
        sub = [r_ for r_ in rows if r_["species"] == sp]
        if len(sub) > 2:
            _, _, rr = ols(sub)
            within[sp] = {
                "n": len(sub), "pearson_r": rr,
                "adjacent_range": [min(s["p_trans_adjacent"] for s in sub),
                                   max(s["p_trans_adjacent"] for s in sub)],
            }

    heldout = {}
    for name, pred in (("v153", lambda r_: r_["endpoint"] == "v153"),
                       ("C. albicans", lambda r_: r_["species"] == "C. albicans"),
                       ("P. kudriavzevii",
                        lambda r_: r_["species"] == "P. kudriavzevii")):
        test = [r_ for r_ in rows if pred(r_)]
        train = [r_ for r_ in rows if not pred(r_)]
        a0, b, _ = ols(train)
        errs = [abs(a0 + b * t["p_trans_adjacent"] - t["flat_p_trans"])
                for t in test]
        heldout[name] = {
            "train_n": len(train), "test_n": len(test),
            "mean_abs_error": sum(errs) / len(errs), "max_abs_error": max(errs),
            "predictions": [
                {"run": t["run"],
                 "p_trans_adjacent": t["p_trans_adjacent"],
                 "predicted": a0 + b * t["p_trans_adjacent"],
                 "observed": t["flat_p_trans"]} for t in test],
        }

    v153 = [r_ for r_ in rows if r_["endpoint"] == "v153"]
    baseline = {
        "published_constant": sum(abs(PUBLISHED - t["flat_p_trans"])
                                  for t in v153) / len(v153),
        "assumed_half": sum(abs(ASSUMED - t["flat_p_trans"])
                            for t in v153) / len(v153),
        "adjacent_model_heldout": heldout["v153"]["mean_abs_error"],
    }

    # The per-step profile for the two C. albicans cohorts, so the figure can
    # show WHERE the two levels separate rather than only that they do. The
    # bins live at measurement.genomewide -- not at the top level, which is
    # the mistake the kernels' own resolved_pairs field makes.
    profile = {}
    for f in sorted(glob.glob(str(REPO / "data/v14[26]/trans_prior/*.json"))
                    + glob.glob(str(REPO / "data/v153/trans_prior/*.json"))):
        d = json.loads(Path(f).read_text())
        ep = Path(f).parts[-3]
        if ep not in ("v142", "v153"):
            continue
        bins = (d.get("measurement") or {}).get("genomewide") or []
        agg: dict[int, list[int]] = {}
        for b in bins:
            s = int(b.get("steps", 0))
            if 1 <= s <= 8:
                cell = agg.setdefault(s, [0, 0])
                cell[0] += int(b.get("cis", 0))
                cell[1] += int(b.get("trans", 0))
        steps = sorted(agg)
        if not steps:
            continue
        profile[d.get("run") or Path(f).stem] = {
            "endpoint": ep, "steps": steps,
            "trans_fraction": [agg[s][1] / (agg[s][0] + agg[s][1])
                               for s in steps],
        }

    out = {
        "status": "EXPLORATORY, NOT REGISTERED",
        "step_profile": profile,
        "caveat": ("Written after v1.53 returned its result, to understand it. "
                   "No threshold was fixed in advance. Needs prospective "
                   "registration on fresh isolates before it supports a claim."),
        "n_isolates": len(rows),
        "pooled": {"intercept": icpt, "slope": slope, "pearson_r": r},
        "within_species": within,
        "held_out": heldout,
        "v153_mean_absolute_error_by_predictor": baseline,
        "rows": rows,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=1) + "\n")

    print("EXPLORATORY, NOT REGISTERED — written after v1.53's result")
    print(f"  {len(rows)} isolates, {len(within)} species")
    print(f"  pooled: flat = {icpt:.4f} + {slope:.4f} x adjacent, r = {r:.3f}")
    for sp, v in within.items():
        print(f"  within {sp:16s} n={v['n']:2d}  r={v['pearson_r']:.3f}  "
              f"adjacent {v['adjacent_range'][0]:.3f}-{v['adjacent_range'][1]:.3f}")
    print("  held-out mean |predicted - observed|:")
    for k, v in heldout.items():
        print(f"    {k:16s} {v['mean_abs_error']:.4f} (max {v['max_abs_error']:.4f})")
    print("  on v1.53's two isolates, mean absolute error:")
    for k, v in baseline.items():
        print(f"    {k:24s} {v:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

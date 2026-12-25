"""Score the v1.28 primary and its three registered controls.

Joins the label-free ESM-2 log-likelihood-ratio matrix to the FungAMR labels and
reports exactly what ANALYSIS_PLAN.md v1.28 fixed in advance:

  primary  AUROC of the LLR separating resistance from sensitivity, declared
           separating if |AUROC - 0.5| >= 0.15 and a 10,000-replicate bootstrap
           95% CI excludes 0.5. Two-sided on purpose: the direction was not
           known in advance.
  control  shuffled labels (must land at 0.5 +/- 0.03)
  control  position-only baseline
  control  wild-type residue identity baseline

A position or residue baseline matching the model renders the primary
uninformative whatever its value, as registered.

Usage:
    python examples/analyse_erg11_esm.py --llr <tsv> --labels <tsv> --out <json>
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import random

# Fixed by the registration.
SEPARATION_MARGIN = 0.15
SHUFFLE_TOLERANCE = 0.03
MIN_RESISTANCE = 200
BOOTSTRAP_REPS = 10_000
SEED = 20261225


def auroc(scores: list[float], labels: list[int]) -> float:
    """Rank-based AUROC with ties averaged. labels: 1 positive, 0 negative."""
    pairs = sorted(zip(scores, labels, strict=True), key=lambda t: t[0])
    n = len(pairs)
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and pairs[j + 1][0] == pairs[i][0]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[k] = avg
        i = j + 1
    pos = sum(1 for _, lab in pairs if lab == 1)
    neg = n - pos
    if pos == 0 or neg == 0:
        return float("nan")
    rank_sum = sum(r for r, (_, lab) in zip(ranks, pairs, strict=True) if lab == 1)
    return (rank_sum - pos * (pos + 1) / 2.0) / (pos * neg)


def bootstrap_ci(scores: list[float], labels: list[int],
                 reps: int, rng: random.Random) -> tuple[float, float]:
    n = len(scores)
    vals = []
    for _ in range(reps):
        idx = [rng.randrange(n) for _ in range(n)]
        s = [scores[i] for i in idx]
        lab = [labels[i] for i in idx]
        if 0 < sum(lab) < n:
            vals.append(auroc(s, lab))
    vals.sort()
    lo = vals[int(0.025 * (len(vals) - 1))]
    hi = vals[int(0.975 * (len(vals) - 1))]
    return lo, hi


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--llr", type=pathlib.Path, required=True)
    ap.add_argument("--labels", type=pathlib.Path, required=True)
    ap.add_argument("--out", type=pathlib.Path, required=True)
    args = ap.parse_args()

    report: dict[str, object] = {
        "plan_section": "v1.28",
        "separation_margin": SEPARATION_MARGIN,
        "two_sided": True,
        "model": "ESM-2 650M, zero-shot masked-marginal LLR",
    }

    if not args.llr.exists():
        report["verdict"] = "NOT EVALUABLE"
        report["reason"] = f"no LLR matrix at {args.llr}"
        args.out.write_text(json.dumps(report, indent=2) + "\n")
        print(f"NOT EVALUABLE: no LLR matrix at {args.llr}")
        return 0

    with args.llr.open() as fh:
        llr = {(int(r["position"]), r["wild_type"], r["mutant"]): float(r["llr"])
               for r in csv.DictReader(fh, delimiter="\t")}
    with args.labels.open() as fh:
        labels = list(csv.DictReader(fh, delimiter="\t"))
    print(f"  LLR entries: {len(llr):,}   labelled substitutions: {len(labels):,}")

    scores, ys, positions, wts = [], [], [], []
    missing = 0
    for row in labels:
        key = (int(row["position"]), row["wild_type"], row["mutant"])
        if key not in llr:
            missing += 1
            continue
        scores.append(llr[key])
        ys.append(1 if row["label"] == "resistance" else 0)
        positions.append(float(row["position"]))
        wts.append(row["wild_type"])
    report["joined"] = {"matched": len(scores), "missing_from_llr": missing,
                        "resistance": sum(ys), "sensitivity": len(ys) - sum(ys)}
    print(f"  matched {len(scores):,}  (missing {missing})  "
          f"resistance {sum(ys):,} / sensitivity {len(ys)-sum(ys):,}")

    if sum(ys) < MIN_RESISTANCE:
        report["verdict"] = "NOT EVALUABLE"
        report["reason"] = (f"only {sum(ys)} resistance-labelled substitutions "
                            f"survived, below the registered minimum "
                            f"{MIN_RESISTANCE}")
        args.out.write_text(json.dumps(report, indent=2) + "\n")
        print(f"NOT EVALUABLE: {sum(ys)} resistance labels < {MIN_RESISTANCE}")
        return 0

    if len(set(scores)) < 2:
        report["verdict"] = "NOT EVALUABLE"
        report["reason"] = "the masked-marginal score is constant across substitutions"
        args.out.write_text(json.dumps(report, indent=2) + "\n")
        print("NOT EVALUABLE: degenerate score")
        return 0

    rng = random.Random(SEED)
    a = auroc(scores, ys)
    lo, hi = bootstrap_ci(scores, ys, BOOTSTRAP_REPS, rng)
    report["primary"] = {
        "auroc": round(a, 4),
        "distance_from_chance": round(abs(a - 0.5), 4),
        "ci95": [round(lo, 4), round(hi, 4)],
        "ci_excludes_chance": bool(lo > 0.5 or hi < 0.5),
        "direction": ("resistance scores HIGHER (more plausible)" if a > 0.5
                      else "resistance scores LOWER (less plausible)"),
    }

    # Control 1: shuffled labels.
    shuffled = ys[:]
    rng.shuffle(shuffled)
    a_shuf = auroc(scores, shuffled)

    # Controls 2 and 3: position alone, and wild-type residue alone.
    #
    # Both are LEAVE-ONE-OUT. A baseline that is fitted on the same labels it is
    # then scored against sees the answer, and reports a number that is partly
    # its own label read back. The first version of this function did exactly
    # that and inflated the wild-type baseline from 0.6220 to 0.6702.
    #
    # The position baseline is the per-position resistance rate, not the raw
    # coordinate. Scoring by the coordinate itself assumes resistance rises or
    # falls monotonically along the chain, which is not a claim anyone would
    # make; it gave 0.5537 and badly understated what position alone knows.
    def loo_rate(keys: list) -> list[float]:
        total: dict = {}
        count: dict = {}
        for k, y in zip(keys, ys, strict=True):
            total[k] = total.get(k, 0) + y
            count[k] = count.get(k, 0) + 1
        out = []
        for k, y in zip(keys, ys, strict=True):
            n = count[k] - 1
            out.append((total[k] - y) / n if n > 0 else 0.5)
        return out

    a_pos = auroc(loo_rate(positions), ys)
    a_wt = auroc(loo_rate(wts), ys)
    report["controls"] = {
        "shuffled_labels_auroc": round(a_shuf, 4),
        "shuffled_within_tolerance": bool(abs(a_shuf - 0.5) <= SHUFFLE_TOLERANCE),
        "position_only_auroc": round(a_pos, 4),
        "wild_type_identity_auroc": round(a_wt, 4),
        "baselines_are_leave_one_out": True,
        "baseline_encoding": "per-key empirical resistance rate, excluding the "
                             "scored point's own label",
    }

    separating = abs(a - 0.5) >= SEPARATION_MARGIN and (lo > 0.5 or hi < 0.5)
    # A baseline matching the model voids informativeness, as registered.
    beaten_by_baseline = (abs(a_pos - 0.5) >= abs(a - 0.5)
                          or abs(a_wt - 0.5) >= abs(a - 0.5))
    if not report["controls"]["shuffled_within_tolerance"]:
        verdict = "NOT EVALUABLE: shuffled-label control failed; harness suspect"
    elif beaten_by_baseline:
        verdict = ("UNINFORMATIVE: a registered baseline matches or beats the "
                   "model, so the primary says nothing about the model")
    elif separating:
        verdict = "POSITIVE: ESM-2 separates ERG11 resistance from sensitivity"
    else:
        verdict = ("NEGATIVE: ESM-2 does not separate ERG11 resistance at the "
                   "registered margin")
    report["verdict"] = verdict

    print(f"\n  primary AUROC {a:.4f}   95% CI [{lo:.4f}, {hi:.4f}]")
    print(f"    distance from chance {abs(a-0.5):.4f}  "
          f"(registered margin {SEPARATION_MARGIN})")
    print(f"    {report['primary']['direction']}")
    print("  controls:")
    print(f"    shuffled labels      {a_shuf:.4f}  "
          f"({'within' if report['controls']['shuffled_within_tolerance'] else 'OUTSIDE'} "
          f"tolerance)")
    print(f"    position only        {a_pos:.4f}")
    print(f"    wild-type identity   {a_wt:.4f}")
    print(f"\n  VERDICT: {verdict}")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(f"  written: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

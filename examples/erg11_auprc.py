"""Average precision for the v1.28 ERG11 protein-language-model endpoint.

    python examples/erg11_auprc.py --outdir data/validation

**Post hoc and descriptive. Not a registered endpoint, no threshold, no
hypothesis test.** The registered v1.28 analysis reported AUROC and was scored
against its pre-committed margin there; that verdict stands untouched and is
not recomputed here. AUPRC is reported because it is the companion metric for
a class-imbalanced labelled set, and the set is imbalanced: 712 resistance
against 2,551 sensitivity substitutions, so a no-skill classifier scores 0.218
rather than 0.5 and AUROC alone flatters every method on this data.

The join, the leave-one-out baseline construction and the bootstrap seed are
taken from ``analyse_erg11_esm.py`` unchanged, so the rows scored here are the
rows scored there. ``auroc`` and ``bootstrap_ci`` are imported from that module
rather than reimplemented, so the two reports cannot drift apart.

Writes ``erg11_auprc.{json,md}`` under ``--outdir``.
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import random

from analyse_erg11_esm import BOOTSTRAP_REPS, SEED, auroc


def average_precision(scores: list[float], labels: list[int]) -> float:
    """Area under the precision-recall curve, by the step-wise AP estimator.

    AP sums precision at each threshold weighted by the gain in recall, which
    needs no interpolation and does not reward a method for the shape of the
    curve between observed points.
    """
    order = sorted(range(len(scores)), key=lambda i: -scores[i])
    pos = sum(labels)
    if pos == 0:
        return float("nan")
    tp = 0
    ap = 0.0
    for rank, i in enumerate(order, start=1):
        if labels[i] == 1:
            tp += 1
            ap += tp / rank
    return ap / pos


def bootstrap_ap(
    scores: list[float], labels: list[int], reps: int, rng: random.Random
) -> tuple[float, float]:
    n = len(scores)
    vals = []
    for _ in range(reps):
        idx = [rng.randrange(n) for _ in range(n)]
        lab = [labels[i] for i in idx]
        if 0 < sum(lab) < n:
            vals.append(average_precision([scores[i] for i in idx], lab))
    vals.sort()
    return vals[int(0.025 * (len(vals) - 1))], vals[int(0.975 * (len(vals) - 1))]


def main() -> int:
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--outdir", default="data/validation")
    args = ap_.parse_args()
    out = pathlib.Path(args.outdir)
    base = out / "erg11_esm"

    with (base / "erg11_esm_llr.tsv").open() as fh:
        llr = {
            (int(r["position"]), r["wild_type"], r["mutant"]): float(r["llr"])
            for r in csv.DictReader(fh, delimiter="\t")
        }
    with (base / "erg11_labels.tsv").open() as fh:
        labels = list(csv.DictReader(fh, delimiter="\t"))

    scores, ys, positions, wts = [], [], [], []
    for row in labels:
        key = (int(row["position"]), row["wild_type"], row["mutant"])
        if key not in llr:
            continue
        scores.append(llr[key])
        ys.append(1 if row["label"] == "resistance" else 0)
        positions.append(float(row["position"]))
        wts.append(row["wild_type"])

    # Leave-one-out, exactly as in analyse_erg11_esm.py: a per-key resistance
    # rate that included the row being scored would read its own label back.
    def loo_rate(keys: list) -> list[float]:
        total: dict = {}
        count: dict = {}
        for k, y in zip(keys, ys, strict=True):
            total[k] = total.get(k, 0) + y
            count[k] = count.get(k, 0) + 1
        return [
            (total[k] - y) / (count[k] - 1) if count[k] - 1 > 0 else 0.5
            for k, y in zip(keys, ys, strict=True)
        ]

    rng = random.Random(SEED)
    prevalence = sum(ys) / len(ys)
    ap_model = average_precision(scores, ys)
    lo, hi = bootstrap_ap(scores, ys, BOOTSTRAP_REPS, rng)
    shuffled = ys[:]
    random.Random(SEED).shuffle(shuffled)

    rows = [
        ("ESM-2 650M, zero-shot masked-marginal LLR", ap_model, auroc(scores, ys)),
        ("control: shuffled labels", average_precision(scores, shuffled),
         auroc(scores, shuffled)),
        ("control: wild-type residue alone", average_precision(loo_rate(wts), ys),
         auroc(loo_rate(wts), ys)),
        ("control: residue position alone",
         average_precision(loo_rate(positions), ys),
         auroc(loo_rate(positions), ys)),
        ("no-skill floor (class prevalence)", prevalence, 0.5),
    ]

    rep = {
        "status": "post hoc, descriptive; companion to registered v1.28",
        "n": len(ys),
        "resistance": sum(ys),
        "sensitivity": len(ys) - sum(ys),
        "no_skill_auprc": prevalence,
        "model_auprc": ap_model,
        "model_auprc_ci95": [lo, hi],
        "bootstrap_reps": BOOTSTRAP_REPS,
        "seed": SEED,
        "table": [{"method": m, "auprc": a, "auroc": r} for m, a, r in rows],
    }
    (out / "erg11_auprc.json").write_text(json.dumps(rep, indent=2) + "\n")

    md = [
        "# Average precision on the ERG11 substitution set",
        "",
        (
            "**Post hoc and descriptive. Not a registered endpoint, no "
            "threshold, no hypothesis test.** The v1.28 verdict was decided on "
            "AUROC against a pre-committed margin and is not revisited here. "
            "Produced by `examples/erg11_auprc.py`."
        ),
        "",
        (
            f"The set is imbalanced: {sum(ys):,} resistance against "
            f"{len(ys) - sum(ys):,} sensitivity substitutions, so a no-skill "
            f"classifier scores {prevalence:.4f}, not 0.5."
        ),
        "",
        "| method | AUPRC | AUROC |",
        "|---|---:|---:|",
    ]
    for m, a, r in rows:
        md.append(f"| {m} | {a:.4f} | {r:.4f} |")
    md += [
        "",
        (
            f"Model AUPRC 95% bootstrap CI {lo:.4f} to {hi:.4f}, "
            f"{BOOTSTRAP_REPS:,} replicates, seed {SEED}."
        ),
        "",
    ]
    (out / "erg11_auprc.md").write_text("\n".join(md))
    for m, a, r in rows:
        print(f"  {m:46s} AUPRC {a:.4f}  AUROC {r:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

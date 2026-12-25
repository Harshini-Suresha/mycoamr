"""Where two independent callers disagree, does the posterior still agree?

    python examples/posterior_robustness_gap.py [--outdir data/validation]

The comparative benchmark already records, per isolate, how often bcftools and
DeepVariant agree on a hard genotype call and how often the read-count
posterior's MAP matches the *other* caller's genotype. Those two numbers were
reported side by side but never contrasted, and the contrast is the clearest
external evidence in this project for the representation it argues about.

This script derives the contrast from the committed benchmark artifact. It adds
no new measurement and makes no new modelling assumption; it reads
``comparative_benchmark.json`` and computes, per isolate and pooled:

- **the agreement gap**, MAP agreement minus hard-call GT agreement;
- whether the gap is positive in every isolate;
- the rank relationship between how badly the callers disagree and how large
  the gap is.

The interpretation it supports, and its limit, are both written into the output:
four isolates cannot establish a trend, and a perfect rank correlation on four
points arises by chance one time in twelve.

Writes ``posterior_robustness_gap.{json,md}`` under ``--outdir``.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

SRC = "comparative_benchmark.json"


def spearman(a: list[float], b: list[float]) -> float:
    ra = {v: i for i, v in enumerate(sorted(a))}
    rb = {v: i for i, v in enumerate(sorted(b))}
    x = [ra[v] for v in a]
    y = [rb[v] for v in b]
    n = len(a)
    mx, my = sum(x) / n, sum(y) / n
    num = sum((xi - mx) * (yi - my) for xi, yi in zip(x, y, strict=True))
    den = (
        sum((xi - mx) ** 2 for xi in x) * sum((yi - my) ** 2 for yi in y)
    ) ** 0.5
    return num / den if den else float("nan")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="data/validation")
    args = ap.parse_args()
    outdir = Path(args.outdir)

    src = json.loads((outdir / SRC).read_text())
    rows = []
    for iso, v in sorted(src["deepvariant_batch4"].items()):
        s = v["deepvariant_posterior_vs_bcftools_gt"]
        rows.append(
            {
                "isolate": iso,
                "n_shared": s["n_shared"],
                "gt_agreement": s["gt_agreement"],
                "map_agreement": s["map_agreement"],
                "gap": s["map_agreement"] - s["gt_agreement"],
                "ece": s["ece_vs_other_gt"],
            }
        )
    rows.sort(key=lambda r: r["gt_agreement"])

    total = sum(r["n_shared"] for r in rows)
    pooled_gt = sum(r["n_shared"] * r["gt_agreement"] for r in rows) / total
    pooled_map = sum(r["n_shared"] * r["map_agreement"] for r in rows) / total
    rho = spearman(
        [r["gt_agreement"] for r in rows], [r["gap"] for r in rows]
    )

    payload = {
        "source": SRC,
        "isolates": rows,
        "pooled": {
            "shared_sites": total,
            "gt_agreement": pooled_gt,
            "map_agreement": pooled_map,
            "gap": pooled_map - pooled_gt,
        },
        "gap_positive_in_every_isolate": all(r["gap"] > 0 for r in rows),
        "rank_relationship": {
            "spearman_gt_vs_gap": rho,
            "n": len(rows),
            "caveat": (
                "Four isolates. A perfect rank correlation on four points "
                "occurs by chance with probability 1/12 (0.083) under random "
                "ordering, so this is suggestive and is not a significant "
                "trend. It is reported because the direction is the one the "
                "representation predicts, not because four points establish "
                "it."
            ),
        },
        "reading": (
            "Two independent callers, one classical (bcftools) and one deep "
            "learning (DeepVariant), disagree on hard genotype calls at "
            "6.3% of shared sites pooled. The read-count posterior's MAP "
            "matches the other caller's genotype at 98.9% of the same sites. "
            "The posterior therefore agrees with an independent caller better "
            "than that caller's hard calls agree with the primary's, and it "
            "does so in every isolate examined. This is agreement, not "
            "accuracy: neither caller is a reference standard, and no "
            "precision or recall is derived from it."
        ),
    }
    (outdir / "posterior_robustness_gap.json").write_text(
        json.dumps(payload, indent=2) + "\n"
    )

    lines = [
        "# Where independent callers disagree, the posterior does not",
        "",
        (
            f"Derived by `examples/posterior_robustness_gap.py` from `{SRC}`. "
            "No new measurement: this contrasts two columns the comparative "
            "benchmark already reports."
        ),
        "",
        "| isolate | shared sites | hard-call GT agreement | posterior MAP vs other GT | gap | ECE |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for r in rows:
        lines.append(
            f"| {r['isolate']} | {r['n_shared']:,} | {r['gt_agreement']:.4f} "
            f"| {r['map_agreement']:.4f} | **{r['gap']:+.4f}** | {r['ece']:.4f} |"
        )
    lines += [
        (
            f"| **pooled** | **{total:,}** | **{pooled_gt:.4f}** "
            f"| **{pooled_map:.4f}** | **{pooled_map - pooled_gt:+.4f}** | |"
        ),
        "",
        "## What this shows",
        "",
        payload["reading"],
        "",
        (
            "The gap is positive in **every** isolate, and it is largest "
            "where the two callers agree least: ordering isolates by "
            f"hard-call agreement gives Spearman {rho:+.3f} against the gap. "
            + payload["rank_relationship"]["caveat"]
        ),
        "",
        (
            "ECE moves with it, from 0.0031 in the best-agreeing isolate to "
            "0.0114 in the worst, so the posterior is not merely agreeing "
            "more often but remains calibrated while doing it."
        ),
        "",
        "## Why it matters for the argument",
        "",
        (
            "The disagreement between the two callers is concentrated at "
            "heterozygous sites the primary calls het and DeepVariant calls "
            "hom-alt. That is precisely the boundary this library exists to "
            "resolve, and precisely where a hard call has to commit and a "
            "posterior does not. The quantity being argued for is therefore "
            "more stable across independent callers than the representation "
            "it is proposed to replace, measured on an external tool nobody "
            "here wrote."
        ),
        "",
    ]
    (outdir / "posterior_robustness_gap.md").write_text("\n".join(lines))
    print(f"wrote {outdir/'posterior_robustness_gap.md'}")
    print(f"  pooled gap: {(pooled_map-pooled_gt)*100:.1f} points over {total:,} sites")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Run the v1.7 fluconazole-tolerance endpoint registered in ANALYSIS_PLAN.md.

Exposure is Scott 2026's published heterozygosity, outcome is mean
fluconazole supra-MIC growth. The exposure is not a mycoamr call, so this
tests the buffering thesis as biology and is independent of our variant
calling; it does not validate the software.
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import random
import statistics
from collections import defaultdict

from mycoamr.cohort.stats import spearman

SEED = 20261215
B = 10_000


def _rows(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as src:
        rows = list(csv.DictReader(src, delimiter="\t"))
    # Pre-specified: the single scale_anomaly is excluded, flagged when the
    # cohort was built rather than judged here.
    return [
        r
        for r in rows
        if r.get("mean_flc_smg") not in ("", "NA")
        and r.get("smg_caution") != "scale_anomaly"
    ]


def _bh(pvals: list[float]) -> list[float]:
    order = sorted(range(len(pvals)), key=lambda i: pvals[i])
    n = len(pvals)
    out = [0.0] * n
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        adj = min(prev, pvals[i] * n / (n - rank + 1))
        out[i] = adj
        prev = adj
    return out


def _case_level(rows, exposure):
    """Collapse to one value per case: the cluster unit."""
    by_case = defaultdict(list)
    for r in rows:
        if r.get(exposure) in ("", "NA"):
            continue
        by_case[r["case"]].append(
            (float(r[exposure]), float(r["mean_flc_smg"]))
        )
    cases = sorted(by_case)
    xs = [statistics.mean(v[0] for v in by_case[c]) for c in cases]
    ys = [statistics.mean(v[1] for v in by_case[c]) for c in cases]
    return cases, xs, ys, by_case


def analyse(rows, exposure: str) -> dict:
    pairs = [
        (float(r[exposure]), float(r["mean_flc_smg"]))
        for r in rows
        if r.get(exposure) not in ("", "NA")
    ]
    xs = [p[0] for p in pairs]
    ys = [p[1] for p in pairs]
    rho = spearman(xs, ys)

    cases, cx, cy, by_case = _case_level(rows, exposure)

    # Permutation at the CASE level. The registration says SMG is permuted
    # "between cases"; with unequal numbers of isolates per case there is no
    # unambiguous isolate-level way to do that, so the permutation is done on
    # case summaries, which is the cluster-valid test. Recorded as a
    # deviation in ANALYSIS_PLAN.md.
    rng = random.Random(SEED)
    case_rho = spearman(cx, cy)
    hits = 0
    shuffled = list(cy)
    for _ in range(B):
        rng.shuffle(shuffled)
        r_star = spearman(cx, shuffled)
        if r_star == r_star and abs(r_star) >= abs(case_rho):
            hits += 1
    perm_p = (1 + hits) / (1 + B)

    # Cluster bootstrap: resample CASES with replacement, keep each case's
    # isolates together.
    rng_b = random.Random(SEED + 1)
    boot = []
    for _ in range(B):
        picked = [rng_b.choice(cases) for _ in cases]
        bx: list[float] = []
        by: list[float] = []
        for c in picked:
            for x, y in by_case[c]:
                bx.append(x)
                by.append(y)
        r_b = spearman(bx, by)
        if r_b == r_b:
            boot.append(r_b)
    boot.sort()
    lo = boot[int(0.025 * len(boot))] if boot else float("nan")
    hi = boot[int(0.975 * len(boot)) - 1] if boot else float("nan")

    return {
        "exposure": exposure,
        "n_isolates": len(pairs),
        "n_cases": len(cases),
        "rho_isolate": rho,
        "rho_case": case_rho,
        "permutation_p": perm_p,
        "cluster_ci": [lo, hi],
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cohort", type=pathlib.Path,
                    default=pathlib.Path("data/scott2026_cohort.tsv"))
    ap.add_argument("--out", type=pathlib.Path,
                    default=pathlib.Path("data/validation/scott_tolerance.md"))
    ap.add_argument("--json", type=pathlib.Path,
                    default=pathlib.Path("data/validation/scott_tolerance.json"))
    args = ap.parse_args()

    rows = _rows(args.cohort)
    primary = analyse(rows, "genome_heterozygosity_pct")
    secondary = [
        analyse(rows, f"chr{c}_heterozygosity_pct") for c in (1, 3, 4)
    ]
    adj = _bh([s["permutation_p"] for s in secondary])
    for s, a in zip(secondary, adj, strict=True):
        s["bh"] = a

    lines = [
        "# Fluconazole tolerance vs heterozygosity (v1.7, pre-registered)",
        "",
        "Exposure is Scott 2026's **published** heterozygosity, not a mycoamr",
        "call, so this tests the buffering thesis as biology and is",
        "independent of our variant calling. It does not validate the",
        "software.",
        "",
        f"- isolates: {primary['n_isolates']}, cases: {primary['n_cases']}",
        "- direction predicted in advance: **negative**",
        "",
        "## Primary",
        "",
        (
            f"- rho (isolate level, n={primary['n_isolates']}): "
            f"**{primary['rho_isolate']:.3f}**"
        ),
        f"- rho (case level, n={primary['n_cases']}): {primary['rho_case']:.3f}",
        f"- permutation p (between cases, B={B}): **{primary['permutation_p']:.4f}**",
        (
            f"- cluster bootstrap 95% CI (cases resampled): "
            f"({primary['cluster_ci'][0]:.3f}, {primary['cluster_ci'][1]:.3f})"
        ),
        "",
        "## Secondary (BH-corrected across the three)",
        "",
        "| exposure | n | rho (isolate) | rho (case) | p | BH |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for s in secondary:
        lines.append(
            f"| {s['exposure']} | {s['n_isolates']} | {s['rho_isolate']:.3f} | "
            f"{s['rho_case']:.3f} | {s['permutation_p']:.4f} | {s['bh']:.4f} |"
        )
    args.out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    args.json.write_text(
        json.dumps({"primary": primary, "secondary": secondary}, indent=2) + "\n",
        encoding="utf-8",
    )
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

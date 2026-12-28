"""Score ANALYSIS_PLAN.md v1.39: does the posterior carry information?

    python examples/score_v139_brier.py [--outdir data/validation]

v1.36 showed the posterior's accuracy does not track isolate difficulty. It
could not show the posterior knows anything: an information-free constant
passes its criteria, as data/validation/v136_null_audit.md demonstrates.

This endpoint uses the multiclass Brier score, a strictly proper scoring rule,
against climatology -- the isolate's own empirical genotype frequencies, the
best constant there is, fitted in-sample on the data it is scored against. A
constant predictor is climatology, so it scores exactly 0 and fails by
construction rather than by luck.

Written and tested on synthetic data before being run on a single isolate.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import statistics
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "examples"))

GT_ORDER = ("0/0", "0/1", "1/1")
RESAMPLES = 10_000
SEED = 20261228
MIN_ADVANTAGE = 24  # v1.36's bar, reused unchanged


def brier(probs: tuple[float, float, float], truth_index: int) -> float:
    """Multiclass Brier score for one site: sum of squared error."""
    return sum((p - (1.0 if i == truth_index else 0.0)) ** 2
               for i, p in enumerate(probs))


def climatology(truths: list[int]) -> tuple[float, float, float]:
    """The best constant predictor: the empirical genotype frequencies.

    Fitted in-sample, which favours the comparator and not mycoamr. Among
    constant vectors this minimises the Brier score, so beating it cannot be
    achieved by a predictor that ignores the data.
    """
    n = len(truths)
    return tuple(truths.count(i) / n for i in range(3))  # type: ignore[return-value]


def score_isolate(posteriors: list[tuple[float, float, float]],
                  truths: list[int]) -> dict:
    """Brier skill of the posterior against climatology for one isolate."""
    if len(posteriors) != len(truths):
        raise ValueError("posteriors and truths differ in length")
    if not truths:
        raise ValueError("no scored sites")
    clim = climatology(truths)
    b_post = statistics.fmean(brier(p, t) for p, t in zip(posteriors, truths, strict=True))
    b_clim = statistics.fmean(brier(clim, t) for t in truths)
    # A degenerate isolate (every site the same genotype) gives climatology a
    # perfect score and no skill is definable. Reported, never silently zeroed.
    bss = None if b_clim == 0 else 1.0 - b_post / b_clim
    return {"n_sites": len(truths), "brier_posterior": b_post,
            "brier_climatology": b_clim, "bss": bss}


def bootstrap_mean_ci(values: list[float], *, resamples: int = RESAMPLES,
                      seed: int = SEED) -> tuple[float, float]:
    """Percentile CI on the mean, resampling isolates."""
    rng = random.Random(seed)
    n = len(values)
    means = sorted(statistics.fmean(rng.choices(values, k=n))
                   for _ in range(resamples))
    return means[int(0.025 * resamples)], means[int(0.975 * resamples) - 1]


def load_sites(path: Path):
    from comparative_benchmark import _load_pass_sites
    return _load_pass_sites(path)


def collect(primary: Path, deepvariant: Path):
    """Posterior vectors and proxy-truth indices at shared scored sites."""
    from mycoamr.zygosity.posterior import posterior_from_counts

    first = load_sites(deepvariant)
    second = load_sites(primary)
    cache: dict[tuple[int, int], tuple[float, float, float]] = {}
    posteriors, truths = [], []
    for site in sorted(set(first) & set(second), key=repr):
        gt_dv, ref, alt = first[site]
        gt_pr, _, _ = second[site]
        if gt_dv not in GT_ORDER or gt_pr not in GT_ORDER:
            continue
        key = (ref, alt)
        if key not in cache:
            cache[key] = posterior_from_counts(ref, alt).as_tuple()
        posteriors.append(cache[key])
        truths.append(GT_ORDER.index(gt_pr))
    return posteriors, truths


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="data/validation")
    ap.add_argument("--isolates", default="data/validation/v136_isolates.json")
    args = ap.parse_args()

    data = json.loads(Path(args.isolates).read_text())
    rows = data["isolates"] if isinstance(data, dict) and "isolates" in data else data
    rows = rows if isinstance(rows, list) else list(rows.values())

    per_isolate, failures = {}, []
    for row in rows:
        name = row["isolate"]
        try:
            posteriors, truths = collect(Path(row["primary"]),
                                         Path(row["deepvariant"]))
            per_isolate[name] = score_isolate(posteriors, truths)
        except Exception as err:  # reported, never replaced
            failures.append({"isolate": name, "error": repr(err)[:200]})

    skills = [v["bss"] for v in per_isolate.values() if v["bss"] is not None]
    lo, hi = bootstrap_mean_ci(skills) if skills else (float("nan"),) * 2
    n_adv = sum(1 for s in skills if s > 0)

    thresholds = {
        "ci_lower_above_0": {"required": True, "value": lo, "met": lo > 0},
        "advantage_count": {"required": MIN_ADVANTAGE, "value": n_adv,
                            "of": len(rows), "met": n_adv >= MIN_ADVANTAGE},
    }
    verdict = ("POSITIVE" if all(t["met"] for t in thresholds.values())
               else "NEGATIVE")

    out = {
        "registration": "ANALYSIS_PLAN.md v1.39",
        "plan_sha256": hashlib.sha256(
            (REPO / "ANALYSIS_PLAN.md").read_bytes()).hexdigest(),
        "n_isolates": len(per_isolate),
        "n_expected": len(rows),
        "failures": failures,
        "primary": {"metric": "multiclass Brier score",
                    "comparator": "per-isolate climatology",
                    "mean_bss": statistics.fmean(skills) if skills else None,
                    "ci95": [lo, hi], "resamples": RESAMPLES, "seed": SEED},
        "thresholds": thresholds,
        "verdict": verdict,
        "per_isolate": per_isolate,
    }
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "v139_brier.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"{verdict}: mean BSS {out['primary']['mean_bss']:.4f}, "
          f"CI {lo:.4f}-{hi:.4f}, positive in {n_adv}/{len(rows)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

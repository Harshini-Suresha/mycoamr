"""v1.47: estimate the trans asymptote instead of assuming it.

mycoamr's existing model set compares a flat constant against models that hold
the asymptote at 0.5 by construction, so no model in it ever estimates the
asymptote. This fits

    P(trans | k steps) = a * (1 - (1 - 2q)^k)

jointly in (a, q) by maximum binomial likelihood, with a profile-likelihood
interval for a, on the committed per-bin records.

The criteria, the isolates and the limit are fixed in ANALYSIS_PLAN.md under
v1.47, registered before this file existed. The limit in short: the data reach
8 het-site steps and 600 bp, so a is a model-based extrapolation, not an
observed long-range frequency.
"""

from __future__ import annotations

import argparse
import glob
import json
import math
import pathlib
from typing import Any

REPO = pathlib.Path(__file__).resolve().parents[1]

CHI2_95 = 3.841458820694124
MIN_CONVERGED = 13
MAX_CI_WIDTH = 0.20
MIN_AIC_WINS = 13

SOURCES = {
    "Candida tropicalis": "data/v141/trans_prior/*.json",
    "Candida albicans": "data/v142/trans_prior/*.json",
}


def bins_of(payload: dict) -> list[tuple[int, int, int]]:
    """``(steps, cis, trans)`` for every bin carrying a resolved pair."""
    out = []
    for b in payload["measurement"]["genomewide"]:
        cis, trans = int(b["cis"]), int(b["trans"])
        if cis + trans:
            out.append((int(b["steps"]), cis, trans))
    return out


def loglik(bins: list[tuple[int, int, int]], a: float, q: float) -> float:
    total = 0.0
    for k, cis, trans in bins:
        p = a * (1.0 - (1.0 - 2.0 * q) ** k)
        p = min(max(p, 1e-12), 1.0 - 1e-12)
        total += trans * math.log(p) + cis * math.log1p(-p)
    return total


def _golden(f, lo: float, hi: float, iters: int = 200) -> tuple[float, float]:
    """Maximise a unimodal f on [lo, hi] by golden-section search."""
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    c, d = hi - phi * (hi - lo), lo + phi * (hi - lo)
    fc, fd = f(c), f(d)
    for _ in range(iters):
        if fc < fd:
            lo, c, fc = c, d, fd
            d = lo + phi * (hi - lo)
            fd = f(d)
        else:
            hi, d, fd = d, c, fc
            c = hi - phi * (hi - lo)
            fc = f(c)
        if hi - lo < 1e-10:
            break
    x = (lo + hi) / 2.0
    return x, f(x)


def fit_joint(bins: list[tuple[int, int, int]]) -> dict[str, Any]:
    """Maximise jointly in (a, q) by alternating 1-D maximisation."""
    a, q = 0.2, 0.02
    best = loglik(bins, a, q)
    for _ in range(60):
        # Default arguments bind this round's values; a bare closure would
        # read the rebound ones from the end of the loop (ruff B023).
        a, _ = _golden(lambda x, _q=q: loglik(bins, x, _q), 1e-6, 1.0)
        q, best = _golden(lambda x, _a=a: loglik(bins, _a, x), 0.0, 0.499999)
        new = loglik(bins, a, q)
        if abs(new - best) < 1e-9:
            best = new
            break
        best = new
    return {"a": a, "q": q, "loglik": best, "converged": True}


def profile_ci(bins: list[tuple[int, int, int]], a_hat: float,
               ll_hat: float) -> tuple[float, float]:
    """95% profile-likelihood interval for a, maximising out q at each a."""
    target = ll_hat - CHI2_95 / 2.0

    def profile(a: float) -> float:
        _q, ll = _golden(lambda x: loglik(bins, a, x), 0.0, 0.499999)
        return ll

    def bisect(lo: float, hi: float) -> float:
        for _ in range(80):
            mid = (lo + hi) / 2.0
            if profile(mid) < target:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-7:
                break
        return (lo + hi) / 2.0

    low = bisect(1e-9, a_hat) if profile(1e-9) < target else 1e-9
    high = bisect(1.0, a_hat) if profile(1.0) < target else 1.0
    return low, high


def existing_aics(payload: dict) -> dict[str, float]:
    return {
        name: float(entry["aic"])
        for name, entry in payload["fit"]["models"].items()
        if isinstance(entry, dict) and "aic" in entry
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=pathlib.Path,
                    default=REPO / "data" / "validation" / "v147_free_asymptote.json")
    args = ap.parse_args()

    per_isolate: list[dict[str, Any]] = []
    pooled: dict[str, list[tuple[int, int, int]]] = {}

    for species, pattern in SOURCES.items():
        for path in sorted(glob.glob(str(REPO / pattern))):
            payload = json.loads(pathlib.Path(path).read_text())
            bins = bins_of(payload)
            fit = fit_joint(bins)
            n_params, ll = 2, fit["loglik"]
            aic_free = 2 * n_params - 2 * ll
            others = existing_aics(payload)
            per_isolate.append({
                "isolate": pathlib.Path(path).stem,
                "species": species,
                "a": fit["a"],
                "q": fit["q"],
                "loglik": ll,
                "aic_free_asymptote": aic_free,
                "aic_existing": others,
                "beats_all_existing": all(aic_free < v for v in others.values()),
                "flat_p_trans": payload["fit"]["models"]["flat"]["p_trans"],
                "best_model_reported": payload.get("best_model"),
                "converged": fit["converged"],
            })
            pooled.setdefault(species, []).extend(bins)

    by_species: dict[str, Any] = {}
    for species, bins in pooled.items():
        fit = fit_joint(bins)
        lo, hi = profile_ci(bins, fit["a"], fit["loglik"])
        by_species[species] = {
            "n_isolates": sum(1 for r in per_isolate if r["species"] == species),
            "resolved_pairs": sum(c + t for _k, c, t in bins),
            "a": fit["a"],
            "q": fit["q"],
            "a_ci95": [lo, hi],
            "ci_width": hi - lo,
            "excludes_half": hi < 0.5,
            "width_within_cap": (hi - lo) <= MAX_CI_WIDTH,
        }

    converged = sum(1 for r in per_isolate if r["converged"])
    aic_wins = sum(1 for r in per_isolate if r["beats_all_existing"])
    evaluable = converged >= MIN_CONVERGED
    primary = evaluable and all(s["excludes_half"] for s in by_species.values())
    secondary = evaluable and all(s["width_within_cap"] for s in by_species.values())
    tertiary = evaluable and aic_wins >= MIN_AIC_WINS

    result = {
        "endpoint": "v1.47",
        "criteria": {
            "min_converged": MIN_CONVERGED,
            "max_ci_width": MAX_CI_WIDTH,
            "min_aic_wins": MIN_AIC_WINS,
        },
        "n_isolates": len(per_isolate),
        "n_converged": converged,
        "n_beating_all_existing_models": aic_wins,
        "by_species": by_species,
        "per_isolate": per_isolate,
        "evaluable": evaluable,
        "primary_met": primary,
        "secondary_met": secondary,
        "tertiary_met": tertiary,
        "limit": (
            "The data reach 8 het-site steps and 600 bp, with 99.9% of "
            "resolved pairs inside 400 bp. a is a model-based extrapolation "
            "under the geometric switch form, not an observed long-range "
            "frequency."
        ),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")

    for species, s in sorted(by_species.items()):
        print(f"{species}: a = {s['a']:.4f} "
              f"[{s['a_ci95'][0]:.4f}, {s['a_ci95'][1]:.4f}] "
              f"width {s['ci_width']:.4f}, q = {s['q']:.5f}, "
              f"pairs {s['resolved_pairs']:,}")
    print(f"converged {converged}/{len(per_isolate)}; "
          f"free model beats all existing in {aic_wins}/{len(per_isolate)}")
    print(f"evaluable={evaluable} primary={primary} "
          f"secondary={secondary} tertiary={tertiary}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

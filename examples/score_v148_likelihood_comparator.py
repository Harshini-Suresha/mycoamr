"""v1.48: is the posterior better than the genotype likelihoods the caller gives?

Section 3.4 scores the genotype posterior against how well two hard callers
agree, and against a crude allele-fraction rule. Neither is the comparator a
reviewer reaches for. Every modern caller already emits per-genotype
likelihoods in the ``PL`` field, and those predict exactly what our posterior
predicts.

If the caller's own PL is as well calibrated as the beta-binomial posterior,
the posterior adds nothing at the genotype level and the paper must say so.
Criteria, isolates, sites and both comparator variants are fixed in
ANALYSIS_PLAN.md under v1.48, including which variant is primary -- the
prior-matched one, because scoring our posterior against a flat-prior
likelihood would credit us for the prior rather than the model.
"""

from __future__ import annotations

import argparse
import gzip
import json
import pathlib
import sys
from typing import Any

REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

ACCESSIONS = ("SRR1542425", "SRR1544598", "SRR1544616", "SRR1544621")
MIN_SITES = 5_000
MIN_ISOLATES = 3
STATES = ("hom_ref", "het", "hom_alt")


def _open(path: pathlib.Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def _gt_index(gt: str) -> int | None:
    """0/0 -> 0, 0/1 -> 1, 1/1 -> 2; anything else is unusable."""
    a = gt.replace("|", "/").split("/")
    if len(a) != 2 or not all(x.isdigit() for x in a):
        return None
    lo, hi = sorted(int(x) for x in a)
    if hi > 1:
        return None
    return {(0, 0): 0, (0, 1): 1, (1, 1): 2}[(lo, hi)]


def read_calls(path: pathlib.Path, *, want_pl: bool) -> dict[tuple[str, int], Any]:
    """Biallelic SNV calls keyed by (chrom, pos)."""
    out: dict[tuple[str, int], Any] = {}
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            ref, alt = f[3], f[4]
            if len(ref) != 1 or len(alt) != 1 or alt == ".":
                continue
            call = dict(zip(f[8].split(":"), f[9].split(":"), strict=False))
            gi = _gt_index(call.get("GT", ""))
            if gi is None:
                continue
            if not want_pl:
                out[(f[0], int(f[1]))] = gi
                continue
            ad, pl = call.get("AD", ""), call.get("PL", "")
            if ad.count(",") != 1 or pl.count(",") != 2:
                continue
            try:
                r, a = (int(x) for x in ad.split(","))
                pls = [int(x) for x in pl.split(",")]
            except ValueError:
                continue
            out[(f[0], int(f[1]))] = {"ref": r, "alt": a, "pl": pls}
    return out


def pl_to_probs(pls: list[int],
                priors: tuple[float, float, float] | None) -> list[float]:
    """``10^(-PL/10)`` normalised, optionally with the library's own priors."""
    lik = [10.0 ** (-x / 10.0) for x in pls]
    if priors is not None:
        lik = [v * p for v, p in zip(lik, priors, strict=True)]
    s = sum(lik)
    return [v / s for v in lik] if s > 0 else [1 / 3, 1 / 3, 1 / 3]


def brier(probs: list[float], truth: int) -> float:
    return sum((p - (1.0 if i == truth else 0.0)) ** 2
               for i, p in enumerate(probs))


def bootstrap_ci(values: list[float], seed: int = 20261230,
                 draws: int = 10_000) -> tuple[float, float]:
    import random
    rng = random.Random(seed)
    n = len(values)
    means = sorted(sum(rng.choice(values) for _ in range(n)) / n
                   for _ in range(draws))
    return (means[int(0.025 * draws)], means[int(0.975 * draws)])


def main() -> int:
    from mycoamr.zygosity.posterior import DEFAULT_PRIORS, posterior_from_counts

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--vcf-dir", type=pathlib.Path,
                    default=REPO / "data" / "batch4" / "vcf")
    ap.add_argument("--dv-dir", type=pathlib.Path,
                    default=REPO / "data" / "validation" / "deepvariant_batch4")
    ap.add_argument("--out", type=pathlib.Path,
                    default=REPO / "data" / "validation" / "v148_likelihood_comparator.json")
    args = ap.parse_args()

    priors = tuple(DEFAULT_PRIORS)
    per_isolate: list[dict[str, Any]] = []

    for run in ACCESSIONS:
        vcf = args.vcf_dir / f"{run}.csq.vcf.gz"
        dv = args.dv_dir / f"{run}.deepvariant.vcf.gz"
        if not vcf.exists() or not dv.exists():
            per_isolate.append({"run": run, "status": "missing"})
            continue
        ours = read_calls(vcf, want_pl=True)
        truth = read_calls(dv, want_pl=False)
        shared = sorted(set(ours) & set(truth))

        b_my = b_b1 = b_b2 = 0.0
        for key in shared:
            rec = ours[key]
            t = truth[key]
            post = posterior_from_counts(rec["ref"], rec["alt"], priors=priors)
            b_my += brier(list(post.as_tuple()), t)
            b_b1 += brier(pl_to_probs(rec["pl"], priors), t)
            b_b2 += brier(pl_to_probs(rec["pl"], None), t)

        n = len(shared)
        per_isolate.append({
            "run": run,
            "status": "measured",
            "shared_sites": n,
            "meets_site_floor": n >= MIN_SITES,
            "brier_mycoamr": (b_my / n) if n else None,
            "brier_pl_prior_matched": (b_b1 / n) if n else None,
            "brier_pl_flat": (b_b2 / n) if n else None,
            "diff_vs_prior_matched": ((b_b1 - b_my) / n) if n else None,
            "diff_vs_flat": ((b_b2 - b_my) / n) if n else None,
        })
        r = per_isolate[-1]
        print(f"{run}: n={n:,} mycoamr={r['brier_mycoamr']:.5f} "
              f"PL-matched={r['brier_pl_prior_matched']:.5f} "
              f"PL-flat={r['brier_pl_flat']:.5f} "
              f"diff={r['diff_vs_prior_matched']:+.5f}")

    usable = [r for r in per_isolate
              if r.get("status") == "measured" and r.get("meets_site_floor")]
    evaluable = len(usable) >= MIN_ISOLATES

    def verdict(field: str) -> dict[str, Any]:
        diffs = [r[field] for r in usable]
        if not diffs:
            return {"met": False, "ci95": None, "n_ahead": 0}
        lo, hi = bootstrap_ci(diffs)
        ahead = sum(1 for d in diffs if d > 0)
        return {
            "mean_diff": sum(diffs) / len(diffs),
            "ci95": [lo, hi],
            "n_ahead": ahead,
            "met": bool(evaluable and lo > 0 and ahead >= 3),
        }

    primary = verdict("diff_vs_prior_matched")
    secondary = verdict("diff_vs_flat")

    result = {
        "endpoint": "v1.48",
        "comparator": "bcftools PL, the caller's own genotype likelihoods",
        "truth": "DeepVariant genotype at the same site",
        "criteria": {"min_sites_per_isolate": MIN_SITES,
                     "min_isolates": MIN_ISOLATES,
                     "min_ahead": 3,
                     "ci_lower_above": 0.0},
        "states": list(STATES),
        "priors": list(priors),
        "per_isolate": per_isolate,
        "n_usable": len(usable),
        "evaluable": evaluable,
        "primary_prior_matched": primary,
        "secondary_flat": secondary,
        "primary_met": primary["met"],
        "secondary_met": secondary["met"],
        "dependence": (
            "Both predictors derive from the same reads, and bcftools produced "
            "both the depths the posterior uses and the likelihoods the "
            "comparator uses. Not an independent-data comparison: it asks "
            "whether the model extracts more from the same evidence than the "
            "caller's own likelihood does."
        ),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")

    print(f"\nusable {len(usable)}/{len(ACCESSIONS)} evaluable={evaluable}")
    for name, v in (("primary (prior-matched)", primary), ("secondary (flat)", secondary)):
        if v.get("ci95"):
            print(f"{name}: mean diff {v['mean_diff']:+.5f} "
                  f"CI [{v['ci95'][0]:+.5f}, {v['ci95'][1]:+.5f}] "
                  f"ahead {v['n_ahead']}/{len(usable)} met={v['met']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

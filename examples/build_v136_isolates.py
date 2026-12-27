"""Build data/validation/v136_isolates.json, the input score_v136_slope.py reads.

    python examples/build_v136_isolates.py [--outdir data/validation]

This only assembles inputs. It computes no verdict and applies no threshold:
the registered rule lives in examples/score_v136_slope.py, which was written
before any of these isolates was called and must not be touched now that the
calls exist.

Per isolate it reports gt_agreement and map_agreement from
comparative_benchmark.deepvariant_panel, the same function and the same
posterior that produced the original four isolates' numbers, so the 24 new
isolates are measured exactly as the 4 were.

The 28 isolates are those ANALYSIS_PLAN.md v1.36 fixed before calling: 24 new,
plus 4 on which DeepVariant had already been run. Three of those 4 are Coste
2007. The user has asked that the Coste cohort not be used as validation, and
chose on 2026-12-27 to score as registered rather than drop them, so they are
included here and the output records that dependence explicitly rather than
leaving it to be discovered in the provenance.

An isolate whose call is missing is reported in "failures" and is NOT replaced
by another, which the registration forbids.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from comparative_benchmark import deepvariant_panel

REPO = Path(__file__).resolve().parent.parent

# The 24 fixed by the registration, in the order the plan lists them.
NEW_24 = ["SRR11235415", "SRR11235420", "SRR11235431", "SRR11235432", "SRR11347407", "SRR11347408", "SRR11347409", "SRR11347413", "SRR12130697", "SRR12969466", "SRR12969469", "SRR12969475", "SRR12969476", "SRR12969478", "SRR13587587", "SRR13587591", "SRR13587609", "SRR13587615", "SRR13587617", "SRR13587623", "SRR13587668", "SRR13587728", "SRR13587756", "SRR13587758"]

# The 4 already called, with the primary VCFs score_deepvariant_truth.py used.
PRIOR_4 = {
    "SRR33436583": "data/scott2026/calling/results/SRR33436583.csq.vcf.gz",
    "SRR33614964": "data/coste2007/vcf/SRR33614964.csq.vcf.gz",
    "SRR33614966": "data/coste2007/vcf/SRR33614966.csq.vcf.gz",
    "SRR33614967": "data/coste2007/vcf/SRR33614967.csq.vcf.gz",
}
COSTE = {r for r, p in PRIOR_4.items() if "coste2007" in p}


def find_primary(run: str) -> Path | None:
    """Locate the bcftools primary call for one run."""
    if run in PRIOR_4:
        p = REPO / PRIOR_4[run]
        return p if p.exists() else None
    hits = sorted(REPO.glob(f"data/**/{run}.csq.vcf.gz"))
    # Prefer the matched_substitution cohort, the primary calling set these
    # isolates belong to, over incidental copies under kaggle_downloads.
    hits.sort(key=lambda p: ("matched_substitution" not in str(p), str(p)))
    return hits[0] if hits else None


def find_deepvariant(run: str) -> Path | None:
    for pattern in (
        f"data/validation/v136_wave/batch_*/{run}.deepvariant.vcf.gz",
        f"data/validation/deepvariant_*/{run}.deepvariant.vcf.gz",
    ):
        hits = sorted(REPO.glob(pattern))
        if hits:
            return hits[0]
    return None


def study_of(run: str) -> str:
    """Accession-prefix group, a proxy for study.

    The registration asks for per-study spread because the original 4 and the
    new 24 come from different studies. Runs of one BioProject share an
    accession prefix, so the prefix groups them without inventing metadata.
    """
    return run[:6]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="data/validation")
    args = ap.parse_args()
    outdir = REPO / args.outdir

    isolates, failures = [], []
    for run in NEW_24 + sorted(PRIOR_4):
        primary = find_primary(run)
        dv = find_deepvariant(run)
        if primary is None or dv is None:
            missing = "primary" if primary is None else "deepvariant"
            failures.append({"run": run, "error": f"{missing} VCF absent"})
            print(f"  {run}: MISSING {missing}", flush=True)
            continue
        panel = deepvariant_panel(primary, dv, isolate=run)
        c = panel["deepvariant_posterior_vs_bcftools_gt"]
        isolates.append(
            {
                "isolate": run,
                "study": study_of(run),
                "n_shared": c["n_shared"],
                "n_scored": c["n_scored"],
                "gt_agreement": c["gt_agreement"],
                "map_agreement": c["map_agreement"],
                "primary": str(primary.relative_to(REPO)),
                "deepvariant": str(dv.relative_to(REPO)),
                "cohort_excluded_by_user": run in COSTE,
            }
        )
        print(
            f"  {run}: gt={c['gt_agreement']:.4f} map={c['map_agreement']:.4f} "
            f"n={c['n_scored']}",
            flush=True,
        )

    payload = {
        "registration": "ANALYSIS_PLAN.md v1.36",
        "n_isolates": len(isolates),
        "n_expected": 28,
        "isolates": isolates,
        "failures": failures,
        "coste_dependence": {
            "runs": sorted(COSTE),
            "note": (
                "Three of the 28 come from Coste 2007, a cohort the user asked "
                "not be used as validation. Scored as registered at the user's "
                "explicit choice; this must be stated wherever the result is "
                "reported, not left in the provenance."
            ),
        },
    }
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "v136_isolates.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    print(f"\n  wrote {len(isolates)} isolates, {len(failures)} failures")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

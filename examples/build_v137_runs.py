"""Turn v1.37's called VCFs into the scorer's input.

    python examples/build_v137_runs.py --vcf-root data/v137/calling

Implements ANALYSIS_PLAN.md v1.37 and its 2026-12-26 addendum, plan SHA-256
``f3b24123c5ee4cd2667a5604694bf126a6b60707ef86977815e23217e778c5c8``. It
computes no statistic and reaches no verdict: that is
``examples/score_v137_loh_selection.py``, which was committed before this and
cannot see anything decided here.

Per run, for each locus set:

* the denominator is **fixed** -- 10 azole loci, 4 control loci -- so a locus
  with no called resistance variant contributes 0, per the addendum. The
  statistic is a per-run burden, not a per-variant average.
* a locus with several variants takes the **maximum** P(no wild-type copy),
  because the question at a locus is whether its wild-type copy is gone.

The addendum also makes two companions mandatory, because absent loci scoring
0 means a run with more azole-locus variants scores higher with no zygosity
change at all, and fluconazole selection is expected to produce exactly that:

* ``n_azole_loci_with_variant`` -- how much of the burden is variant count;
* ``p_no_wild_type_azole_conditional`` -- the mean over loci that *do* carry a
  variant, which is the part that is actually about zygosity. ``None`` when a
  run has no azole-locus variant at all, and averaged only over runs where it
  is defined.

Arm assignment is read from ``data/validation/v137_cohort.json`` and never
inferred from a filename. A run in the cohort with no VCF is recorded as a
failure and is **not** replaced.

Writes ``v137_runs.json`` under ``--outdir``.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from mycoamr.annotate import ResistanceIndex
from mycoamr.cohort.metrics import SPECIES, analyse, resistance_calls
from mycoamr.databases import fungamr

PLAN_SHA = "f3b24123c5ee4cd2667a5604694bf126a6b60707ef86977815e23217e778c5c8"

AZOLE_LOCI = ("CDR1", "CDR2", "ERG11", "ERG251", "ERG3", "ERG6", "MDR1", "MRR1", "TAC1", "UPC2")
CONTROL_LOCI = ("FCY1", "FCY2", "FKS1", "FUR1")


def locus_maxima(result, loci: tuple[str, ...]) -> dict[str, float]:
    """Highest P(no wild-type copy) per locus, for loci that carry a variant.

    Loci absent from the return value carry no called resistance variant. The
    caller supplies the fixed denominator; this function does not, so that the
    "absent contributes 0" rule lives in exactly one place.
    """
    matched = resistance_calls(result.calls)
    if len(matched) != len(result.buffering):
        raise ValueError("call/estimate length mismatch")
    wanted = {g.upper() for g in loci}
    best: dict[str, float] = {}
    for call, estimate in zip(matched, result.buffering, strict=True):
        gene = call.canonical_gene or getattr(call.call, "gene", None)
        if gene is None:
            continue
        key = str(gene).upper()
        if key not in wanted:
            continue
        value = float(estimate.probability)
        if key not in best or value > best[key]:
            best[key] = value
    return best


def summarise(result, loci: tuple[str, ...]) -> dict[str, object]:
    """Fixed-denominator mean, plus the conditional mean and the locus count."""
    best = locus_maxima(result, loci)
    fixed_mean = sum(best.values()) / len(loci)
    conditional = sum(best.values()) / len(best) if best else None
    return {
        "mean": fixed_mean,
        "conditional_mean": conditional,
        "n_loci_with_variant": len(best),
        "per_locus": {k: best[k] for k in sorted(best)},
    }


def find_vcf(root: Path, run: str) -> Path | None:
    """The VCF for one run, or None. Deepest match wins ties deterministically."""
    hits = sorted(
        (p for p in root.rglob("*.vcf*") if p.name.startswith(run) and p.is_file()),
        key=lambda p: (len(p.parts), p.as_posix()),
    )
    return hits[0] if hits else None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf-root", type=Path, default=Path("data/v137/calling"))
    parser.add_argument("--outdir", type=Path, default=Path("data/validation"))
    parser.add_argument("--cohort", type=Path, default=None)
    parser.add_argument("--records", type=Path, default=None)
    args = parser.parse_args()

    cohort_path = args.cohort or args.outdir / "v137_cohort.json"
    cohort = json.loads(cohort_path.read_text(encoding="utf-8"))

    records, _ = fungamr.load(args.records)
    index = ResistanceIndex(records, SPECIES)

    runs: list[dict[str, object]] = []
    failures: list[dict[str, str]] = []

    for entry in cohort["runs"]:
        run, arm = entry["run"], entry["arm"]
        vcf = find_vcf(args.vcf_root, run)
        if vcf is None:
            failures.append({"run": run, "arm": arm, "reason": "no VCF found"})
            continue
        try:
            result = analyse(run, vcf, index)
        except Exception as exc:  # one bad VCF must not end the sweep
            failures.append(
                {"run": run, "arm": arm, "reason": f"{type(exc).__name__}: {exc}"}
            )
            continue
        azole = summarise(result, AZOLE_LOCI)
        control = summarise(result, CONTROL_LOCI)
        runs.append(
            {
                "run": run,
                "arm": arm,
                "vcf": vcf.as_posix(),
                "p_no_wild_type_azole": azole["mean"],
                "p_no_wild_type_control": control["mean"],
                "p_no_wild_type_azole_conditional": azole["conditional_mean"],
                "n_azole_loci_with_variant": azole["n_loci_with_variant"],
                "n_control_loci_with_variant": control["n_loci_with_variant"],
                "azole_per_locus": azole["per_locus"],
                "control_per_locus": control["per_locus"],
            }
        )

    payload = {
        "endpoint": "v1.37",
        "plan_sha256": PLAN_SHA,
        "azole_loci": list(AZOLE_LOCI),
        "control_loci": list(CONTROL_LOCI),
        "denominator": "fixed; a locus with no called resistance variant contributes 0",
        "per_locus_rule": "maximum P(no wild-type copy) across variants at that locus",
        "n_runs": len(runs),
        "n_failures": len(failures),
        "runs": runs,
        "failures": failures,
    }

    args.outdir.mkdir(parents=True, exist_ok=True)
    out = args.outdir / "v137_runs.json"
    out.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")

    by_arm = {"evolved": 0, "parent": 0}
    for r in runs:
        by_arm[str(r["arm"])] = by_arm.get(str(r["arm"]), 0) + 1
    print(f"wrote {out}")
    print(f"  runs: {len(runs)} ({by_arm['evolved']} evolved, {by_arm['parent']} parent)")
    print(f"  failures: {len(failures)} (not replaced)")
    for f in failures:
        print(f"    {f['run']} [{f['arm']}]: {f['reason']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

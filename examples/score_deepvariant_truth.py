"""Score DeepVariant truth-case calls against the bcftools primaries.

The ``deepvariant-truth-cases`` Kaggle kernel calls four isolates
(Scott SRR33436583, Coste group C SRR33614964/66/67) whose bcftools
csq VCFs already exist locally. This is the manual scoring step
``kaggle/watch_downloads.py`` defers to: it reuses the same
``bcftools query`` extraction and concordance statistics as
``examples/orthogonal_validation.py``, but on the pre-called
DeepVariant VCFs instead of re-calling from a BAM.

Per run it writes ``<run>/{primary,deepvariant}.tsv`` and a
``concordance.json``/``concordance.md`` holding the single
``primary_vs_deepvariant`` comparison, plus an aggregate
``summary.json``/``summary.md``. Results live under
``data/validation/deepvariant_truth/``, deliberately outside
``data/validation/orthogonal/``: those reports carry a FreeBayes
comparison that ``summarize_orthogonal.py`` requires, and a
DeepVariant-only report there would fail its summary.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

from mycoamr.benchmark.concordance import QUERY, concordance, parse_query

REPO = Path(__file__).resolve().parent.parent
TRUTH_DIR = REPO / "data" / "validation" / "deepvariant_truth"
RUNS = ("SRR33436583", "SRR33614964", "SRR33614966", "SRR33614967")
PRIMARY = {
    "SRR33436583": REPO / "data/scott2026/calling/results/SRR33436583.csq.vcf.gz",
    "SRR33614964": REPO / "data/coste2007/vcf/SRR33614964.csq.vcf.gz",
    "SRR33614966": REPO / "data/coste2007/vcf/SRR33614966.csq.vcf.gz",
    "SRR33614967": REPO / "data/coste2007/vcf/SRR33614967.csq.vcf.gz",
}


def query(vcf: Path, out: Path) -> dict:
    if not vcf.exists():
        raise SystemExit(f"VCF not found: {vcf}")
    bcftools = shutil.which("bcftools")
    if bcftools is None:
        raise SystemExit("bcftools not found on PATH")
    subprocess.run(
        [bcftools, "query", "-f", QUERY, str(vcf)],
        check=True,
        stdout=out.open("w", encoding="utf-8"),
    )
    return parse_query(out.read_text(encoding="utf-8").splitlines())


def score(run: str) -> dict:
    outdir = TRUTH_DIR / run
    outdir.mkdir(parents=True, exist_ok=True)
    primary_vcf = PRIMARY[run]
    deepvariant_vcf = TRUTH_DIR / f"{run}.deepvariant.vcf.gz"
    primary = query(primary_vcf, outdir / "primary.tsv")
    deepvariant = query(deepvariant_vcf, outdir / "deepvariant.tsv")
    result = concordance(primary, deepvariant)
    payload = {
        "run": run,
        "primary": str(primary_vcf.relative_to(REPO)),
        "deepvariant": str(deepvariant_vcf.relative_to(REPO)),
        "comparisons": {"primary_vs_deepvariant": result},
    }
    (outdir / "concordance.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    (outdir / "concordance.md").write_text(
        "# DeepVariant vs bcftools (primary) concordance\n\n"
        f"- Primary: `{payload['primary']}`\n"
        f"- DeepVariant: `{payload['deepvariant']}`\n\n"
        "| shared | exact GT | exact rate | primary-only | "
        "DeepVariant-only | het primary/DeepVariant | AF rho |\n"
        "|---:|---:|---:|---:|---:|---:|---:|\n"
        f"| {result['shared']} | {result['exact_genotype_shared']} | "
        f"{result['exact_genotype_rate']} | {result['only_first']} | "
        f"{result['only_second']} | {result['heterozygous_first']}/"
        f"{result['heterozygous_second']} | {result['af_spearman']} |\n",
        encoding="utf-8",
    )
    print(f"{run}: {result}")
    return result


def main() -> int:
    results = {run: score(run) for run in RUNS}
    shared = sum(r["shared"] for r in results.values())
    exact = sum(r["exact_genotype_shared"] for r in results.values())
    summary = {
        "runs": results,
        "aggregate": {
            "run_count": len(results),
            "shared": shared,
            "exact_genotype_shared": exact,
            "weighted_exact_genotype_rate": exact / shared if shared else None,
            "only_primary": sum(r["only_first"] for r in results.values()),
            "only_deepvariant": sum(r["only_second"] for r in results.values()),
        },
    }
    (TRUTH_DIR / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    lines = [
        "# DeepVariant truth-case concordance (bcftools primary vs DeepVariant)",
        "",
        ("| run | shared | exact GT | exact rate | primary-only | "
         "DV-only | het primary/DV | AF rho |"),
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for run, r in results.items():
        lines.append(
            f"| {run} | {r['shared']} | {r['exact_genotype_shared']} | "
            f"{r['exact_genotype_rate']} | {r['only_first']} | "
            f"{r['only_second']} | {r['heterozygous_first']}/"
            f"{r['heterozygous_second']} | {r['af_spearman']} |"
        )
    agg = summary["aggregate"]
    lines += [
        "",
        (f"Aggregate: {agg['run_count']} runs, {agg['shared']:,} shared sites, "
         f"weighted exact-genotype rate {agg['weighted_exact_genotype_rate']:.3f}, "
         f"{agg['only_primary']:,} primary-only, "
         f"{agg['only_deepvariant']:,} DeepVariant-only."),
        "",
        ("Concordance, not accuracy: neither caller is ground truth. "
         "Sites seen by one caller alone are listed, never scored as errors."),
    ]
    (TRUTH_DIR / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {TRUTH_DIR / 'summary.json'} and summary.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())

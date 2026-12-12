"""Summarize bcftools-versus-FreeBayes concordance reports."""

from __future__ import annotations

import argparse
import json
import statistics
from pathlib import Path


def summarize(results_dir: Path) -> dict[str, object]:
    runs = []
    for path in sorted(results_dir.glob("*/concordance.json")):
        report = json.loads(path.read_text(encoding="utf-8"))
        comparison = report["comparisons"]["primary_vs_freebayes"]
        runs.append({"run": path.parent.name, **comparison})
    if not runs:
        raise ValueError(f"No per-run concordance reports found in {results_dir}")

    shared = sum(run["shared"] for run in runs)
    exact = sum(run["exact_genotype_shared"] for run in runs)
    af_correlations = [run["af_spearman"] for run in runs]
    return {
        "runs": runs,
        "run_count": len(runs),
        "primary_sites": sum(run["sites_first"] for run in runs),
        "freebayes_sites": sum(run["sites_second"] for run in runs),
        "shared_sites": shared,
        "primary_only_sites": sum(run["only_first"] for run in runs),
        "freebayes_only_sites": sum(run["only_second"] for run in runs),
        "exact_genotype_shared": exact,
        "weighted_exact_genotype_rate": exact / shared if shared else None,
        "mean_af_spearman": statistics.mean(af_correlations),
    }


def render_markdown(report: dict[str, object]) -> str:
    rate = report["weighted_exact_genotype_rate"]
    rate_text = "not estimable" if rate is None else f"{rate:.3%}"
    lines = [
        "# Orthogonal caller concordance",
        "",
        f"- Isolates: {report['run_count']}",
        f"- bcftools sites: {report['primary_sites']:,}",
        f"- FreeBayes sites: {report['freebayes_sites']:,}",
        f"- Shared sites: {report['shared_sites']:,}",
        f"- bcftools-only sites: {report['primary_only_sites']:,}",
        f"- FreeBayes-only sites: {report['freebayes_only_sites']:,}",
        f"- Weighted exact-genotype agreement on shared sites: {rate_text}",
        (f"- Mean per-isolate allele-fraction Spearman rho: "
         f"{report['mean_af_spearman']:.3f}"),
        "",
        ("This is a four-isolate variant-caller concordance check, not a direct "
         "comparison of mycoamr's resistance or LOH interpretation. "
         "Caller-only sites are reported separately and are not treated as "
         "matching calls."),
        "",
        "| Run | Shared | bcftools only | FreeBayes only | Exact genotype | AF Spearman |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for run in report["runs"]:
        lines.append(
            f"| {run['run']} | {run['shared']:,} | {run['only_first']:,} | "
            f"{run['only_second']:,} | {run['exact_genotype_rate']:.3%} | "
            f"{run['af_spearman']:.3f} |"
        )
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--results",
        type=Path,
        default=Path("data/validation/orthogonal"),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/validation/orthogonal/summary.md"),
    )
    parser.add_argument(
        "--json",
        type=Path,
        default=Path("data/validation/orthogonal/summary.json"),
    )
    args = parser.parse_args()

    report = summarize(args.results)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(render_markdown(report), encoding="utf-8")
    args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(render_markdown(report))
    print(f"wrote {args.out} and {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

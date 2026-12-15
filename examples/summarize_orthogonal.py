"""Summarize orthogonal-caller concordance reports.

Each per-run ``concordance.json`` may contain the primary-versus-FreeBayes
comparison, the primary-versus-GATK comparison, the FreeBayes-versus-GATK
comparison, or any subset. The summary reports every comparison that is
present instead of assuming a single orthogonal caller.
"""

from __future__ import annotations

import argparse
import json
import statistics
from pathlib import Path

COMPARISONS = (
    "primary_vs_freebayes",
    "primary_vs_gatk",
    "primary_vs_deepvariant",
    "freebayes_vs_gatk",
    "freebayes_vs_deepvariant",
    "gatk_vs_deepvariant",
)

LABELS = {
    "primary_vs_freebayes": "bcftools vs FreeBayes",
    "primary_vs_gatk": "bcftools vs GATK",
    "primary_vs_deepvariant": "bcftools vs DeepVariant",
    "freebayes_vs_gatk": "FreeBayes vs GATK",
    "freebayes_vs_deepvariant": "FreeBayes vs DeepVariant",
    "gatk_vs_deepvariant": "GATK vs DeepVariant",
}


def aggregate(rows: list[dict[str, object]]) -> dict[str, object]:
    shared = sum(row["shared"] for row in rows)
    exact = sum(row["exact_genotype_shared"] for row in rows)
    return {
        "run_count": len(rows),
        "sites_first": sum(row["sites_first"] for row in rows),
        "sites_second": sum(row["sites_second"] for row in rows),
        "shared": shared,
        "only_first": sum(row["only_first"] for row in rows),
        "only_second": sum(row["only_second"] for row in rows),
        "exact_genotype_shared": exact,
        "weighted_exact_genotype_rate": exact / shared if shared else None,
        "mean_af_spearman": statistics.mean(
            row["af_spearman"] for row in rows
        ),
    }


def summarize(results_dir: Path) -> dict[str, object]:
    runs = []
    per_comparison: dict[str, list[dict[str, object]]] = {
        name: [] for name in COMPARISONS
    }
    for path in sorted(results_dir.glob("*/concordance.json")):
        report = json.loads(path.read_text(encoding="utf-8"))
        comparisons = report.get("comparisons", {})
        if "primary_vs_freebayes" not in comparisons:
            raise ValueError(
                f"{path} has no primary_vs_freebayes comparison"
            )
        run: dict[str, object] = {"run": path.parent.name}
        for name in COMPARISONS:
            if name in comparisons:
                run[name] = comparisons[name]
                per_comparison[name].append(comparisons[name])
        runs.append(run)
    if not runs:
        raise ValueError(f"No per-run concordance reports found in {results_dir}")

    summaries = {
        name: aggregate(rows)
        for name, rows in per_comparison.items()
        if rows
    }
    freebayes = summaries["primary_vs_freebayes"]
    return {
        "runs": runs,
        "run_count": len(runs),
        "comparisons": summaries,
        "primary_sites": freebayes["sites_first"],
        "freebayes_sites": freebayes["sites_second"],
        "shared_sites": freebayes["shared"],
        "primary_only_sites": freebayes["only_first"],
        "freebayes_only_sites": freebayes["only_second"],
        "exact_genotype_shared": freebayes["exact_genotype_shared"],
        "weighted_exact_genotype_rate": freebayes[
            "weighted_exact_genotype_rate"
        ],
        "mean_af_spearman": freebayes["mean_af_spearman"],
    }


def render_comparison(
    name: str,
    summary: dict[str, object],
    runs: list[dict[str, object]],
) -> list[str]:
    rate = summary["weighted_exact_genotype_rate"]
    rate_text = "not estimable" if rate is None else f"{rate:.3%}"
    first, second = LABELS[name].split(" vs ")
    lines = [
        f"## {LABELS[name]}",
        "",
        f"- Isolates: {summary['run_count']}",
        f"- {first} sites: {summary['sites_first']:,}",
        f"- {second} sites: {summary['sites_second']:,}",
        f"- Shared sites: {summary['shared']:,}",
        f"- {first}-only sites: {summary['only_first']:,}",
        f"- {second}-only sites: {summary['only_second']:,}",
        f"- Weighted exact-genotype agreement on shared sites: {rate_text}",
        (f"- Mean per-isolate allele-fraction Spearman rho: "
         f"{summary['mean_af_spearman']:.3f}"),
        "",
        (
            f"| Run | Shared | {first} only | {second} only | "
            "Exact genotype | AF Spearman |"
        ),
        "|---|---:|---:|---:|---:|---:|",
    ]
    for run in runs:
        comparison = run.get(name)
        if comparison is None:
            continue
        lines.append(
            f"| {run['run']} | {comparison['shared']:,} | "
            f"{comparison['only_first']:,} | "
            f"{comparison['only_second']:,} | "
            f"{comparison['exact_genotype_rate']:.3%} | "
            f"{comparison['af_spearman']:.3f} |"
        )
    lines.append("")
    return lines


def render_markdown(report: dict[str, object]) -> str:
    lines = [
        "# Orthogonal caller concordance",
        "",
        f"- Isolates: {report['run_count']}",
        "",
        ("These are variant-caller concordance checks, not direct comparisons "
         "of mycoamr's resistance or LOH interpretation. Caller-only sites are "
         "reported separately and are not treated as matching calls."),
        "",
    ]
    for name in COMPARISONS:
        summary = report["comparisons"].get(name)
        if summary is None:
            continue
        lines += render_comparison(name, summary, report["runs"])
    return "\n".join(lines).rstrip() + "\n"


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

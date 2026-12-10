"""Score the cohort VCFs against the labelled truth set.

    python evaluate_truth_set.py RESULTS_DIR [--truth data/truth_set.tsv]

Prints precision/recall for variant-level labels and the exact-match table for
isolate-level counts. Isolates whose VCF is absent are counted as skipped, so
a partial batch cannot be mistaken for a clean evaluation.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from mycoamr.annotate import ResistanceIndex
from mycoamr.benchmark.truth import Observed, evaluate_files, render_markdown, view
from mycoamr.cohort.metrics import SPECIES, analyse
from mycoamr.cohort.report import find_coverage, find_vcf, read_depths
from mycoamr.databases import fungamr


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("results", type=Path)
    parser.add_argument("--truth", type=Path, default=Path("data/truth_set.tsv"))
    parser.add_argument("--records", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=Path("truth_report.md"))
    parser.add_argument("--json", type=Path, default=Path("truth_report.json"))
    args = parser.parse_args()

    records, _ = fungamr.load(args.records)
    index = ResistanceIndex(records, SPECIES)
    depths = read_depths(args.results.parent / "depths.tsv")

    observed = {}
    for run in {
        line.split("\t")[0]
        for line in args.truth.read_text().splitlines()[1:]
        if line.strip()
    }:
        vcf = find_vcf(args.results, run)
        if vcf is None:
            continue
        analysis = analyse(
            run,
            vcf,
            index,
            coverage_path=find_coverage(args.results, run),
            mean_depth=depths.get(run),
        )
        observed[run] = Observed(
            run=run,
            calls=tuple(view(c) for c in analysis.calls),
            resistance_matches=analysis.metrics.resistance_matches,
            unbuffered=analysis.metrics.unbuffered,
        )

    report = evaluate_files(args.truth, observed)
    args.out.write_text(render_markdown(report), encoding="utf-8")
    payload = {
        "rows": report.rows,
        "evaluated": report.evaluated,
        "skipped": report.skipped,
        "variant": {
            "tp": report.variant_tp,
            "fp": report.variant_fp,
            "fn": report.variant_fn,
            "tn": report.variant_tn,
            "precision": report.precision,
            "recall": report.recall,
            "f1": report.f1,
            "precision_ci": report.precision_ci,
            "recall_ci": report.recall_ci,
        },
        "caveated_baits": report.caveated_baits,
        "sensitivity_only": report.sensitivity_only,
        "isolate": report.isolate_rows,
        "details": report.details,
    }
    args.json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(render_markdown(report))
    print(f"wrote {args.out} and {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

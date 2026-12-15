"""Score the cohort VCFs against the labelled truth set.

    python evaluate_truth_set.py RESULTS_DIR [RESULTS_DIR ...]

Prints precision/recall for variant-level labels and the exact-match table for
isolate-level counts. Isolates whose VCF is absent are counted as skipped, so
a partial batch cannot be mistaken for a clean evaluation.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from mycoamr.annotate import ResistanceIndex
from mycoamr.benchmark.truth import Observed, evaluate_files, render_markdown, view
from mycoamr.cohort.metrics import SPECIES, analyse
from mycoamr.cohort.report import find_coverage, find_vcf, read_depths
from mycoamr.databases import fungamr


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "results",
        nargs="+",
        type=Path,
        help="one or more directories containing per-run VCFs",
    )
    parser.add_argument("--truth", type=Path, default=Path("data/truth_set.tsv"))
    parser.add_argument("--records", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=Path("truth_report.md"))
    parser.add_argument("--json", type=Path, default=Path("truth_report.json"))
    args = parser.parse_args()

    records, _ = fungamr.load(args.records)
    index = ResistanceIndex(records, SPECIES)
    depths = read_depths([results.parent / "depths.tsv" for results in args.results])

    observed = {}
    source_vcfs = {}
    truth_runs = sorted({
        line.split("\t")[0]
        for line in args.truth.read_text().splitlines()[1:]
        if line.strip()
    })
    for run in truth_runs:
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
        tract_chroms = {chrom for chrom, _s, _e in analysis.loh_map.tracts()}
        loh_assessed = analysis.loh_map.assessed
        observed[run] = Observed(
            run=run,
            calls=tuple(view(c) for c in analysis.calls),
            resistance_matches=analysis.metrics.resistance_matches,
            unbuffered=analysis.metrics.unbuffered,
            loh_chr3=(
                int("NC_032091.1" in tract_chroms) if loh_assessed else None
            ),
            loh_chr5=(
                int("NC_032093.1" in tract_chroms) if loh_assessed else None
            ),
        )
        source_vcfs[run] = vcf.as_posix()

    report = evaluate_files(args.truth, observed)
    args.out.write_text(render_markdown(report), encoding="utf-8")
    payload = {
        "provenance": {
            "truth_file": args.truth.as_posix(),
            "truth_sha256": hashlib.sha256(args.truth.read_bytes()).hexdigest(),
            "results_directories": [path.as_posix() for path in args.results],
            "source_vcfs": source_vcfs,
        },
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
            "precision_n": report.precision_n,
            "recall_n": report.recall_n,
            "variant_evaluated": report.variant_evaluated,
            "small_n": report.small_n,
        },
        "database_match_ablation": {
            "description": (
                "Drug-matched resistance record without conflicting-evidence "
                "handling; internal ablation, not an external tool comparison."
            ),
            "tp": report.baseline_tp,
            "fp": report.baseline_fp,
            "fn": report.baseline_fn,
            "tn": report.baseline_tn,
            "precision": report.baseline_precision,
            "recall": report.baseline_recall,
            "f1": report.baseline_f1,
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

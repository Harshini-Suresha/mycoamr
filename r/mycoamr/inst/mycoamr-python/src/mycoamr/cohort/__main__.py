"""Command line entry point: ``python -m mycoamr.cohort``.

Point it at the directory of per-isolate VCFs and BEDs produced by the Kaggle
notebook. The report is written even when most isolates are missing, so a
partial download can be inspected without pretending it is the cohort.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from mycoamr.cohort.metrics import MIN_COVERED, SPECIES
from mycoamr.cohort.report import analysis_from_args, write_report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m mycoamr.cohort")
    parser.add_argument(
        "--results",
        type=Path,
        action="append",
        required=True,
        help=(
            "directory holding <run>.csq.vcf.gz and <run>.cov.bed; repeat to "
            "combine batches"
        ),
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/ford2015_cohort.tsv"),
        help="cohort TSV (default: data/ford2015_cohort.tsv)",
    )
    parser.add_argument(
        "--records",
        type=Path,
        default=None,
        help="local FungAMR file; downloaded if omitted",
    )
    parser.add_argument(
        "--depths",
        type=Path,
        action="append",
        default=None,
        help=(
            "depths.tsv from the notebook; repeat for each batch "
            "(default: next to every --results directory)"
        ),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("cohort_report.md"),
        help="Markdown report path",
    )
    parser.add_argument(
        "--json",
        type=Path,
        default=Path("cohort_report.json"),
        help="JSON report path",
    )
    parser.add_argument(
        "--min-coverage",
        type=float,
        default=MIN_COVERED,
        help=f"genome fraction for LOH (default: {MIN_COVERED})",
    )
    parser.add_argument("--species", default=SPECIES)
    parser.add_argument(
        "--plan",
        type=Path,
        default=None,
        help="pre-registration to hash (default: ANALYSIS_PLAN.md if found)",
    )
    parser.add_argument("--quiet", action="store_true")
    args = parser.parse_args(argv)

    plan = args.plan
    if plan is None:
        candidate = Path(__file__).resolve().parents[3] / "ANALYSIS_PLAN.md"
        plan = candidate if candidate.exists() else None
    depths = args.depths
    if depths is None:
        depths = [
            result.parent / "depths.tsv"
            for result in args.results
            if (result.parent / "depths.tsv").exists()
        ] or None

    try:
        report = analysis_from_args(
            results=args.results,
            manifest=args.manifest,
            records_path=args.records,
            depths=depths,
            species=args.species,
            min_coverage=args.min_coverage,
            plan=plan,
        )
    except Exception as exc:
        print(f"error: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1

    write_report(report, args.out, args.json)
    if not args.quiet:
        primary = report["primary"]
        print(
            f"{report['isolates_analysed']}/{report['isolates_expected']} "
            f"isolates analysed; {primary['n']} series with endpoints"
        )
        print(
            f"primary: rho={primary['rho']}, p={primary['p']}, "
            f"CI={primary['ci']}"
        )
        print(f"wrote {args.out} and {args.json}")
        if report["missing"]:
            print(
                f"{len(report['missing'])} VCF(s) missing; see the report",
                file=sys.stderr,
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

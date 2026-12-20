"""Freeze the C. tropicalis LOH atlas manifest from an ENA snapshot.

Implements the selection registered in ANALYSIS_PLAN.md v1.16, which was
committed before any FASTQ was fetched. The rule, restated so this file
stands alone:

* paired Illumina WGS runs for taxon 5482 that have FASTQ in ENA;
* at least 900 Mb of bases, which is what the pipeline's
  3,000,000 read-pair subsampling ceiling needs at 150 bp paired,
  so that every atlas run is capped to the same depth (v1.17;
  v1.16 said 20x, which admitted runs the ceiling cannot reach);
* the Keighley cohort's accessions excluded, and its study PRJNA865384
  excluded in full, so no atlas run shares a study with a cohort isolate;
* one run per remaining study -- the greatest ``base_count``, ties broken
  by ascending accession.

There is no random seed. Given the frozen snapshot the manifest is a pure
function of the rule, so anyone can recompute it and get the same 39 runs.
A study whose chosen run later fails to fetch or fails QC is *not* replaced
by another run from that study: that would reintroduce the within-study
dependence the one-run-per-study rule exists to remove, and a manifest that
backfills its failures is no longer a frozen manifest.

The snapshot itself is written alongside the manifest and tracked, because
ENA grows and a manifest whose input cannot be re-read is not reproducible.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

GENOME_BP = 14_600_000
# Plan v1.17: the floor is stated in bases, not fold-coverage,
# because it exists to match the pipeline's 3,000,000 read-pair
# subsampling ceiling (~900 Mb at 150 bp paired). A run below it
# cannot reach the ceiling, so it would enter the atlas
# unsubsampled while every other run is capped, making its window
# polymorphism partly a statement about its coverage.
MIN_BASES = 3_000_000 * 2 * 150
COHORT_STUDY = "PRJNA865384"


def _depth(row: dict[str, str]) -> float:
    try:
        return int(row.get("base_count") or 0) / GENOME_BP
    except ValueError:
        return 0.0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot", type=Path, required=True,
                        help="ENA read_run TSV for taxon 5482")
    parser.add_argument("--cohort", type=Path,
                        default=Path("data/keighley2022_ctropicalis_mic.tsv"))
    parser.add_argument("--out", type=Path,
                        default=Path("data/ctropicalis_atlas_manifest.tsv"))
    parser.add_argument("--json", type=Path,
                        default=Path("data/validation/ctropicalis_atlas_manifest.json"))
    args = parser.parse_args(argv)

    snapshot_bytes = args.snapshot.read_bytes()
    rows = list(csv.DictReader(snapshot_bytes.decode("utf-8").splitlines(),
                               delimiter="\t"))
    cohort_runs = {
        r["run_accession"]
        for r in csv.DictReader(args.cohort.read_text().splitlines(),
                                delimiter="\t")
    }

    eligible: list[dict[str, str]] = []
    for row in rows:
        if row["run_accession"] in cohort_runs:
            continue
        if row["study_accession"] == COHORT_STUDY:
            continue
        if not row.get("fastq_ftp"):
            continue
        try:
            if int(row.get("base_count") or 0) < MIN_BASES:
                continue
        except ValueError:
            continue
        eligible.append(row)

    by_study: dict[str, list[dict[str, str]]] = {}
    for row in eligible:
        by_study.setdefault(row["study_accession"], []).append(row)

    chosen = [
        sorted(group, key=lambda r: (-_depth(r), r["run_accession"]))[0]
        for _study, group in sorted(by_study.items())
    ]
    chosen.sort(key=lambda r: r["run_accession"])

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as fh:
        # lineterminator is explicit: csv.writer defaults to CRLF, and
        # every other tracked table in this repository is LF.
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["run", "study", "sample", "base_count", "nominal_depth"])
        for row in chosen:
            writer.writerow([
                row["run_accession"], row["study_accession"],
                row.get("sample_accession", ""), row.get("base_count", ""),
                f"{_depth(row):.1f}",
            ])

    report = {
        "plan_version": "1.16",
        "snapshot": str(args.snapshot),
        "snapshot_sha256": hashlib.sha256(snapshot_bytes).hexdigest(),
        "snapshot_rows": len(rows),
        "cohort_runs_excluded": len(cohort_runs),
        "cohort_study_excluded": COHORT_STUDY,
        "genome_bp": GENOME_BP,
        "min_bases": MIN_BASES,
        "min_bases_rationale": (
            "matches the 3,000,000 read-pair subsampling ceiling "
            "at 150 bp paired; see plan v1.17"
        ),
        "eligible_runs": len(eligible),
        "eligible_studies": len(by_study),
        "selected_runs": len(chosen),
        "selection": (
            "one run per study, greatest base_count, ties by ascending "
            "accession; no random seed; failures are not backfilled"
        ),
        "shares_a_study_with_the_cohort": sorted(
            {r["study_accession"] for r in chosen}
            & {r["study_accession"] for r in rows
               if r["run_accession"] in cohort_runs}
        ),
    }
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

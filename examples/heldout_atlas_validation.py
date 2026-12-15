"""Measure study-held-out replication of polymorphic LOH windows.

The default mode is the exploratory random split used for the 42-study pilot.
The fixed A/B mode evaluates kernel A as discovery and kernel B as held-out
validation, checking both complete QC manifests before scoring.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import random
import sys
from collections import defaultdict
from pathlib import Path

MIN_COVERAGE_FRACTION = 0.8
MIN_ATLAS_STUDIES = 3
MIN_PILOT_STUDIES = 5
MIN_LOH = 2
MIN_HETEROZYGOUS = 2
HELDOUT_STUDY_COUNT = 13
SPLIT_SEED = 20261212
PARTITION_SELECTION_SEED = 20261212
MIN_RUN_COVERAGE = 0.9
EXPECTED_RUNS_PER_PARTITION = 45

Window = tuple[str, int, int]
Observation = tuple[str, bool, bool]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _polymorphic(counts: tuple[int, int, int], *, min_studies: int) -> bool:
    assessed, loh, heterozygous = counts
    return (
        assessed >= min_studies and loh >= MIN_LOH and heterozygous >= MIN_HETEROZYGOUS
    )


def _read_atlas(
    atlas_path: Path,
) -> tuple[dict[Window, list[Observation]], dict[str, str]]:
    observations: dict[Window, list[Observation]] = defaultdict(list)
    run_studies: dict[str, str] = {}
    study_runs: dict[str, set[str]] = defaultdict(set)
    seen_rows: set[tuple[str, Window]] = set()

    with gzip.open(atlas_path, "rt", encoding="utf-8", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        required = {"run", "study", "contig", "start", "end", "covered_bp", "loh"}
        missing = required - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{atlas_path} is missing columns: {sorted(missing)}")
        for row in reader:
            run = row["run"]
            study = row["study"]
            contig = row["contig"]
            start = int(row["start"])
            end = int(row["end"])
            covered_bp = int(row["covered_bp"])
            loh = int(row["loh"])
            if not run or not study or not contig:
                raise ValueError(
                    f"Missing run, study, or contig in {atlas_path}: {row}"
                )
            if end <= start or not 0 <= covered_bp <= end - start or loh not in (0, 1):
                raise ValueError(f"Invalid atlas row for {run}: {row}")
            window = (contig, start, end)
            run_window = (run, window)
            if run_window in seen_rows:
                raise ValueError(f"Duplicate atlas window for {run}: {window}")
            seen_rows.add(run_window)
            previous_study = run_studies.setdefault(run, study)
            if previous_study != study:
                raise ValueError(f"Run {run} maps to multiple studies")
            study_runs[study].add(run)
            assessable = covered_bp >= MIN_COVERAGE_FRACTION * (end - start)
            observations[window].append((study, assessable, loh == 1))

    multi_run_studies = [study for study, runs in study_runs.items() if len(runs) != 1]
    if multi_run_studies:
        raise ValueError(
            "Expected one run per study; found multiple runs for "
            + ", ".join(sorted(multi_run_studies))
        )
    return observations, run_studies


def _counts_for(
    observations: dict[Window, list[Observation]], studies: set[str]
) -> dict[Window, tuple[int, int, int]]:
    counts: dict[Window, tuple[int, int, int]] = {}
    for window, rows in observations.items():
        assessed_rows = [
            loh for study, assessable, loh in rows if study in studies and assessable
        ]
        n_assessed = len(assessed_rows)
        n_loh = sum(assessed_rows)
        counts[window] = (n_assessed, n_loh, n_assessed - n_loh)
    return counts


def _candidate_results(
    discovery_counts: dict[Window, tuple[int, int, int]],
    validation_counts: dict[Window, tuple[int, int, int]],
    *,
    min_studies: int,
) -> list[dict[str, object]]:
    results = []
    for window in sorted(discovery_counts):
        train_counts = discovery_counts[window]
        if not _polymorphic(train_counts, min_studies=min_studies):
            continue
        heldout_counts = validation_counts.get(window, (0, 0, 0))
        results.append(
            {
                "contig": window[0],
                "start": window[1],
                "end": window[2],
                "training_assessed": train_counts[0],
                "training_loh": train_counts[1],
                "training_heterozygous": train_counts[2],
                "heldout_assessed": heldout_counts[0],
                "heldout_loh": heldout_counts[1],
                "heldout_heterozygous": heldout_counts[2],
                "replicated": _polymorphic(heldout_counts, min_studies=min_studies),
            }
        )
    return results


def _summarize_results(results: list[dict[str, object]]) -> dict[str, object]:
    replicated = sum(result["replicated"] for result in results)
    return {
        "candidate_count": len(results),
        "replicated_count": replicated,
        "replication_fraction": replicated / len(results) if results else None,
        "candidates": results,
    }


def analyze(atlas_path: Path) -> dict[str, object]:
    observations, run_studies = _read_atlas(atlas_path)
    studies = sorted(set(run_studies.values()))
    if len(studies) <= HELDOUT_STUDY_COUNT:
        raise ValueError(
            f"Need more than {HELDOUT_STUDY_COUNT} studies; found {len(studies)}"
        )

    heldout = set(random.Random(SPLIT_SEED).sample(studies, HELDOUT_STUDY_COUNT))
    training = set(studies) - heldout
    results = _candidate_results(
        _counts_for(observations, training),
        _counts_for(observations, heldout),
        min_studies=MIN_PILOT_STUDIES,
    )
    return {
        "split_mode": "exploratory_random_pilot",
        "atlas_file": atlas_path.as_posix(),
        "atlas_sha256": _sha256(atlas_path),
        "run_count": len(run_studies),
        "study_count": len(studies),
        "training_studies": sorted(training),
        "heldout_studies": sorted(heldout),
        "split_seed": SPLIT_SEED,
        "thresholds": {
            "assessable_coverage_fraction": MIN_COVERAGE_FRACTION,
            "minimum_assessed_studies": MIN_PILOT_STUDIES,
            "minimum_loh_observations": MIN_LOH,
            "minimum_heterozygous_observations": MIN_HETEROZYGOUS,
        },
        "window_count": len(observations),
        **_summarize_results(results),
    }


def _read_partition_manifest(manifest_path: Path) -> dict[str, dict[str, str]]:
    partitions: dict[str, dict[str, str]] = {"A": {}, "B": {}}
    study_runs: dict[str, set[str]] = {"A": set(), "B": set()}
    with manifest_path.open(encoding="utf-8", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        required = {"partition", "run", "study"}
        missing = required - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{manifest_path} is missing columns: {sorted(missing)}")
        for row in reader:
            partition = row["partition"]
            run = row["run"]
            study = row["study"]
            if partition not in partitions or not run or not study:
                raise ValueError(f"Invalid partition manifest row: {row}")
            if run in partitions[partition] or study in study_runs[partition]:
                raise ValueError(
                    f"Duplicate run or study in partition {partition}: {row}"
                )
            partitions[partition][run] = study
            study_runs[partition].add(study)

    for partition, runs in partitions.items():
        if len(runs) != EXPECTED_RUNS_PER_PARTITION:
            raise ValueError(
                f"Expected {EXPECTED_RUNS_PER_PARTITION} runs in partition "
                f"{partition}; found {len(runs)}"
            )
    run_overlap = set(partitions["A"]) & set(partitions["B"])
    study_overlap = study_runs["A"] & study_runs["B"]
    if run_overlap or study_overlap:
        raise ValueError(
            "Frozen A/B manifest overlaps: "
            f"runs={sorted(run_overlap)}, studies={sorted(study_overlap)}"
        )
    return partitions


def _read_qc(
    qc_path: Path, expected_runs: dict[str, str], label: str
) -> dict[str, tuple[str, float]]:
    run_studies: dict[str, tuple[str, float]] = {}
    study_runs: dict[str, set[str]] = defaultdict(set)
    with qc_path.open(encoding="utf-8", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        required = {"run", "study", "genome_coverage"}
        missing = required - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{qc_path} is missing columns: {sorted(missing)}")
        for row in reader:
            run = row["run"]
            study = row["study"]
            coverage = float(row["genome_coverage"])
            if (
                not run
                or not study
                or not math.isfinite(coverage)
                or not 0 <= coverage <= 1
            ):
                raise ValueError(f"Invalid QC row in {qc_path}: {row}")
            if run in run_studies:
                raise ValueError(f"Duplicate QC run {run} in {qc_path}")
            run_studies[run] = (study, coverage)
            study_runs[study].add(run)

    if len(run_studies) != EXPECTED_RUNS_PER_PARTITION:
        raise ValueError(
            f"Expected {EXPECTED_RUNS_PER_PARTITION} QC runs in {qc_path}; "
            f"found {len(run_studies)}"
        )
    observed_runs = {run: study for run, (study, _) in run_studies.items()}
    if observed_runs != expected_runs:
        missing = sorted(set(expected_runs) - set(observed_runs))
        unexpected = sorted(set(observed_runs) - set(expected_runs))
        mismatched = sorted(
            run
            for run in set(expected_runs) & set(observed_runs)
            if expected_runs[run] != observed_runs[run]
        )
        raise ValueError(
            f"{label} QC does not match the frozen partition manifest; "
            f"missing={missing}, unexpected={unexpected}, mismatched={mismatched}"
        )
    multi_run_studies = [study for study, runs in study_runs.items() if len(runs) != 1]
    if multi_run_studies:
        raise ValueError(
            "Expected one QC run per study; found multiple runs for "
            + ", ".join(sorted(multi_run_studies))
        )
    return run_studies


def _load_partition(
    atlas_path: Path,
    qc_path: Path,
    expected_runs: dict[str, str],
    label: str,
) -> tuple[
    dict[Window, list[Observation]],
    dict[str, str],
    dict[str, tuple[str, float]],
]:
    observations, atlas_runs = _read_atlas(atlas_path)
    qc_runs = _read_qc(qc_path, expected_runs, label)
    usable_runs = {
        run: study
        for run, (study, coverage) in qc_runs.items()
        if coverage >= MIN_RUN_COVERAGE
    }
    if atlas_runs != usable_runs:
        missing = sorted(set(usable_runs) - set(atlas_runs))
        unexpected = sorted(set(atlas_runs) - set(usable_runs))
        raise ValueError(
            f"{label} atlas does not match QC-eligible runs; "
            f"missing={missing}, unexpected={unexpected}"
        )
    return observations, atlas_runs, qc_runs


def analyze_fixed_split(
    discovery_atlas: Path,
    discovery_qc: Path,
    validation_atlas: Path,
    validation_qc: Path,
    partition_manifest: Path,
) -> dict[str, object]:
    manifest = _read_partition_manifest(partition_manifest)
    discovery, discovery_runs, discovery_qc_runs = _load_partition(
        discovery_atlas, discovery_qc, manifest["A"], "Discovery"
    )
    validation, validation_runs, validation_qc_runs = _load_partition(
        validation_atlas, validation_qc, manifest["B"], "Validation"
    )
    discovery_all_studies = {study for study, _ in discovery_qc_runs.values()}
    validation_all_studies = {study for study, _ in validation_qc_runs.values()}
    overlap = discovery_all_studies & validation_all_studies
    if overlap:
        raise ValueError(f"Discovery and validation studies overlap: {sorted(overlap)}")
    run_overlap = set(discovery_qc_runs) & set(validation_qc_runs)
    if run_overlap:
        raise ValueError(
            f"Discovery and validation runs overlap: {sorted(run_overlap)}"
        )

    discovery_studies = set(discovery_runs.values())
    validation_studies = set(validation_runs.values())
    results = _candidate_results(
        _counts_for(discovery, discovery_studies),
        _counts_for(validation, validation_studies),
        min_studies=MIN_ATLAS_STUDIES,
    )
    report: dict[str, object] = {
        "split_mode": "frozen_a_b",
        "atlas_file": discovery_atlas.as_posix(),
        "atlas_sha256": _sha256(discovery_atlas),
        "validation_atlas_file": validation_atlas.as_posix(),
        "validation_atlas_sha256": _sha256(validation_atlas),
        "discovery_qc_file": discovery_qc.as_posix(),
        "discovery_qc_sha256": _sha256(discovery_qc),
        "validation_qc_file": validation_qc.as_posix(),
        "validation_qc_sha256": _sha256(validation_qc),
        "partition_manifest_file": partition_manifest.as_posix(),
        "partition_manifest_sha256": _sha256(partition_manifest),
        "run_count": len(discovery_qc_runs) + len(validation_qc_runs),
        "study_count": len(discovery_all_studies) + len(validation_all_studies),
        "discovery_usable_runs": len(discovery_runs),
        "validation_usable_runs": len(validation_runs),
        "discovery_excluded_runs": sorted(
            run
            for run, (_, coverage) in discovery_qc_runs.items()
            if coverage < MIN_RUN_COVERAGE
        ),
        "validation_excluded_runs": sorted(
            run
            for run, (_, coverage) in validation_qc_runs.items()
            if coverage < MIN_RUN_COVERAGE
        ),
        "training_studies": sorted(discovery_studies),
        "heldout_studies": sorted(validation_studies),
        "split_seed": None,
        "partition_selection_seed": PARTITION_SELECTION_SEED,
        "thresholds": {
            "run_coverage_fraction": MIN_RUN_COVERAGE,
            "assessable_coverage_fraction": MIN_COVERAGE_FRACTION,
            "minimum_assessed_studies": MIN_ATLAS_STUDIES,
            "minimum_loh_observations": MIN_LOH,
            "minimum_heterozygous_observations": MIN_HETEROZYGOUS,
        },
        "window_count": len(set(discovery) | set(validation)),
        **_summarize_results(results),
    }
    return report


def render_markdown(report: dict[str, object]) -> str:
    replicated = report["replicated_count"]
    candidates = report["candidate_count"]
    fraction = report["replication_fraction"]
    percentage = "not estimable" if fraction is None else f"{fraction:.1%}"
    heldout_studies = report["heldout_studies"]
    heldout_text = ", ".join(heldout_studies)
    if report["split_mode"] == "frozen_a_b":
        thresholds = report["thresholds"]
        return f"""# Frozen A/B study-held-out LOH-window replication

- Runs/studies: {report["run_count"]}/{report["study_count"]} assigned
- Split: kernel A discovery ({len(report["training_studies"])} usable studies);
  kernel B held out ({len(heldout_studies)} usable studies)
- Rule: >= {thresholds["minimum_assessed_studies"]} assessed studies, with
  >= {thresholds["minimum_loh_observations"]} LOH and
  >= {thresholds["minimum_heterozygous_observations"]} heterozygous observations
- Training polymorphic candidates: {candidates}
- Candidates meeting the same rule in held-out studies: {replicated}
- Descriptive replication fraction: {percentage}
- Assigned runs/studies: 45/45 in each fixed partition
- Usable runs after the 90% genome-coverage gate:
  {report["discovery_usable_runs"]} discovery,
  {report["validation_usable_runs"]} validation
- Excluded for coverage: {len(report["discovery_excluded_runs"])} discovery,
  {len(report["validation_excluded_runs"])} validation
- Discovery atlas SHA-256: `{report["atlas_sha256"]}`
- Validation atlas SHA-256: `{report["validation_atlas_sha256"]}`
- Discovery QC SHA-256: `{report["discovery_qc_sha256"]}`
- Validation QC SHA-256: `{report["validation_qc_sha256"]}`
- Frozen partition manifest SHA-256: `{report["partition_manifest_sha256"]}`

The study-selection seed was {report["partition_selection_seed"]}. Windows are
assessable when at least {thresholds["assessable_coverage_fraction"]:.0%} of
their bases are covered. The same polymorphic-window rule is applied in
discovery and validation.

Held-out studies: {heldout_text}

The validation partition was fixed in the notebooks and kept unreviewed until
this analysis. The protocol was locked before kernel B results were inspected,
but was not prospectively preregistered. This is held-out replication within
the sampled public cohort, not external population-level validation.
"""
    return f"""# Study-held-out LOH-window replication (pilot)

- Runs/studies: {report["run_count"]}/{report["study_count"]} (one run per study)
- Split: {len(report["training_studies"])} discovery studies and
  {len(heldout_studies)} held-out studies; seed {report["split_seed"]}
- Training polymorphic candidates: {candidates}
- Candidates meeting the same rule in held-out studies: {replicated}
- Descriptive replication fraction: {percentage}
- Atlas SHA-256: `{report["atlas_sha256"]}`

The split is by study, so no study contributes to both discovery and
replication. A window is assessable when at least 80% of its bases are covered.
This exploratory pilot required at least five assessed studies per side,
stricter than the atlas discovery rule's three-study floor.

Held-out studies: {heldout_text}

This is an exploratory, post hoc split of the available 42-study pilot, not a
preregistered or independent external validation. Adjacent genomic windows are
correlated, so the replication fraction is descriptive and has no binomial
confidence interval.
"""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", type=Path, default=Path("atlas_windows.tsv.gz"))
    parser.add_argument(
        "--validation-atlas",
        type=Path,
        help="Separate held-out atlas; enables fixed A/B validation mode.",
    )
    parser.add_argument("--discovery-qc", type=Path)
    parser.add_argument("--validation-qc", type=Path)
    parser.add_argument(
        "--partition-manifest",
        type=Path,
        default=Path("data/validation/atlas_partition_manifest.tsv"),
    )
    parser.add_argument("--out", type=Path)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()

    fixed_split = args.validation_atlas is not None
    try:
        if fixed_split:
            if args.discovery_qc is None or args.validation_qc is None:
                parser.error("fixed A/B mode requires --discovery-qc and --validation-qc")
            report = analyze_fixed_split(
                args.atlas,
                args.discovery_qc,
                args.validation_atlas,
                args.validation_qc,
                args.partition_manifest,
            )
        else:
            if args.discovery_qc is not None or args.validation_qc is not None:
                parser.error("QC manifests are only valid with --validation-atlas")
            report = analyze(args.atlas)
    except (ValueError, FileNotFoundError, KeyError) as exc:
        # Incomplete partitions are an expected state (e.g. continuation
        # runs still in flight): refuse cleanly, not with a traceback.
        print(f"error: {exc}", file=sys.stderr)
        return 2

    out = args.out or Path(
        "data/validation/atlas_holdout_ab.md"
        if fixed_split
        else "data/validation/atlas_holdout_pilot.md"
    )
    json_out = args.json or Path(
        "data/validation/atlas_holdout_ab.json"
        if fixed_split
        else "data/validation/atlas_holdout_pilot.json"
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    json_out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(render_markdown(report), encoding="utf-8")
    json_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(render_markdown(report))
    print(f"wrote {out} and {json_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Measure study-held-out replication of polymorphic LOH windows.

The discovery and replication rules match the atlas notebook: a window must
be assessable in at least five studies and show at least two LOH and two
heterozygous observations. This pilot split is exploratory, not preregistered.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import random
from collections import defaultdict
from pathlib import Path

MIN_COVERAGE_FRACTION = 0.8
MIN_STUDIES = 5
MIN_LOH = 2
MIN_HETEROZYGOUS = 2
HELDOUT_STUDY_COUNT = 13
SPLIT_SEED = 20261212

Window = tuple[str, int, int]
Observation = tuple[str, bool, bool]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _polymorphic(counts: tuple[int, int, int]) -> bool:
    assessed, loh, heterozygous = counts
    return (
        assessed >= MIN_STUDIES
        and loh >= MIN_LOH
        and heterozygous >= MIN_HETEROZYGOUS
    )


def analyze(atlas_path: Path) -> dict[str, object]:
    observations: dict[Window, list[Observation]] = defaultdict(list)
    run_studies: dict[str, str] = {}
    study_runs: dict[str, set[str]] = defaultdict(set)

    with gzip.open(atlas_path, "rt", encoding="utf-8", newline="") as source:
        for row in csv.DictReader(source, delimiter="\t"):
            run = row["run"]
            study = row["study"]
            contig = row["contig"]
            start = int(row["start"])
            end = int(row["end"])
            covered_bp = int(row["covered_bp"])
            loh = int(row["loh"])
            if end <= start or loh not in (0, 1):
                raise ValueError(f"Invalid atlas row for {run}: {row}")
            previous_study = run_studies.setdefault(run, study)
            if previous_study != study:
                raise ValueError(f"Run {run} maps to multiple studies")
            study_runs[study].add(run)
            assessable = covered_bp >= MIN_COVERAGE_FRACTION * (end - start)
            observations[(contig, start, end)].append((study, assessable, loh == 1))

    studies = sorted(study_runs)
    if len(studies) <= HELDOUT_STUDY_COUNT:
        raise ValueError(
            f"Need more than {HELDOUT_STUDY_COUNT} studies; found {len(studies)}"
        )
    multi_run_studies = [study for study, runs in study_runs.items() if len(runs) != 1]
    if multi_run_studies:
        raise ValueError(
            "This pilot expects one run per study; found multiple runs for "
            + ", ".join(sorted(multi_run_studies))
        )

    heldout = set(random.Random(SPLIT_SEED).sample(studies, HELDOUT_STUDY_COUNT))
    training = set(studies) - heldout
    counts: dict[str, dict[Window, tuple[int, int, int]]] = {
        "training": {},
        "heldout": {},
    }
    for window, rows in observations.items():
        for label, study_set in (("training", training), ("heldout", heldout)):
            assessed_rows = [
                loh for study, assessable, loh in rows
                if study in study_set and assessable
            ]
            n_assessed = len(assessed_rows)
            n_loh = sum(assessed_rows)
            counts[label][window] = (
                n_assessed,
                n_loh,
                n_assessed - n_loh,
            )

    candidates = [
        window
        for window, result in counts["training"].items()
        if _polymorphic(result)
    ]
    results = []
    for window in candidates:
        train_counts = counts["training"][window]
        heldout_counts = counts["heldout"][window]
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
                "replicated": _polymorphic(heldout_counts),
            }
        )

    replicated = sum(result["replicated"] for result in results)
    return {
        "atlas_file": atlas_path.as_posix(),
        "atlas_sha256": _sha256(atlas_path),
        "run_count": len(run_studies),
        "study_count": len(studies),
        "training_studies": sorted(training),
        "heldout_studies": sorted(heldout),
        "split_seed": SPLIT_SEED,
        "thresholds": {
            "assessable_coverage_fraction": MIN_COVERAGE_FRACTION,
            "minimum_assessed_studies": MIN_STUDIES,
            "minimum_loh_observations": MIN_LOH,
            "minimum_heterozygous_observations": MIN_HETEROZYGOUS,
        },
        "window_count": len(observations),
        "candidate_count": len(results),
        "replicated_count": replicated,
        "replication_fraction": replicated / len(results) if results else None,
        "candidates": results,
    }


def render_markdown(report: dict[str, object]) -> str:
    replicated = report["replicated_count"]
    candidates = report["candidate_count"]
    fraction = report["replication_fraction"]
    percentage = "not estimable" if fraction is None else f"{fraction:.1%}"
    heldout_studies = report["heldout_studies"]
    heldout_text = ", ".join(heldout_studies)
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
The discovery and replication rule matches the atlas notebook's polymorphic
window rule: observed in at least five studies, with at least two LOH and two
heterozygous observations.

Held-out studies: {heldout_text}

This is an exploratory, post hoc split of the available 42-study pilot, not a
preregistered or independent external validation. Adjacent genomic windows are
correlated, so the replication fraction is descriptive and has no binomial
confidence interval. Repeat with the complete 90-study atlas and a locked
split before using it as confirmatory evidence.
"""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", type=Path, default=Path("atlas_windows.tsv.gz"))
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/validation/atlas_holdout_pilot.md"),
    )
    parser.add_argument(
        "--json",
        type=Path,
        default=Path("data/validation/atlas_holdout_pilot.json"),
    )
    args = parser.parse_args()

    report = analyze(args.atlas)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(render_markdown(report), encoding="utf-8")
    args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(render_markdown(report))
    print(f"wrote {args.out} and {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

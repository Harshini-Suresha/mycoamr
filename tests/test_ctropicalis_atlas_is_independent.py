"""The C. tropicalis atlas must share no study with the cohort it predicts.

The atlas exists to supply the predictor for the architecture test against
the Keighley cohort. If an atlas run came from the same study as a cohort
isolate, the predictor and the outcome would partly be the same
measurement, and the test would be circular in a way no amount of
bootstrapping fixes.

Plan v1.16 secures that by excluding the cohort's accessions and the whole
of its study. That is a property of a frozen file, so it can be checked,
and it is checked here rather than trusted: the manifest is regenerable,
and a future ENA snapshot could admit a study that has since gained a
cohort-adjacent run.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
MANIFEST = REPO / "data" / "ctropicalis_atlas_manifest.tsv"
SNAPSHOT = REPO / "data" / "ctropicalis_ena_snapshot.tsv"
COHORT = REPO / "data" / "keighley2022_ctropicalis_mic.tsv"
REPORT = REPO / "data" / "validation" / "ctropicalis_atlas_manifest.json"
COHORT_STUDY = "PRJNA865384"


def _rows(path: Path) -> list[dict[str, str]]:
    return list(csv.DictReader(path.read_text().splitlines(), delimiter="\t"))


def test_no_atlas_run_is_a_cohort_run() -> None:
    cohort = {r["run_accession"] for r in _rows(COHORT)}
    atlas = {r["run"] for r in _rows(MANIFEST)}
    assert cohort, "the cohort table is empty; the check would pass vacuously"
    assert atlas, "the atlas manifest is empty"
    assert not (atlas & cohort)


def test_no_atlas_run_shares_a_study_with_the_cohort() -> None:
    cohort = {r["run_accession"] for r in _rows(COHORT)}
    snapshot = _rows(SNAPSHOT)
    cohort_studies = {
        r["study_accession"] for r in snapshot if r["run_accession"] in cohort
    }
    assert COHORT_STUDY in cohort_studies, (
        "the cohort's own study is not in the snapshot, so this test cannot "
        "see what it is meant to exclude"
    )
    atlas_studies = {r["study"] for r in _rows(MANIFEST)}
    assert not (atlas_studies & cohort_studies)


def test_one_run_per_study() -> None:
    studies = [r["study"] for r in _rows(MANIFEST)]
    assert len(studies) == len(set(studies))


def test_every_atlas_run_can_reach_the_subsampling_ceiling() -> None:
    """Plan v1.17: below 900 Mb a run enters the atlas uncapped."""
    floor = 3_000_000 * 2 * 150
    short = [
        r["run"] for r in _rows(MANIFEST) if int(r["base_count"]) < floor
    ]
    assert not short, f"runs below the 900 Mb floor: {short}"


def test_the_report_agrees_with_the_manifest() -> None:
    report = json.loads(REPORT.read_text())
    assert report["selected_runs"] == len(_rows(MANIFEST))
    assert report["shares_a_study_with_the_cohort"] == []
    assert report["cohort_study_excluded"] == COHORT_STUDY

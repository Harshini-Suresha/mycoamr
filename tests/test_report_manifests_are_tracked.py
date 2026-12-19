"""Every manifest a committed report names must travel with the report.

`data/combined_cohort.tsv` was gitignored by the blanket `*.tsv` rule while
`cohort_combined_v16.json` recorded it as its own input. Four sibling
manifests are rescued from that rule by explicit `!` exceptions and this
one was not, so the combined-cohort primary endpoint -- the n=12 figure the
abstract reports -- rested on a file absent from the repository. Nothing
caught it: the provenance checker verifies that claimed *artifacts* exist
and are tracked, never that an artifact's *inputs* do, so it reported no
gaps over this one.

The guard is deliberately narrow. It does not check that the manifest's
contents still match the report, which would need the reads; it checks only
that a reader who clones the repository receives every manifest the
committed reports name.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
REPORTS = sorted((REPO / "data" / "validation").glob("*.json"))


def _tracked(path: str) -> bool:
    return (
        subprocess.run(
            ["git", "ls-files", "--error-unmatch", "--", path],
            cwd=REPO,
            capture_output=True,
        ).returncode
        == 0
    )


def _is_git_repo() -> bool:
    return (
        subprocess.run(
            ["git", "rev-parse", "--git-dir"], cwd=REPO, capture_output=True
        ).returncode
        == 0
    )


def _recorded_manifests() -> list[tuple[str, str]]:
    found: list[tuple[str, str]] = []
    for report in REPORTS:
        try:
            payload = json.loads(report.read_text())
        except (OSError, json.JSONDecodeError):
            continue
        if not isinstance(payload, dict):
            continue
        manifest = payload.get("manifest")
        if isinstance(manifest, str) and manifest:
            found.append((report.name, manifest))
    return found


def test_the_audit_finds_manifests_to_check() -> None:
    # Guards the guard: a rename of the `manifest` key would otherwise make
    # this file pass by checking nothing at all.
    assert len(_recorded_manifests()) >= 5


@pytest.mark.skipif(not _is_git_repo(), reason="not a git checkout")
def test_every_recorded_manifest_is_tracked() -> None:
    untracked = [
        f"{report} names {manifest}, which is not tracked"
        for report, manifest in _recorded_manifests()
        if not _tracked(manifest)
    ]
    assert not untracked, "; ".join(untracked)


def test_every_recorded_manifest_exists_on_disk() -> None:
    missing = [
        f"{report} names {manifest}, which is absent"
        for report, manifest in _recorded_manifests()
        if not (REPO / manifest).is_file()
    ]
    assert not missing, "; ".join(missing)

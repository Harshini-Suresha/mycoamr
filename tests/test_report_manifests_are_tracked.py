"""Every manifest a committed report names must travel with the report.

`data/combined_cohort.tsv` was gitignored by the blanket `*.tsv` rule while
`cohort_combined_v16.json` recorded it as its own input. Four sibling
manifests are rescued from that rule by explicit `!` exceptions and this
one was not, so the combined-cohort primary endpoint -- the n=12 figure the
abstract reports -- rested on a file absent from the repository. Nothing
caught it: the provenance checker verifies that claimed *artifacts* exist
and are tracked, never that an artifact's *inputs* do, so it reported no
gaps over this one.

The first guard here reads the `manifest` key of committed JSON reports.
That caught the instance and under-caught the class: an audit of every path
named by a committed artifact found two more cohort tables in the same
limbo, `data/mctaggart2020_cohort.tsv` and `data/fungamr_ena_cohort.tsv`,
named in the prose of ANALYSIS_PLAN.md rather than in any JSON field. The
plan says things like "The other 10 rows of data/mctaggart2020_cohort.tsv
stay excluded" about a file a clone did not contain. So the second guard
reads prose too.

Both are deliberately narrow. Neither checks that a table's contents still
match the report, which would need the reads; they check only that a reader
who clones the repository receives the tables the committed artifacts name.
Bulk sequencing data -- BAMs, FASTQ staging, called VCFs and coverage BEDs
-- is excluded on purpose and by extension, so the prose guard looks only
at .tsv and .csv, the shapes that carry manifests and summary tables.
"""

from __future__ import annotations

import json
import re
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


ARTIFACT_GLOBS = ("data/validation", "ANALYSIS_PLAN.md", "README.md")
PATH_RE = re.compile(r"\b(?:data|examples)/[A-Za-z0-9_][A-Za-z0-9_./*-]{2,}")


def _committed_artifacts() -> list[str]:
    out = subprocess.run(
        ["git", "ls-files", *ARTIFACT_GLOBS],
        cwd=REPO,
        capture_output=True,
        text=True,
    ).stdout.split("\n")
    return [p for p in out if p.endswith((".json", ".md"))]


def _referenced_tables() -> dict[str, set[str]]:
    """Every .tsv/.csv path any committed artifact names, prose included."""
    found: dict[str, set[str]] = {}
    for artifact in _committed_artifacts():
        try:
            text = (REPO / artifact).read_text(errors="replace")
        except OSError:
            continue
        for raw in PATH_RE.findall(text):
            path = raw.rstrip(".,;:)")
            if path.endswith((".tsv", ".csv")) and "*" not in path:
                found.setdefault(path, set()).add(artifact)
    return found


@pytest.mark.skipif(not _is_git_repo(), reason="not a git checkout")
def test_every_referenced_table_on_disk_is_tracked() -> None:
    # A table that is absent from disk is not judged here: it may predate the
    # checkout or be named as an example. What must not happen is a table
    # sitting in the working tree, named by a committed artifact, that a
    # clone would not receive -- the state `combined_cohort.tsv` was in.
    untracked = sorted(
        f"{path} (named by {', '.join(sorted(where))})"
        for path, where in _referenced_tables().items()
        if (REPO / path).is_file() and not _tracked(path)
    )
    assert not untracked, "untracked tables: " + "; ".join(untracked)


def test_the_prose_audit_finds_tables_to_check() -> None:
    # Guards the guard, as above: if the path regex stops matching, this
    # file must fail rather than pass by checking nothing.
    assert len(_referenced_tables()) >= 10

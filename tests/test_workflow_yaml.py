"""The CI workflow must parse the way GitHub parses it.

On 2026-12-22 an edit left a `run: |` in place and added a second `run:`
key beneath it. PyYAML's safe_load accepts duplicate keys and silently
keeps the last, so every local check passed; GitHub's parser rejects them,
and four pushes to main failed in 0 seconds with "a workflow file issue"
before anything ran. A green branch did not mean a green main, because
nothing here looked at the workflow at all.

These tests look at it.
"""

from __future__ import annotations

import pathlib

import pytest

yaml = pytest.importorskip("yaml")

WORKFLOWS = sorted(pathlib.Path(".github/workflows").glob("*.yml")) + sorted(
    pathlib.Path(".github/workflows").glob("*.yaml")
)


class _NoDuplicateKeys(yaml.SafeLoader):
    """A loader that refuses what GitHub refuses."""


def _no_duplicates(loader, node, deep=False):  # type: ignore[no-untyped-def]
    seen: set[object] = set()
    for key_node, _ in node.value:
        key = loader.construct_object(key_node, deep=deep)
        if key in seen:
            raise yaml.constructor.ConstructorError(
                None, None, f"duplicate key {key!r}", key_node.start_mark
            )
        seen.add(key)
    return yaml.constructor.SafeConstructor.construct_mapping(loader, node, deep)


_NoDuplicateKeys.add_constructor(
    yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, _no_duplicates
)


def _load(path: pathlib.Path) -> dict:
    with path.open(encoding="utf-8") as fh:
        return yaml.load(fh, Loader=_NoDuplicateKeys)


@pytest.mark.skipif(not WORKFLOWS, reason="no workflow files in this checkout")
@pytest.mark.parametrize("path", WORKFLOWS, ids=lambda p: p.name)
def test_workflow_has_no_duplicate_keys(path: pathlib.Path) -> None:
    """The exact failure of 2026-12-22."""
    _load(path)


@pytest.mark.skipif(not WORKFLOWS, reason="no workflow files in this checkout")
@pytest.mark.parametrize("path", WORKFLOWS, ids=lambda p: p.name)
def test_every_step_has_exactly_one_action(path: pathlib.Path) -> None:
    """A step runs a command or uses an action, never both and never neither.

    A step with neither is the shape the broken edit produced once the
    duplicate key was resolved away by a lenient parser.
    """
    doc = _load(path)
    for job_name, job in (doc.get("jobs") or {}).items():
        for index, step in enumerate(job.get("steps") or []):
            has_run = "run" in step and str(step["run"]).strip()
            has_uses = "uses" in step and str(step["uses"]).strip()
            label = step.get("name", f"step {index}")
            assert has_run or has_uses, (
                f"{path.name}: job {job_name!r} step {label!r} neither runs "
                "a command nor uses an action"
            )
            assert not (has_run and has_uses), (
                f"{path.name}: job {job_name!r} step {label!r} has both "
                "run and uses"
            )


@pytest.mark.skipif(not WORKFLOWS, reason="no workflow files in this checkout")
@pytest.mark.parametrize("path", WORKFLOWS, ids=lambda p: p.name)
def test_workflow_declares_jobs_and_a_trigger(path: pathlib.Path) -> None:
    doc = _load(path)
    assert doc.get("jobs"), f"{path.name}: no jobs"
    # 'on' is parsed as the boolean True by YAML 1.1, which is why a plain
    # doc['on'] lookup silently misses it.
    assert ("on" in doc) or (True in doc), f"{path.name}: no trigger"
    for job_name, job in doc["jobs"].items():
        assert job.get("runs-on") or job.get("uses"), (
            f"{path.name}: job {job_name!r} has no runs-on"
        )

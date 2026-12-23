"""A dead first stage in a pipeline must not pass as a successful run.

`bwa mem ... | samtools sort -o out.bam -` ran under /bin/sh with no
pipefail, so the pipeline reported only samtools' status. When bwa died,
samtools exited 0 having written a valid, nearly empty BAM, and the run was
recorded as 1.6x and 6.6x coverage with 0.0% of the genome covered, 0 het
and 0 LOH windows -- no error anywhere in the log. That happened to
SRR32369684 and SRR28415511 on 2026-12-23.

A crash would have cost an hour. A zero that reads as a measurement is the
failure this library exists to argue against, so it is worth a test.
"""

from __future__ import annotations

import importlib.util
import pathlib

import pytest

RUNNER = (
    pathlib.Path(__file__).resolve().parent.parent
    / "examples"
    / "run_atlas_continuation.py"
)


def _runner():
    if not RUNNER.exists():
        pytest.skip("atlas continuation runner not present")
    spec = importlib.util.spec_from_file_location("atlas_runner", RUNNER)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_a_failed_first_stage_raises() -> None:
    """The exact shape of the bug: stage one dies, stage two succeeds."""
    mod = _runner()
    with pytest.raises(RuntimeError):
        mod.sh("false | cat")


def test_a_middle_stage_failure_raises() -> None:
    """Three stages, the middle one dies -- bwa | sort | awk is this shape."""
    mod = _runner()
    with pytest.raises(RuntimeError):
        mod.sh("echo hi | false | cat")


def test_a_working_pipeline_still_returns_stdout() -> None:
    """pipefail must not break the pipelines that were always fine."""
    mod = _runner()
    assert mod.sh("printf 'ok\\n' | cat").strip() == "ok"


def test_the_coverage_floor_is_set_and_strict() -> None:
    """A run below this floor is refused before any file is written."""
    mod = _runner()
    assert 0.0 < mod.CATASTROPHIC_COVERAGE_FLOOR <= 1.0
    # The two silent failures were 0.0% covered; a floor at or below zero
    # would have admitted them.
    assert mod.CATASTROPHIC_COVERAGE_FLOOR > 0.0

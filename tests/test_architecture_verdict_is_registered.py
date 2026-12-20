"""The architecture test's verdict must follow plan v1.16, not the number.

The registered rule has three outcomes, and the dangerous one is
"not evaluable". A predictor with no variance returns a difference of zero,
which reads exactly like a null unless the window count is consulted first.
That is not hypothetical: the C. albicans attempt put all fourteen covered
loci in a single 10 kb window of ERG11 and produced a difference of exactly
0.0. Reported without the window count it would have looked like a clean
negative result for the hypothesis.

So the thresholds are pinned here against the plan, and the real
C. albicans output is used as a fixture, so that a future change to the
integrator cannot quietly turn a degenerate design into a null.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
FORD = REPO / "data" / "validation" / "loh_architecture" / "ford.json"


def _module():
    path = REPO / "kaggle" / "integrate_ctropicalis_atlas.py"
    spec = importlib.util.spec_from_file_location("integrate_ctropicalis", path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_thresholds_match_the_registered_plan() -> None:
    module = _module()
    assert module.MIN_WINDOWS == 3
    assert module.MIN_OBSERVATIONS == 10
    # Whitespace is collapsed, not just newlines: the plan is hard-wrapped
    # and a wrapped line leaves several spaces where the break was, so
    # replacing only "\n" still fails to match the sentence.
    plan = " ".join((REPO / "ANALYSIS_PLAN.md").read_text().split())
    assert "fewer than three distinct atlas windows" in plan
    assert "fewer than 10 locus observations" in plan


@pytest.mark.parametrize(
    ("windows", "observations", "expected"),
    [
        (1, 47, "not_evaluable"),    # the real C. albicans degeneracy
        (2, 500, "not_evaluable"),   # just under the window threshold
        (3, 9, "not_evaluable"),     # enough windows, too few observations
        (3, 10, "evaluable"),        # both thresholds exactly met
        (17, 44, "evaluable"),
        (None, None, "not_evaluable"),
    ],
)
def test_verdict_follows_the_rule(
    windows: int | None, observations: int | None, expected: str
) -> None:
    module = _module()
    payload = {
        "testable": {"distinct_windows_the_loci_fall_in": windows},
        "observations": {"locus_observations": observations},
    }
    assert module.verdict(payload)[0] == expected


def test_a_zero_difference_in_one_window_is_not_a_null() -> None:
    """The committed C. albicans result must never read as evaluable."""
    if not FORD.exists():
        pytest.skip("the C. albicans architecture output is not in the tree")
    payload = json.loads(FORD.read_text())
    assert payload["testable"]["distinct_windows_the_loci_fall_in"] == 1
    assert payload["primary"]["difference"] == 0.0
    outcome, reason = _module().verdict(payload)
    assert outcome == "not_evaluable"
    assert "not a null result" in reason


def test_missing_blocks_do_not_pass_as_evaluable() -> None:
    module = _module()
    for payload in ({}, {"testable": {}}, {"observations": {}},
                    {"testable": None, "observations": None}):
        assert module.verdict(payload)[0] == "not_evaluable"

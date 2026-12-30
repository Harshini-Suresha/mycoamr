"""Lock v1.45's recovery result and the fixture correction behind it.

The first run of this endpoint reported a median boundary error of 0 bp on
every boundary, because the harness drew tract edges on 10 kb window
boundaries the scan already works in. The registration said uniform and said
nothing about snapping, so the fixture was stricter than registered in the
direction that made the test easier. These tests pin the corrected behaviour
so it cannot drift back.
"""

import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
RESULT = REPO / "data" / "validation" / "v145_loh_recovery.json"

pytestmark = pytest.mark.skipif(not RESULT.exists(), reason="v1.45 not run")


@pytest.fixture(scope="module")
def result():
    return json.loads(RESULT.read_text())


def test_it_was_evaluable_and_met_every_criterion(result):
    assert result["evaluable"] is True
    assert result["primary_met"] is True
    assert result["secondary_met"] is True
    assert result["tertiary_met"] is True


def test_the_thresholds_are_the_registered_ones(result):
    c = result["criteria"]
    assert c["min_usable"] == 180
    assert c["recall_floor"] == 0.80
    assert c["boundary_ceiling_bp"] == 20_000
    assert c["false_call_ceiling"] == 0.10
    assert c["reciprocal_overlap"] == 0.50
    assert result["seed"] == 20261230


def test_the_boundary_error_is_not_zero(result):
    # Zero would mean the fixture snapped tract edges to window edges again.
    # It must be positive, and below one window, which is the finest the scan
    # can localise.
    err = result["scored_arm"]["median_boundary_error_bp"]
    assert 0 < err < 10_000


def test_recovery_does_not_depend_on_the_tract_prior(result):
    # Reported as descriptive: the fitted 100 kb prior improves the marginal
    # likelihood but changes neither recall nor localisation at this size.
    scored = result["scored_arm"]
    descriptive = result["descriptive_arm_measured_tract"]
    assert scored["mean_tract"] == 1_000_000
    assert descriptive["mean_tract"] == 100_000
    assert descriptive["recall"] == scored["recall"]
    assert (descriptive["median_boundary_error_bp"]
            == scored["median_boundary_error_bp"])


def test_the_result_carries_its_own_limit(result):
    # A simulation must not be allowed to read as a validation.
    limit = result["limit"]
    assert "not the biology" in limit
    assert "real LOH" in limit

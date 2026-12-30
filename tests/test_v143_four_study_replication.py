"""v1.43: is 0.1908 C. tropicalis's number, or Fan 2023's?

These lock the scored result against ANALYSIS_PLAN.md's registered criteria,
including the parts that did not pass. The thresholds are read from the
scorer, so a test cannot quietly disagree with the script that produced the
number.
"""

from __future__ import annotations

import json
import pathlib

import pytest

REPO = pathlib.Path(__file__).resolve().parents[1]
RESULT = REPO / "data/validation/v143_trans_score.json"

pytestmark = pytest.mark.skipif(not RESULT.exists(), reason="v1.43 not scored")


@pytest.fixture(scope="module")
def score() -> dict:
    return json.loads(RESULT.read_text())


def test_the_endpoint_is_evaluable_on_its_registered_floor(score):
    assert score["evaluable"] is True
    assert len(score["evaluable_studies"]) >= score["criteria"]["min_studies"]


def test_one_isolate_misses_the_pair_floor_and_is_excluded(score):
    """The floor was registered at 100,000 pairs and is not relaxed."""
    below = [r for r in score["per_isolate"]
             if r.get("measured") and not r["meets_pair_floor"]]
    assert len(below) == 1
    assert below[0]["run"] == "SRR20760337"
    assert below[0]["resolved_pairs"] < score["criteria"]["min_pairs"]
    assert score["isolates_meeting_pair_floor"] == 11


def test_primary_met_the_upper_bound_is_below_the_registered_cap(score):
    assert score["ci95"][1] < score["criteria"]["ci_upper_bound"]
    assert score["primary_met"] is True


def test_secondary_met_the_species_reading_survives(score):
    lo, hi = score["criteria"]["window"]
    assert lo <= score["pooled_p_trans"] <= hi
    assert score["secondary_met"] is True


def test_tertiary_met_on_three_of_four_studies(score):
    assert score["studies_in_window"] == 3
    assert score["tertiary_met"] is True


def test_the_fourth_study_is_outside_and_is_not_rounded_in(score):
    """PRJNA865384 misses by 28 parts per million. It stays outside.

    A criterion that bends by 0.00003 when the result is close is not a
    criterion, so this pins the margin rather than the verdict alone.
    """
    hi = score["criteria"]["window"][1]
    out = [s for s, v in score["per_study"].items() if not v["in_window"]]
    assert out == ["PRJNA865384"]
    est = score["per_study"]["PRJNA865384"]["p_trans"]
    assert est > hi
    assert est - hi < 1e-4


def test_the_pooled_estimate_is_above_the_fan_2023_anchor(score):
    """Inside the window, but not identical to the value it was fixed around."""
    assert score["pooled_p_trans"] > score["descriptive_v143_anchor"] \
        if "descriptive_v143_anchor" in score else \
        score["pooled_p_trans"] > score["descriptive_v141_anchor"]

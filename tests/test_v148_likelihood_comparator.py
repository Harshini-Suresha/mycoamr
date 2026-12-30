"""v1.48: does the posterior beat the caller's own genotype likelihoods?

The comparison is relative by construction. These tests lock the margin and,
just as importantly, the caveat: the absolute Brier scores are poor for both
predictors because the scoring truth is another caller's opinion.
"""

from __future__ import annotations

import json
import pathlib

import pytest

REPO = pathlib.Path(__file__).resolve().parents[1]
RESULT = REPO / "data/validation/v148_likelihood_comparator.json"

pytestmark = pytest.mark.skipif(not RESULT.exists(), reason="v1.48 not scored")


@pytest.fixture(scope="module")
def score() -> dict:
    return json.loads(RESULT.read_text())


def test_the_endpoint_is_evaluable(score):
    assert score["evaluable"] is True


def test_primary_met_the_interval_excludes_no_difference(score):
    pr = score["primary_prior_matched"]
    assert pr["ci95"][0] > 0
    assert pr["met"] is True


def test_the_primary_is_the_prior_matched_comparator_as_registered(score):
    """Registered before the scorer was written, so the harder comparator
    could not be chosen after seeing which one won."""
    assert "primary_prior_matched" in score
    assert "secondary_flat" in score


def test_the_result_does_not_turn_on_which_prior_the_comparator_gets(score):
    a = score["primary_prior_matched"]["mean_diff"]
    b = score["secondary_flat"]["mean_diff"]
    assert abs(a - b) < 0.01


def test_every_isolate_is_ahead_not_just_the_mean(score):
    pr = score["primary_prior_matched"]
    assert pr["n_ahead"] == score["n_usable"]


def test_the_absolute_scores_are_bad_and_that_is_recorded(score):
    """Uniform over three genotypes scores 0.667. Most isolates are worse
    than that for *both* predictors, which bounds what the win means."""
    worse = [r for r in score["per_isolate"]
             if r.get("status") == "measured" and r["brier_mycoamr"] > 2 / 3]
    assert worse, "expected isolates scoring worse than a uniform guess"

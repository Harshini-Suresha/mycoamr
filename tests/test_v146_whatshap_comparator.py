"""Lock v1.46: a second phasing tool agrees 0.5 is wrong and disagrees on the value.

Section 3.3's measurement came from one implementation, so every figure in it
rested on mycoamr's own pair-resolution code. WhatsHap solves the weighted
minimum-error-correction problem instead, which makes agreement evidence about
the genome rather than about our code -- and disagreement evidence about the
quantity's definition.

The registered secondary failed, and that failure is the finding these tests
pin: the near-range trans fraction is implementation-dependent at the
factor-of-two level. The manuscript must keep saying so.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
RESULT = REPO / "data" / "validation" / "v146_whatshap.json"

pytestmark = pytest.mark.skipif(not RESULT.exists(), reason="v1.46 not run")


@pytest.fixture(scope="module")
def result():
    return json.loads(RESULT.read_text())


def test_the_endpoint_is_evaluable(result):
    assert result["evaluable"] is True
    assert result["n_usable"] >= result["criteria"]["min_isolates"]
    assert result["pooled_resolved_pairs"] > 2_000_000


def test_an_independent_tool_also_excludes_the_assumed_half(result):
    assert result["primary_met"] is True
    assert result["pooled_ci95"][1] < result["criteria"]["ci_upper_bound"]
    assert result["pooled_ci95"][1] < 0.5


def test_the_secondary_failed_and_that_is_the_finding(result):
    # If this ever passes, the two tools agree on the value and the
    # implementation-dependence caveat can leave the manuscript. Until then it
    # must stay.
    assert result["secondary_met"] is False
    lo, hi = result["criteria"]["window"]
    assert not (lo <= result["pooled_p_trans"] <= hi)


def test_the_comparison_is_not_confounded_with_cohort(result):
    # The isolates phased here are not the ones behind 0.097, so the matched
    # run on identical inputs is what makes the gap interpretable at all.
    matched = result["matched_same_isolates"]
    assert len(matched["per_isolate"]) == 4
    for row in matched["per_isolate"]:
        assert row["mycoamr_resolved_pairs"] > 0
        assert row["whatshap_resolved_pairs"] > 0


def test_the_gap_is_a_consistent_factor_of_two(result):
    matched = result["matched_same_isolates"]
    assert 1.8 < matched["ratio_min"] < 2.2
    assert 1.8 < matched["ratio_max"] < 2.2


def test_mycoamr_replicates_its_own_window_on_this_third_cohort(result):
    # The window failure is WhatsHap's higher value, not drift in ours.
    lo, hi = result["criteria"]["window"]
    assert lo <= result["matched_same_isolates"]["mycoamr_pooled_p_trans"] <= hi


def test_whatshap_classifies_far_more_pairs_which_is_the_mechanism(result):
    # Transitive phase sets admit pairs with no spanning read; those are the
    # weakly linked ones, which the v1.47 distance dependence makes more often
    # trans. That is why the gap has the sign it does.
    for row in result["matched_same_isolates"]["per_isolate"]:
        assert row["pair_ratio"] > 3.0


def test_the_registered_methodological_caveat_is_recorded(result):
    assert "transitively" in result["caveat"]
    assert "not a replication" in result["caveat"]

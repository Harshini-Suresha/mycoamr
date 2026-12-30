"""Lock v1.47: the asymptote is estimated, not assumed, and not over-claimed.

Section 3.3 previously reported the flat model's constant as a "long-range
asymptote". It is not one: the flat model fits pairs within 600 bp, and in 14
of 15 isolates a distance-dependent model fits better, so P(trans) rises
inside the measured range. None of the four original models estimates the
limit -- three hold it at 0.5 by construction.

These tests pin what the free-asymptote fit found, and equally what it did
not: the interval is too wide to quote a value, so the paper must keep a bound
rather than a point estimate.
"""

import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
RESULT = REPO / "data" / "validation" / "v147_free_asymptote.json"

pytestmark = pytest.mark.skipif(not RESULT.exists(), reason="v1.47 not run")


@pytest.fixture(scope="module")
def result():
    return json.loads(RESULT.read_text())


def test_every_isolate_converged(result):
    assert result["n_isolates"] == 15
    assert result["n_converged"] == 15
    assert result["evaluable"] is True


def test_the_primary_is_met_in_both_arms(result):
    # A model free to return 0.5 does not return it. This is the test the
    # manuscript asserted and did not previously have.
    for arm in ("registered_two_parameter", "amendment_three_parameter"):
        assert result[arm]["primary_met"] is True
        for species in result[arm]["by_species"].values():
            assert species["excludes_half"] is True
            assert species["a_ci95"][1] < 0.5


def test_the_secondary_failed_so_no_point_estimate_may_be_quoted(result):
    # Width above the 0.20 cap: bounded, not pinned. If this ever passes, the
    # manuscript may quote a value -- until then it must not.
    assert result["amendment_three_parameter"]["secondary_met"] is False
    widths = [s["ci_width"]
              for s in result["amendment_three_parameter"]["by_species"].values()]
    assert max(widths) > result["criteria"]["max_ci_width"]


def test_the_distance_term_is_what_earns_the_model_its_place(result):
    # The registered two-parameter arm omits the per-bp term that `bp` and
    # `both` carry, so it loses to them; the three-parameter arm beats all
    # four existing models everywhere.
    assert result["registered_two_parameter"]["n_beating_all_existing_models"] < 15
    assert result["amendment_three_parameter"]["n_beating_all_existing_models"] == 15
    assert result["amendment_three_parameter"]["tertiary_met"] is True


def test_the_asymptote_exceeds_the_flat_constant_in_every_isolate(result):
    # Required by the rise: a flat average over close pairs must sit below
    # the limit it is rising towards.
    for row in result["per_isolate"]:
        assert row["three_param"]["a"] > row["flat_p_trans"]


def test_the_flat_values_are_not_presented_as_the_asymptote(result):
    # The reported asymptotes must differ materially from 0.097 / 0.1908,
    # which are near-range fractions.
    by = result["amendment_three_parameter"]["by_species"]
    assert by["Candida albicans"]["a"] > 0.13
    assert by["Candida tropicalis"]["a"] > 0.21


def test_the_extrapolation_limit_is_recorded(result):
    limit = result["limit"]
    assert "extrapolation" in limit
    assert "not an observed long-range frequency" in limit

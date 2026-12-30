"""v1.49: the C. albicans asymptote on seven isolates rather than three.

Registered knowing the three-isolate answer, which the plan states openly.
These tests pin that the wider fit stays inside the narrower interval and
that v1.47's own width criterion still fails.
"""

from __future__ import annotations

import json
import pathlib

import pytest

REPO = pathlib.Path(__file__).resolve().parents[1]
RESULT = REPO / "data/validation/v149_free_asymptote.json"
PRIOR = REPO / "data/validation/v147_free_asymptote.json"

pytestmark = pytest.mark.skipif(not RESULT.exists(), reason="v1.49 not run")


@pytest.fixture(scope="module")
def score() -> dict:
    return json.loads(RESULT.read_text())


def test_the_fit_converged_everywhere(score):
    assert score["n_converged"] == score["n_isolates"] == 19


def test_primary_met_the_upper_limit_stays_below_one_half(score):
    ca = score["amendment_three_parameter"]["by_species"]["Candida albicans"]
    assert ca["a_ci95"][1] < 0.5


def test_the_base_really_is_seven_isolates(score):
    ca = score["amendment_three_parameter"]["by_species"]["Candida albicans"]
    assert ca["n_isolates"] == 7


@pytest.mark.skipif(not PRIOR.exists(), reason="v1.47 not run")
def test_secondary_met_it_lands_inside_the_three_isolate_interval(score):
    narrow = json.loads(PRIOR.read_text())
    lo, hi = narrow["amendment_three_parameter"]["by_species"][
        "Candida albicans"]["a_ci95"]
    wide = score["amendment_three_parameter"]["by_species"][
        "Candida albicans"]["a"]
    assert lo <= wide <= hi


def test_the_interval_is_still_too_wide_to_quote_a_value(score):
    """v1.47 registered a 0.20 width cap for quoting an estimate. Four more
    isolates did not buy enough precision to clear it, so the paper reports a
    bound and not a value."""
    ca = score["amendment_three_parameter"]["by_species"]["Candida albicans"]
    assert ca["a_ci95"][1] - ca["a_ci95"][0] > 0.20


@pytest.mark.skipif(not PRIOR.exists(), reason="v1.47 not run")
def test_the_tropicalis_arm_is_untouched(score):
    """v1.49 adds C. albicans isolates only; the other arm must not move."""
    before = json.loads(PRIOR.read_text())["amendment_three_parameter"][
        "by_species"]["Candida tropicalis"]["a"]
    after = score["amendment_three_parameter"]["by_species"][
        "Candida tropicalis"]["a"]
    assert before == pytest.approx(after, abs=1e-9)

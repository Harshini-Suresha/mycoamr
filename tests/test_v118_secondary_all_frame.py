"""Lock the v1.18 enrichment-affected secondary, including its negative arm.

The primary (n = 50) gave +2.10 doublings at p = 0.10 with held-out RMSE
improving, which reads as an underpowered trend. This frame adds the isolates
the cohort was actually chosen for -- the ones carrying MIC spread -- and the
trend disappears. Pinning that matters because it is the evidence that the
null is not a sample-size artefact, and because the secondary model's nominal
negative result must not quietly vanish from the record.
"""

import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
RESULT = REPO / "data" / "validation" / "p_no_wt_predicts_mic_ctropicalis_all83.json"

pytestmark = pytest.mark.skipif(not RESULT.exists(), reason="secondary not run")


@pytest.fixture(scope="module")
def cohort():
    return json.loads(RESULT.read_text())["cohorts"]["ctropicalis_secondary_all"]


def test_it_ran_on_eighty_isolates(cohort):
    assert cohort["status"] == "evaluated"
    assert cohort["primary_binary_plus_p_no_wt"]["n"] == 80


def test_the_primary_rule_is_not_met(cohort):
    assert cohort["primary_positive_rule"] is False


def test_the_trend_at_fifty_did_not_survive(cohort):
    p = cohort["primary_binary_plus_p_no_wt"]
    # n = 50 gave +2.103; this frame gives a coefficient far smaller, with an
    # interval spanning zero.
    assert p["coef_extra"] < 1.0
    lo, hi = p["coef_extra_ci95"]
    assert lo < 0 < hi
    assert p["freedman_lane_p"] > 0.05


def test_held_out_prediction_got_worse_not_better(cohort):
    # At n = 50 the full model improved RMSE 1.199 -> 1.088. Here it does not,
    # which is the clearest single statement that there is no signal.
    p = cohort["primary_binary_plus_p_no_wt"]
    assert p["loio_rmse_full"] > p["loio_rmse_reduced"]
    assert p["delta_aic_full_minus_reduced"] > 0


def test_the_nominal_negative_secondary_is_on_the_record(cohort):
    # Registered, opposite in direction to the hypothesis, not claimed, and
    # deliberately not dropped.
    s = cohort["secondary_af_plus_p_no_wt"]
    assert s["coef_extra"] < 0
    assert s["freedman_lane_p"] < 0.05

"""Synthetic tests for the v1.19 call-level analysis.

Synthetic data only: the registered cohort is unrun, and fitting the models
to any real cohort here would turn a pre-registered test into a post hoc one.
"""

import numpy as np
import pytest

from examples.p_no_wt_predicts_mic_calls import analyse, load_calls


def _calls(*, effect: float, n_isolates: int = 30, seed: int = 11):
    rng = np.random.default_rng(seed)
    calls, mic = [], {}
    for i in range(n_isolates):
        run = f"R{i:02d}"
        hard = rng.integers(0, 2, 3)
        p = np.where(hard == 1, np.clip(0.55 + rng.normal(0, 0.15, 3), 0.05, 0.99), 0.995)
        mic[run] = 1.0 + effect * float(p.sum()) + rng.normal(0, 0.3)
        for h, value in zip(hard, p, strict=True):
            calls.append(
                {"run": run, "hard_het": int(h), "p_no_wt_call": float(value), "af": "0.5"}
            )
    return calls, mic


def test_strong_increment_is_detected():
    calls, mic = _calls(effect=2.0)
    result = analyse(calls, mic, permutations=400, resamples=400)
    assert result["status"] == "evaluated"
    assert result["primary_positive_rule"]
    assert result["delta_aic"] < -2


def test_collinear_predictors_are_not_evaluable():
    calls, mic = _calls(effect=2.0)
    for row in calls:
        # Strongly monotone with the hard call while still varied enough
        # to count as informative: the collinearity guard, not the
        # informativeness one, must fire.
        row["p_no_wt_call"] = 0.9 if row["hard_het"] else 0.999
    result = analyse(calls, mic, permutations=50, resamples=50)
    assert result["status"] == "not_evaluable"
    assert "collinear" in result["reason"]


def test_no_informative_het_calls_is_not_evaluable():
    calls, mic = _calls(effect=2.0)
    for row in calls:
        if row["hard_het"]:
            row["p_no_wt_call"] = 0.99
    result = analyse(calls, mic, permutations=50, resamples=50)
    assert result["status"] == "not_evaluable"
    assert "informative het" in result["reason"]


def test_too_few_isolates_is_not_evaluable():
    calls, mic = _calls(effect=2.0, n_isolates=5)
    result = analyse(calls, mic, permutations=50, resamples=50)
    assert result["status"] == "not_evaluable"


def test_load_calls_refuses_missing_columns(tmp_path):
    path = tmp_path / "calls.tsv"
    path.write_text("run\thard_het\nR1\t1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="missing columns"):
        load_calls(path)

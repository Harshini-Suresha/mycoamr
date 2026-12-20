"""Synthetic smoke tests for the v1.18 Bridge B script.

Synthetic data only: fitting the registered models to simulated MICs says
nothing about any real cohort, and these tests must never read one.
"""

import numpy as np
import pytest

from examples.p_no_wt_predicts_mic import analyse_cohort, compare_increment, load_rows


def _rows(*, effect: float, n: int = 40, seed: int = 7) -> list[dict[str, float]]:
    rng = np.random.default_rng(seed)
    binary = rng.integers(0, 3, n).astype(float)
    p_no_wt = np.clip(binary * 0.6 + rng.normal(0, 0.4, n), 0, None)
    af_sum = binary * 0.45 + rng.normal(0, 0.1, n)
    log2_mic = 1.0 + effect * p_no_wt + rng.normal(0, 0.35, n)
    return [
        {
            "log2_mic": float(log2_mic[i]),
            "binary": float(binary[i]),
            "p_no_wt": float(p_no_wt[i]),
            "af_sum": float(af_sum[i]),
            "mic_censored": "",
        }
        for i in range(n)
    ]


def test_strong_increment_is_detected_on_synthetic_data():
    result = compare_increment(
        [r["log2_mic"] for r in _rows(effect=2.0)],
        [r["binary"] for r in _rows(effect=2.0)],
        [r["p_no_wt"] for r in _rows(effect=2.0)],
        permutations=400,
        resamples=400,
    )
    assert result["coef_extra"] > 0
    assert result["delta_aic_full_minus_reduced"] < -2
    assert result["freedman_lane_p"] < 0.05


def test_cohort_below_minimum_is_not_evaluable():
    result = analyse_cohort(_rows(effect=1.0, n=5), permutations=50, resamples=50)
    assert result["status"] == "not_evaluable"


def test_constant_predictor_is_not_evaluable():
    rows = _rows(effect=1.0)
    for row in rows:
        row["p_no_wt"] = 1.0
    result = analyse_cohort(rows, permutations=50, resamples=50)
    assert result["status"] == "not_evaluable"
    assert "constant" in result["reason"]


def test_exclude_censored_drops_flagged_rows():
    rows = _rows(effect=1.0)
    for row in rows[:10]:
        row["mic_censored"] = "above_range"
    kept = analyse_cohort(rows, permutations=100, resamples=100, exclude_censored=True)
    assert kept["n_used"] == kept["n_input"] - 10


def test_load_rows_refuses_a_table_missing_predictors(tmp_path):
    path = tmp_path / "bad.tsv"
    path.write_text("run\tcohort\tlog2_mic\nx\tc\t1.0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="missing columns"):
        load_rows(path)

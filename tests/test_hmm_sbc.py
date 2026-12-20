"""Smoke test for the HMM simulation-based calibration script."""

from examples.hmm_sbc import analyse


def test_sbc_runs_and_scores_windows():
    result = analyse(replicates=3, seed=20261220)
    assert result["windows_scored"] > 0
    assert sum(result["pit_histogram_10_bins"]) == result["windows_scored"]
    assert 0.0 <= result["ece"] <= 1.0

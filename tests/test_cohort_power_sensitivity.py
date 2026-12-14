import json

import pytest

from examples.cohort_power_sensitivity import analyze
from mycoamr.cohort.stats import spearman


def _write_report(path, *, primary_n=10):
    deltas = [1, 1, 2, 0, 1, 0, 0, 1, 0, 1]
    folds = [384, 64, 16, 24, 1.5, 1, 6, 64, 3, 1024]
    report = {
        "plan_sha256": "test-plan",
        "series": [
            {
                "complete": True,
                "unbuffered_delta": delta,
                "mic_fold_change": fold,
            }
            for delta, fold in zip(deltas, folds, strict=True)
        ],
        "primary": {
            "n": primary_n,
            "p": 0.18,
            "ci": [-0.17, 0.89],
        },
    }
    path.write_text(json.dumps(report), encoding="utf-8")
    return deltas, folds


def test_sensitivity_uses_complete_series_and_preserves_input_effect(tmp_path):
    path = tmp_path / "cohort.json"
    deltas, folds = _write_report(path)

    report = analyze(
        path,
        simulations=200,
        refinement_simulations=200,
        null_permutations=2_000,
    )

    assert report["n"] == 10
    assert report["observed_spearman"] == pytest.approx(spearman(deltas, folds))
    assert report["analysis_plan_sha256"] == "test-plan"
    assert report["alternative_model"].startswith("Gaussian copula")


def test_sensitivity_refuses_inconsistent_primary_sample_size(tmp_path):
    path = tmp_path / "cohort.json"
    _write_report(path, primary_n=9)

    with pytest.raises(ValueError, match="does not match"):
        analyze(path, simulations=10, refinement_simulations=10, null_permutations=100)

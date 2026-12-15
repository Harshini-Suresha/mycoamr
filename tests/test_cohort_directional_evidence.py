"""Tests for the post hoc directional summary of the primary endpoint.

The property under test is not just the arithmetic: the summary must
stay supplementary. The pre-registered two-sided test is copied
through, the bootstrap proportion is counts over valid resamples
(including an exact-zero category), and nothing here computes or
implies a one-sided p-value.
"""

import json
import math

import pytest

from examples.cohort_directional_evidence import analyze, render_markdown
from mycoamr.cohort.report import _supplementary_directional
from mycoamr.cohort.report import render_markdown as render_report
from mycoamr.cohort.stats import (
    bootstrap_bca_ci,
    bootstrap_ci,
    bootstrap_directional,
    spearman,
)

# The Ford primary pairs: (log2 MIC fold change, delta unbuffered).
FORD_X = [
    math.log2(fold)
    for fold in (384, 64, 16, 24, 1.5, 1, 6, 64, 3, 1024)
]
FORD_Y = [1, 1, 2, 0, 1, 0, 0, 1, 0, 1]


def test_directional_counts_partition_valid_resamples():
    result = bootstrap_directional(FORD_X, FORD_Y)
    assert result is not None
    assert (
        result["n_positive"] + result["n_negative"] + result["n_zero"]
        == result["n_valid"]
    )
    assert result["n_valid"] + result["n_degenerate"] == result["n_requested"]
    assert result["p_rho_gt_0"] + result["p_rho_lt_0"] + result["p_rho_eq_0"] == (
        pytest.approx(1.0)
    )
    assert result["seed"] == 20261210


def test_directional_regression_values_and_primary_ci_unchanged():
    # Locked to the pre-registered bootstrap stream (seed 20261210,
    # 10,000 resamples): if these move, the primary CI moved too.
    result = bootstrap_directional(FORD_X, FORD_Y)
    assert result["n_positive"] == 9230
    assert result["n_negative"] == 536
    assert result["n_zero"] == 227
    assert result["n_valid"] == 9993
    assert result["p_rho_gt_0"] == pytest.approx(0.9236, abs=1e-4)
    assert bootstrap_ci(FORD_X, FORD_Y) == pytest.approx(
        (-0.16788513371506436, 0.8866586276648859)
    )


def test_directional_perfect_positive_and_negative():
    up = bootstrap_directional([1, 2, 3, 4, 5], [2, 4, 6, 8, 10], resamples=100)
    down = bootstrap_directional([1, 2, 3, 4, 5], [10, 8, 6, 4, 2], resamples=100)
    assert up["p_rho_gt_0"] == 1.0
    assert down["p_rho_gt_0"] == 0.0
    assert down["p_rho_lt_0"] == 1.0


def test_bca_ci_regression_and_refusals():
    # Same stream as the percentile CI; BCa widens the lower tail here.
    assert bootstrap_bca_ci(FORD_X, FORD_Y) == pytest.approx(
        (-0.21718612138153467, 0.8856148855400954)
    )
    # Degenerate bootstrap distribution: z0 undefined, so refuse.
    assert bootstrap_bca_ci([1, 2, 3, 4, 5], [10, 20, 30, 40, 50], resamples=200) is None
    assert bootstrap_bca_ci([1, 1, 1], [1, 2, 3], resamples=100) is None
    # Dropping the lone distinct x leaves a constant: no jackknife.
    assert bootstrap_bca_ci([0, 1, 1, 1, 1], [1, 2, 3, 4, 5], resamples=200) is None


def test_directional_refuses_degenerate_input():
    assert bootstrap_directional([1, 1, 1], [1, 2, 3], resamples=100) is None
    assert bootstrap_directional([1, 2], [1, 2], resamples=100) is None


def _write_cohort(path, *, primary_n=10, stored_rho=None):
    report = {
        "plan_sha256": "test-plan",
        "series": [
            {
                "patient": str(i),
                "complete": True,
                "unbuffered_delta": delta,
                "mic_fold_change": fold,
            }
            for i, (delta, fold) in enumerate(
                zip(FORD_Y, (384, 64, 16, 24, 1.5, 1, 6, 64, 3, 1024), strict=True)
            )
        ],
        "primary": {
            "n": primary_n,
            "rho": spearman(FORD_X, FORD_Y) if stored_rho is None else stored_rho,
            "p": 0.18,
            "ci": [-0.17, 0.89],
        },
    }
    path.write_text(json.dumps(report), encoding="utf-8")
    return report


def _write_mde(path, *, n=10):
    path.write_text(
        json.dumps(
            {
                "n": n,
                "observed_spearman": spearman(FORD_X, FORD_Y),
                "alpha_two_sided": 0.05,
                "target_power": 0.8,
                "critical_absolute_spearman": 0.645,
                "input_sha256": "earlier-report",
                "alternative_model": "Gaussian copula (test fixture)",
                "mde": {
                    "latent_gaussian_correlation": 0.893,
                    "mean_sample_spearman": 0.753,
                    "power": 0.804,
                    "power_ci_95": [0.801, 0.806],
                    "simulations": 100_000,
                },
            }
        ),
        encoding="utf-8",
    )


def test_script_copies_two_sided_primary_and_adds_mde(tmp_path):
    cohort = tmp_path / "cohort.json"
    mde = tmp_path / "mde.json"
    _write_cohort(cohort)
    _write_mde(mde)

    report = analyze(
        cohort, mde_path=mde, resamples=500, primary_resamples=500,
        loo_resamples=300,
    )
    markdown = render_markdown(report)

    # The pre-registered test passes through verbatim.
    assert report["observed_permutation_p_two_sided"] == 0.18
    assert "two-sided" in report["primary_test"]
    assert "post hoc" in report["label"]
    # Directional counts, not a re-signed test.
    d = report["directional_bootstrap"]
    assert d["n_positive"] + d["n_negative"] + d["n_zero"] == d["n_valid"]
    assert 0.0 < d["p_rho_gt_0"] < 1.0
    # Strengthening: primary-aligned run, BCa, leave-one-out stability.
    assert report["directional_primary_aligned"]["n_requested"] == 500
    assert report["bca_ci95"] is not None
    assert report["bca_ci95"][0] < report["observed_spearman"] < report["bca_ci95"][1]
    loo = report["leave_one_out"]
    assert len(loo) == 10
    summary = report["leave_one_out_summary"]
    assert summary["rho_min"] > 0  # no single series carries the sign
    assert summary["p_rho_gt_0_min"] <= summary["p_rho_gt_0_max"]
    assert "Leave-one-series-out" in markdown
    assert "BCa 95% CI" in markdown
    # MDE framing carried from the existing design-sensitivity file.
    assert report["mde_80pct"]["mde"]["mean_sample_spearman"] == pytest.approx(0.753)
    assert report["mde_80pct"]["critical_absolute_spearman"] == pytest.approx(0.645)
    assert "80% power would require" in markdown
    # The guardrails travel with the number.
    assert "not a posterior probability" in markdown
    assert "is not a one-sided p-value" in markdown
    assert "P*(rho* > 0)" in markdown


def test_script_refuses_mismatched_inputs(tmp_path):
    cohort = tmp_path / "cohort.json"
    mde = tmp_path / "mde.json"
    _write_cohort(cohort, primary_n=9)
    _write_mde(mde)
    with pytest.raises(ValueError, match="does not match"):
        analyze(
            cohort, mde_path=mde, resamples=100, primary_resamples=100,
            loo_resamples=100,
        )

    _write_cohort(cohort)
    _write_mde(mde, n=29)
    with pytest.raises(ValueError, match="MDE n=29"):
        analyze(
            cohort, mde_path=mde, resamples=100, primary_resamples=100,
            loo_resamples=100,
        )


def _minimal_report():
    return {
        "generated": "2026-12-15T00:00:00+00:00",
        "isolates_expected": 0,
        "isolates_analysed": 0,
        "min_coverage": 0.95,
        "genome_bp": 14_282_666,
        "plan_sha256": None,
        "series": [],
        "primary": {
            "endpoint": "unbuffered_delta vs log2(MIC fold change)",
            "n": 10,
            "rho": 0.464,
            "ci": [-0.168, 0.887],
            "p": 0.18,
            "note": "",
        },
        "secondary": {},
        "sensitivity": {
            "primary_excluding_low_coverage": {
                "n": 10,
                "rho": 0.464,
                "p": 0.18,
                "ci": [-0.168, 0.887],
            }
        },
        "prediction3": {},
        "mixed_model": {"available": False, "reason": "test fixture"},
        "missing": [],
        "note": "test fixture",
    }


def test_report_supplementary_block_and_old_report_rendering():
    pairs = list(zip(FORD_X, FORD_Y, strict=True))

    old = _minimal_report()
    assert "directional bootstrap" not in render_report(old)

    new = _minimal_report()
    new["supplementary_directional"] = _supplementary_directional(pairs)
    markdown = render_report(new)
    assert "Supplementary: directional bootstrap (post hoc" in markdown
    assert "P*(rho* > 0) = 0.9236" in markdown
    assert "BCa 95% CI" in markdown
    assert new["supplementary_directional"]["bca_ci95"] == pytest.approx(
        (-0.21718612138153467, 0.8856148855400954)
    )
    assert "not a one-sided p-value" in markdown

    too_few = _supplementary_directional(pairs[:2])
    assert too_few["directional"] is None
    assert "not pre-registered" in too_few["label"]

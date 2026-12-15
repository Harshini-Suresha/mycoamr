"""Tests for buffering-prior calibration machinery.

The measured values live in ``data/validation/buffering_calibration.md``.
These tests pin the estimators on cases with known answers and the
regression that motivated the HMM clamp: forward-backward posteriors
can land a few ulp above 1.0, and buffering validates probabilities
strictly, so a real locus could crash the joint computation.
"""

import random

import pytest

from mycoamr.benchmark.buffering_calibration import (
    assess_trans_prior_longrange,
    density_ratio_residual_het,
    fit_trans_switch_models,
    posterior_weighted_het_fraction,
    sensitivity_range,
    synthetic_loh_calibration,
    synthetic_trans_calibration,
    trans_fraction,
    trans_probability_model,
    wilson_interval,
)
from mycoamr.zygosity.buffering import (
    DEFAULT_LOH_RESIDUAL_HET,
    DEFAULT_P_TRANS_UNRESOLVED,
    joint_genotype_posterior,
)
from mycoamr.zygosity.hmm import HMMReport
from mycoamr.zygosity.posterior import posterior_from_counts


class TestWilsonInterval:
    def test_zero_successes(self):
        lo, hi = wilson_interval(0, 53)
        assert lo == 0.0
        assert 0.05 < hi < 0.09

    def test_half_successes_centred_on_half(self):
        lo, hi = wilson_interval(50, 100)
        assert lo < 0.5 < hi
        assert hi - lo == pytest.approx(0.19, abs=0.02)

    def test_no_data_is_the_full_interval(self):
        assert wilson_interval(0, 0) == (0.0, 1.0)


class TestEstimators:
    def test_trans_fraction(self):
        result = trans_fraction(cis=53, trans=0)
        assert result["n"] == 53
        assert result["fraction"] == 0.0
        assert result["wilson_hi"] == pytest.approx(0.068, abs=0.005)

    def test_density_ratio(self):
        result = density_ratio_residual_het(
            het_in_tracts=74, bp_in_tracts=1_000_000,
            het_outside=8000, bp_outside=1_000_000,
        )
        assert result["ratio"] == pytest.approx(74 / 8000)

    def test_posterior_weighted_fraction(self):
        sites = [(True, 1.0), (False, 1.0), (True, 0.0)]
        assert posterior_weighted_het_fraction(sites) == pytest.approx(0.5)

    def test_sensitivity_range(self):
        result = sensitivity_range([0.0, 0.5, 1.0], [0.1, 0.5, 0.9])
        assert result["median_abs_delta"] == pytest.approx(0.1)
        assert result["max_abs_delta"] == pytest.approx(0.1)


class TestSyntheticCalibration:
    def test_residual_het_misspecification_is_cheap(self):
        results = synthetic_loh_calibration(reps=600)
        for scenario in ("eps_true=0.0", "eps_true=0.02", "eps_true=0.08", "eps_true=0.2"):
            cell = results[scenario]
            assert cell["brier"] < 0.05  # type: ignore[index]
            assert abs(cell["mean_predicted"] - cell["observed_frequency"]) < 0.03  # type: ignore[index]

    def test_trans_gap_is_smallest_at_the_prior(self):
        results = synthetic_trans_calibration(reps=2000)
        gap_at_prior = results["pi_true=0.5"]["calibration_gap"]  # type: ignore[index]
        gap_at_extreme = results["pi_true=0.9"]["calibration_gap"]  # type: ignore[index]
        assert gap_at_prior < 0.05
        assert gap_at_extreme > 0.3


class TestHmmPosteriorBounds:
    def test_loh_probability_is_clamped_to_one(self):
        report = HMMReport(
            species="Candida albicans",
            ploidy=2,
            window_size=10_000,
            usable=True,
            window_posteriors={"chr1": (1.0000000000038654, -1e-16)},
        )
        assert report.loh_probability("chr1", 5) == 1.0
        assert report.loh_probability("chr1", 10_005) == 0.0

    def test_joint_posterior_accepts_clamped_probabilities(self):
        report = HMMReport(
            species="Candida albicans",
            ploidy=2,
            window_size=10_000,
            usable=True,
            window_posteriors={"chr1": (1.0000000000038654,)},
        )
        joint = joint_genotype_posterior(
            posterior_from_counts(25, 25), report.loh_probability("chr1", 5)
        )
        assert joint is not None
        assert sum(joint.as_tuple()) == pytest.approx(1.0)


class TestTransSwitchFit:
    def test_recovers_simulated_step_and_block_parameters(self):
        rng = random.Random(7)
        records = []
        for steps in range(1, 9):
            for dist in (50, 150, 300, 550):
                p = trans_probability_model(dist, steps, q=0.04, block_bp=3000)
                n = 2000
                trans = sum(1 for _ in range(n) if rng.random() < p)
                records.append(
                    {
                        "distance_bp": dist,
                        "steps": steps,
                        "cis": n - trans,
                        "trans": trans,
                        "ambiguous": 10,
                        "insufficient": 20,
                    }
                )
        fit = fit_trans_switch_models(records)
        both = fit["models"]["both"]
        assert both["q_per_step"] == pytest.approx(0.04, abs=0.01)
        assert both["block_bp"] == pytest.approx(3000, rel=0.5)
        # The structured models must beat the flat one on structured data.
        assert both["aic"] < fit["models"]["flat"]["aic"]
        assert fit["n_resolved_pairs"] == 64000
        assert fit["n_ambiguous_pairs"] == 320

    def test_no_resolved_pairs_is_refused(self):
        with pytest.raises(ValueError, match="no resolved"):
            fit_trans_switch_models(
                [{"distance_bp": 10, "steps": 1, "cis": 0, "trans": 0}]
            )


def _longrange_records(*, q_true, scale=1.0, seed=11, n_per=600):
    """Simulated long-read records across the plan's distance bins."""
    rng = random.Random(seed)
    records = []
    for dist in (300, 1500, 5000, 15000):
        for steps in range(1, 9):
            p = min(0.49, scale * trans_probability_model(dist, steps, q=q_true))
            trans = sum(1 for _ in range(n_per) if rng.random() < p)
            records.append(
                {
                    "distance_bp": dist,
                    "steps": steps,
                    "cis": n_per - trans,
                    "trans": trans,
                    "ambiguous": 3,
                    "insufficient": 7,
                }
            )
    return records


class TestLongrangeAssessment:
    def test_consistent_when_long_range_follows_the_step_model(self):
        records = _longrange_records(q_true=0.0271)
        result = assess_trans_prior_longrange(records, q_short=0.0271)
        assert result["verdict"] == "consistent_with_short_read_step_model"
        assert result["n_resolved_pairs"] == 32 * 600
        assert result["n_ambiguous_pairs"] == 32 * 3
        bins = result["by_distance_bin"]  # type: ignore[assignment]
        assert [b["distance_bin"] for b in bins] == [
            "≤600 bp",
            "600 bp–2 kb",
            "2–10 kb",
            ">10 kb",
        ]
        assert all(b["ci_includes_prediction"] for b in bins)
        # The refit on the same records recovers the generating q.
        refit = result["refit"]["models"]  # type: ignore[index]
        assert abs(refit["step"]["q_per_step"] - 0.0271) < 0.01

    def test_systematically_below_when_trans_stays_low_at_long_range(self):
        records = _longrange_records(q_true=0.0271, scale=0.25)
        result = assess_trans_prior_longrange(records, q_short=0.0271)
        assert result["verdict"] == "systematically_below_step_model"

    def test_systematically_above_when_trans_rises_too_fast(self):
        records = _longrange_records(q_true=0.0271, scale=1.9)
        result = assess_trans_prior_longrange(records, q_short=0.0271)
        assert result["verdict"] == "systematically_above_step_model"

    def test_no_resolved_pairs(self):
        result = assess_trans_prior_longrange(
            [{"distance_bp": 5000, "steps": 2, "cis": 0, "trans": 0}],
            q_short=0.0271,
        )
        assert result["verdict"] == "no_resolved_pairs"
        assert result["refit"] is None

    def test_bin_edges(self):
        records = [
            {"distance_bp": d, "steps": 1, "cis": 90, "trans": 10}
            for d in (600, 601, 2000, 2001, 10000, 10001)
        ]
        result = assess_trans_prior_longrange(records, q_short=0.0271)
        counts = [b["n_resolved"] for b in result["by_distance_bin"]]  # type: ignore[index]
        assert counts == [100, 200, 200, 100]


def test_defaults_are_the_calibrated_values():
    # Values unchanged by calibration; the bounds around them are in
    # data/validation/buffering_calibration.md.
    assert DEFAULT_LOH_RESIDUAL_HET == 0.02
    assert DEFAULT_P_TRANS_UNRESOLVED == 0.5

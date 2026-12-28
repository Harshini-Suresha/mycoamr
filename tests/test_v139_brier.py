"""v1.39's scorer, checked on synthetic data before it saw a real isolate.

The point of this endpoint is that an information-free predictor fails by
construction rather than by luck, so that property is tested directly here:
it is the whole reason v1.39 exists, and v1.36's criteria did not have it.
"""

from __future__ import annotations

import importlib.util
import random
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "score_v139_brier", REPO / "examples" / "score_v139_brier.py")
mod = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(mod)


def _truths(n: int = 600, seed: int = 7) -> list[int]:
    """A genotype mix with no class absent, so climatology is well defined."""
    rng = random.Random(seed)
    return [rng.choices((0, 1, 2), weights=(0.45, 0.35, 0.20))[0]
            for _ in range(n)]


def test_constant_predictor_scores_exactly_zero():
    """The control v1.36 could not reject must score 0, not merely 'poorly'."""
    truths = _truths()
    clim = mod.climatology(truths)
    result = mod.score_isolate([clim] * len(truths), truths)
    assert result["bss"] == pytest.approx(0.0, abs=1e-12)


def test_no_constant_can_beat_climatology():
    """Climatology minimises Brier among constants, so no constant passes."""
    truths = _truths()
    for probs in ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (1 / 3, 1 / 3, 1 / 3),
                  (0.5, 0.3, 0.2), (0.2, 0.2, 0.6)):
        bss = mod.score_isolate([probs] * len(truths), truths)["bss"]
        assert bss <= 1e-12, f"constant {probs} scored positive skill {bss}"


def test_an_informative_predictor_does_beat_it():
    """A predictor that knows something must clear the bar, or the test is
    unpassable rather than merely strict."""
    truths = _truths()
    sharp = [tuple(0.8 if i == t else 0.1 for i in range(3)) for t in truths]
    assert mod.score_isolate(sharp, truths)["bss"] > 0.5


def test_a_confidently_wrong_predictor_is_punished():
    """A strictly proper rule must make overconfident error worse than
    ignorance -- this is how the endpoint can return NEGATIVE."""
    truths = _truths()
    wrong = [tuple(0.9 if i == (t + 1) % 3 else 0.05 for i in range(3))
             for t in truths]
    assert mod.score_isolate(wrong, truths)["bss"] < 0


def test_perfect_calibration_without_sharpness_earns_nothing():
    """Climatology is perfectly calibrated and still scores zero, which is
    why calibration error alone could not have been the criterion."""
    truths = _truths()
    clim = mod.climatology(truths)
    assert sum(clim) == pytest.approx(1.0)
    assert mod.score_isolate([clim] * len(truths), truths)["bss"] == pytest.approx(0.0, abs=1e-12)


def test_degenerate_isolate_reports_none_not_zero():
    """One genotype everywhere leaves skill undefined; it must not be
    silently counted as a pass or a fail."""
    truths = [1] * 50
    assert mod.score_isolate([(0.1, 0.8, 0.1)] * 50, truths)["bss"] is None


def test_bootstrap_ci_is_deterministic_and_brackets_the_mean():
    values = [0.1, 0.2, 0.15, -0.05, 0.3, 0.22, 0.18, 0.05]
    lo1, hi1 = mod.bootstrap_mean_ci(values, resamples=2000)
    lo2, hi2 = mod.bootstrap_mean_ci(values, resamples=2000)
    assert (lo1, hi1) == (lo2, hi2)
    assert lo1 < sum(values) / len(values) < hi1


def test_brier_matches_hand_computation():
    assert mod.brier((1.0, 0.0, 0.0), 0) == pytest.approx(0.0)
    assert mod.brier((0.0, 1.0, 0.0), 0) == pytest.approx(2.0)
    assert mod.brier((0.5, 0.5, 0.0), 0) == pytest.approx(0.5)

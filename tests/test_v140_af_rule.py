"""v1.40's scorer, checked on synthetic data before the cohort was called.

v1.39's weakness was a comparator anything could beat. These tests check the
opposite property: that this comparator is genuinely hard, so a POSITIVE
means something and a NEGATIVE is reachable.
"""

from __future__ import annotations

import importlib.util
import random
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "score_v140_af_rule", REPO / "examples" / "score_v140_af_rule.py")
mod = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(mod)


def _counts(n=400, seed=11):
    """Read counts spanning clean homozygotes and ambiguous middles."""
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        depth = rng.randint(8, 120)
        af = rng.choice([0.0, 0.03, 0.45, 0.5, 0.55, 0.95, 1.0, 0.18, 0.82])
        alt = round(depth * af)
        out.append((depth - alt, alt))
    return out


def _truth_from(ref, alt):
    af = alt / (ref + alt) if (ref + alt) else 0.5
    return 0 if af < 0.2 else (2 if af >= 0.8 else 1)


def test_the_rule_matches_its_registered_constants():
    assert mod.af_rule(100, 0) == (0.9, 0.05, 0.05)
    assert mod.af_rule(50, 50) == (0.05, 0.9, 0.05)
    assert mod.af_rule(0, 100) == (0.05, 0.05, 0.9)
    assert mod.af_rule(0, 0) == pytest.approx((1 / 3, 1 / 3, 1 / 3))
    # the boundaries are closed the way the registration states
    assert mod.af_rule(80, 20) == (0.05, 0.9, 0.05)   # af 0.20 -> het
    assert mod.af_rule(20, 80) == (0.05, 0.05, 0.9)   # af 0.80 -> hom alt


def test_a_predictor_identical_to_the_rule_earns_exactly_zero():
    """The comparator is not beatable by copying it: no free POSITIVE."""
    counts = _counts()
    rules = [mod.af_rule(r, a) for r, a in counts]
    truths = [_truth_from(r, a) for r, a in counts]
    out = mod.paired_delta(rules, rules, truths)
    assert out["delta"] == pytest.approx(0.0, abs=1e-12)


def test_the_comparator_is_hard_not_a_straw_man():
    """Unlike climatology, the rule is already nearly right on clean sites,
    so its Brier is small and the margin available is small."""
    counts = _counts()
    rules = [mod.af_rule(r, a) for r, a in counts]
    truths = [_truth_from(r, a) for r, a in counts]
    import statistics
    b_rule = statistics.fmean(mod.brier(x, t) for x, t in zip(rules, truths, strict=True))
    assert b_rule < 0.05, "the comparator should already be good"


def test_a_better_calibrated_predictor_wins():
    counts = _counts()
    rules = [mod.af_rule(r, a) for r, a in counts]
    truths = [_truth_from(r, a) for r, a in counts]
    sharp = [tuple(0.98 if i == t else 0.01 for i in range(3)) for t in truths]
    assert mod.paired_delta(sharp, rules, truths)["delta"] > 0


def test_an_overconfident_wrong_predictor_loses():
    """NEGATIVE must be reachable, or the endpoint proves nothing."""
    counts = _counts()
    rules = [mod.af_rule(r, a) for r, a in counts]
    truths = [_truth_from(r, a) for r, a in counts]
    bad = [tuple(0.9 if i == (t + 1) % 3 else 0.05 for i in range(3)) for t in truths]
    assert mod.paired_delta(bad, rules, truths)["delta"] < 0


def test_thresholds_are_the_reused_bar():
    assert mod.MIN_ADVANTAGE == 24
    assert mod.N_ISOLATES == 28
    assert mod.MIN_SCORABLE == 24

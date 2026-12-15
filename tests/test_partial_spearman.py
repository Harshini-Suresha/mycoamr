"""The confounder control: does zygosity predict MIC beyond variant burden?

Unbuffered resistance variants are a strict subset of matched ones, so the
two always correlate. These tests pin the behaviour that distinguishes "the
zygosity matters" from "this isolate simply carries more resistance
variants", including the cases where the question has no answer and the
function must refuse rather than return a number.
"""

from __future__ import annotations

import random

import pytest

from mycoamr.cohort.stats import partial_permutation_p, partial_spearman


class TestPartialSpearman:
    def test_confounder_explains_everything(self) -> None:
        """y driven only by z, x pure noise: the partial must collapse."""
        rng = random.Random(11)
        z = [rng.random() for _ in range(80)]
        x = [rng.random() for _ in range(80)]
        y = [zi * 3 + rng.gauss(0, 0.05) for zi in z]
        rho = partial_spearman(x, y, z)
        assert rho is not None
        assert abs(rho) < 0.3, f"x credited for z's effect: {rho}"

    def test_real_effect_survives(self) -> None:
        """y driven by x as well as z: the partial must keep it."""
        rng = random.Random(12)
        z = [rng.random() for _ in range(80)]
        x = [rng.random() for _ in range(80)]
        y = [zi * 2 + xi * 2 + rng.gauss(0, 0.05) for zi, xi in zip(x, z, strict=True)]
        rho = partial_spearman(x, y, z)
        assert rho is not None
        assert rho > 0.5

    def test_refuses_when_z_determines_x(self) -> None:
        """Holding z fixed leaves nothing to ask when z *is* x."""
        rng = random.Random(13)
        z = [rng.random() for _ in range(40)]
        y = [rng.random() for _ in range(40)]
        assert partial_spearman(z, y, z) is None

    def test_refuses_on_constant_input(self) -> None:
        assert partial_spearman([1.0] * 20, list(range(20)), list(range(20))) is None

    def test_refuses_when_too_few_points(self) -> None:
        assert partial_spearman([1.0, 2.0], [1.0, 2.0], [1.0, 2.0]) is None

    def test_length_mismatch_refused(self) -> None:
        assert partial_spearman([1.0, 2.0, 3.0, 4.0], [1.0, 2.0], [1.0, 2.0]) is None

    def test_bounded(self) -> None:
        """Floating point must not push the partial outside [-1, 1]."""
        rng = random.Random(14)
        for seed in range(12):
            n = 30
            r = random.Random(seed)
            z = [r.random() for _ in range(n)]
            x = [zi + r.gauss(0, 0.01) for zi in z]
            y = [zi + r.gauss(0, 0.01) for zi in z]
            rho = partial_spearman(x, y, z)
            if rho is not None:
                assert -1.0 <= rho <= 1.0
        assert rng is not None


class TestFreedmanLane:
    """Permuting y outright would test the wrong null; this checks it doesn't."""

    def test_null_is_calibrated_when_only_z_acts(self) -> None:
        """The false-positive rate, not one draw.

        A single dataset where ``z`` alone drives ``y`` can still show a
        partial rho of 0.2 by chance, so asserting a large p on one draw
        tests the seed rather than the method. What must hold is the rate:
        across independent datasets the test should reject at about alpha,
        not far above it. Were the permutation naive -- shuffling the MIC
        outright instead of only the part the confounder leaves unexplained
        -- this rate would be badly inflated, because z's own strong
        association would be read as the predictor's.
        """
        p_values = []
        for seed in range(30):
            rng = random.Random(1000 + seed)
            z = [rng.random() for _ in range(60)]
            x = [rng.random() for _ in range(60)]
            y = [zi * 3 + rng.gauss(0, 0.05) for zi in z]
            value = partial_permutation_p(x, y, z, permutations=400, seed=7)
            if value is not None:
                p_values.append(value)
        assert len(p_values) >= 25
        false_positives = sum(1 for v in p_values if v < 0.05) / len(p_values)
        assert false_positives <= 0.2, (
            f"rejects the null in {false_positives:.0%} of draws where the "
            f"confounder explains everything"
        )
        median = sorted(p_values)[len(p_values) // 2]
        assert median > 0.25, f"p skewed low under the null: median {median}"

    def test_real_effect_is_detected(self) -> None:
        rng = random.Random(22)
        z = [rng.random() for _ in range(60)]
        x = [rng.random() for _ in range(60)]
        y = [zi * 2 + xi * 2 + rng.gauss(0, 0.05) for zi, xi in zip(x, z, strict=True)]
        p = partial_permutation_p(x, y, z, permutations=2000, seed=5)
        assert p is not None
        assert p < 0.01

    def test_p_can_never_be_zero(self) -> None:
        """The (1 + hits) / (1 + B) convention, as the primary test uses."""
        rng = random.Random(23)
        z = [rng.random() for _ in range(40)]
        x = [rng.random() for _ in range(40)]
        y = [xi * 5 + rng.gauss(0, 0.01) for xi in x]
        p = partial_permutation_p(x, y, z, permutations=200, seed=5)
        assert p is not None
        assert p > 0.0

    def test_deterministic_for_a_seed(self) -> None:
        rng = random.Random(24)
        z = [rng.random() for _ in range(40)]
        x = [rng.random() for _ in range(40)]
        y = [zi + xi + rng.gauss(0, 0.2) for zi, xi in zip(x, z, strict=True)]
        a = partial_permutation_p(x, y, z, permutations=500, seed=99)
        b = partial_permutation_p(x, y, z, permutations=500, seed=99)
        assert a == b

    def test_refuses_when_partial_refuses(self) -> None:
        z = [float(i) for i in range(30)]
        y = [float(i) * 2 for i in range(30)]
        assert partial_permutation_p(z, y, z, permutations=100) is None


@pytest.mark.parametrize("n", [4, 5, 10])
def test_small_n_still_answers_or_refuses_cleanly(n: int) -> None:
    r = random.Random(n)
    z = [r.random() for _ in range(n)]
    x = [r.random() for _ in range(n)]
    y = [r.random() for _ in range(n)]
    rho = partial_spearman(x, y, z)
    assert rho is None or -1.0 <= rho <= 1.0

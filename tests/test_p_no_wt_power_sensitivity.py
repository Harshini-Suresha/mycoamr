"""The design-sensitivity sweep must use the registered statistic, and be calibrated.

Two properties matter and neither is obvious from reading the output.

The sweep computes the partial F through a fast residual projection, because
the design matrix is fixed while only the outcome changes. If that fast path
disagreed with the statistic v1.18 actually used, the reported minimum
detectable effect would describe a different test from the one that produced
the null -- and nothing in the numbers would show it.

Second, a power curve is only interpretable if the test holds its nominal
size. At a true increment of zero the rejection rate must sit near alpha; if
it sat at 0.20 the whole curve would be shifted and the MDE meaningless.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parent.parent


def _load(name: str):
    path = REPO / "examples" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def sweep():
    return _load("p_no_wt_power_sensitivity")


@pytest.fixture(scope="module")
def registered():
    return _load("p_no_wt_predicts_mic")


def test_fast_path_matches_the_registered_statistic(sweep, registered) -> None:
    rng = np.random.default_rng(11)
    for _ in range(25):
        n = 25
        binary = rng.integers(1, 5, n).astype(float)
        p_no_wt = binary + rng.normal(0, 0.1, n)
        y = 1.0 + 0.5 * binary + rng.normal(0, 2.0, n)
        x_r = np.column_stack([np.ones(n), binary])
        x_f = np.column_stack([x_r, p_no_wt])

        mine = sweep._partial_f(
            sweep._residual_maker(x_r)(y[:, None]),
            sweep._residual_maker(x_f)(y[:, None]),
            n, x_f.shape[1],
        )[0]
        _, rss_r, _ = registered._ols(x_r, y)
        _, rss_f, _ = registered._ols(x_f, y)
        theirs = registered._partial_f(rss_r, rss_f, n, x_f.shape[1])
        assert np.isclose(mine, theirs, rtol=1e-9, atol=1e-12)


def test_the_sweep_holds_its_nominal_size(sweep) -> None:
    """At a true increment of zero, rejection must sit near alpha."""
    rng = np.random.default_rng(3)
    n = 25
    binary = rng.integers(1, 5, n).astype(float)
    p_no_wt = binary + rng.normal(0, 0.28, n)
    power = sweep.power_at(
        0.0, binary=binary, p_no_wt=p_no_wt,
        intercept=1.0, slope=0.5, sigma=2.0,
        simulations=150, permutations=99,
        rng=rng,
    )
    assert power == pytest.approx(sweep.ALPHA, abs=0.06)


def test_power_rises_with_the_true_increment(sweep) -> None:
    rng = np.random.default_rng(5)
    n = 25
    binary = rng.integers(1, 5, n).astype(float)
    p_no_wt = binary + rng.normal(0, 0.28, n)
    low = sweep.power_at(
        0.0, binary=binary, p_no_wt=p_no_wt, intercept=1.0, slope=0.5,
        sigma=2.0, simulations=120, permutations=99, rng=rng)
    high = sweep.power_at(
        12.0, binary=binary, p_no_wt=p_no_wt, intercept=1.0, slope=0.5,
        sigma=2.0, simulations=120, permutations=99, rng=rng)
    assert high > low + 0.3

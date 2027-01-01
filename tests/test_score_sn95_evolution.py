"""The exact permutation must enumerate every parent set, not sample.

With 4 parents among 51 isolates the registered test is an exact
enumeration over C(51, 4) assignments. A Monte Carlo version would make
the reported p depend on the seed; the enumeration's value on a fixture
where the observed split is the most extreme possible is known exactly
(1/C(n, k)), which is what makes the test falsifiable here.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]


def _load(name: str):
    path = REPO / "examples" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def scorer():
    return _load("score_sn95_evolution")


def test_exact_permutation_extreme_split(scorer) -> None:
    values = np.array([10.0, 11.0, 12.0, 1.0, 2.0, 3.0])
    is_parent = np.array([True, True, True, False, False, False])
    assert scorer.exact_permutation_p(
        values, is_parent, alternative="greater") == pytest.approx(1 / 20)
    assert scorer.exact_permutation_p(
        values, is_parent, alternative="two-sided") == pytest.approx(2 / 20)


def test_exact_permutation_null_split_is_large(scorer) -> None:
    values = np.array([2.0, 4.0, 6.0, 1.0, 3.0, 5.0])
    is_parent = np.array([True, True, True, False, False, False])
    p = scorer.exact_permutation_p(values, is_parent, alternative="two-sided")
    assert p > 0.5

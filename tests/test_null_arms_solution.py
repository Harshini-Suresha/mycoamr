"""The uninformative-null remedy must fix the mechanism, not just re-run it.

Three properties carry the argument and each can fail silently:

1. The audit must reproduce the registered diagnosis from the raw inputs
   (about 60% rank-deficient bootstrap designs on the national-survey arm),
   or the "solution" is describing a different problem from the one the
   MDE extension measured.
2. The balanced design must be full rank *by construction* -- every
   stratum x arm cell populated -- so the bootstrap CI condition that was
   unsatisfiable on the old cohorts becomes satisfiable.
3. The carrier-only contrast must refuse where there are fewer than four
   carriers, rather than emit a slope identified by two points.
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
def sol():
    return _load("null_arms_solution")


def test_audit_reproduces_registered_rank_deficiency(sol) -> None:
    rows = sol.load(
        "data/validation/p_no_wt_input_ctropicalis_national_survey.tsv")
    audit = sol.audit_arm(rows, seed=3)
    # The MDE extension reported 1,196/2,000 = 0.598 rank-deficient.
    assert audit["bootstrap_rank_deficient_fraction"] == pytest.approx(
        0.598, abs=0.03)
    assert audit["n_carriers"] == 2


def test_balanced_design_is_full_rank(sol) -> None:
    stratum, unbuf = sol._strata_design(40)
    X = np.column_stack([sol._dummies(stratum, 4), unbuf])
    assert np.linalg.matrix_rank(X) == X.shape[1]
    # Every stratum-by-arm cell is populated, so a within-cell bootstrap
    # resample can never drop a dimension.
    cells = set(zip(stratum.tolist(), unbuf.tolist(), strict=True))
    assert len(cells) == 8


def test_carrier_contrast_refuses_two_carriers(sol) -> None:
    rows = sol.load(
        "data/validation/p_no_wt_input_ctropicalis_national_survey.tsv")
    out = sol.carrier_contrast(rows, seed=5)
    assert out["estimable"] is False
    assert out["n_carriers"] == 2


def test_analytic_sample_size_scaling(sol) -> None:
    # n grows with sigma^2 / delta^2; doubling sigma quadruples n.
    ratio = (sol.analytic_n_per_group(2.0, 1.0)
             / sol.analytic_n_per_group(1.0, 1.0))
    assert ratio == pytest.approx(4.0, abs=0.3)
    assert sol.analytic_n_per_group(1.0, 1.0) == 16
    assert sol.analytic_n_per_group(2.0, 2.0) == 16


def test_tobit_beats_ols_at_ceiling(sol) -> None:
    chk = sol.censoring_check(sims=30, seed=10)
    assert chk["mean_censored_fraction"] > 0.0
    assert abs(chk["tobit_mean_bias"]) < abs(chk["ols_mean_bias"])

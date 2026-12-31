"""The stratified run must refuse thin strata and reproduce v1.38's OLS.

Two properties carry the result. The eligibility floor must refuse strata
without both states (the failure mode of every prior arm), and the join
must be the v1.38 cohort it claims to be: the continuous-dosage OLS on the
joined rows has to return v1.38's published beta, or the primary's new
number is describing different data from the one already on record.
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
def run():
    return _load("carrier_stratified_tobit_run")


def test_state_thresholds(run) -> None:
    assert run.state_of(0.999) == 1
    assert run.state_of(0.000001) == 0
    assert run.state_of(0.5) is None


def test_primary_stratum_eligible_with_registered_counts(run) -> None:
    rows = run.load_rows()
    assert len(rows) == 119
    audit = run.eligibility_audit(rows)
    primary = audit["Y132F, S154F"]
    assert primary["n_buffered"] == 16
    assert primary["n_unbuffered"] == 14
    assert primary["n_intermediate"] == 0
    assert primary["eligible"] is True
    # Every other CN=2 stratum is below the floor and must be refused.
    for stratum, block in audit.items():
        if stratum != "Y132F, S154F":
            assert block["eligible"] is False, stratum


def test_continuous_dosage_ols_reproduces_v138(run) -> None:
    rows = run.load_rows()
    y = np.array([r["log2_mic"] for r in rows])
    X = np.column_stack([
        np.ones(len(rows)),
        np.array([r["n_subs"] for r in rows]),
        np.array([r["cn"] for r in rows]),
        np.array([r["aneuploidy"] for r in rows]),
        np.array([r["p_no_wt"] for r in rows]),
    ])
    beta, _, aic_f = run._ols(X, y)
    _, _, aic_r = run._ols(X[:, :-1], y)
    # v1.38 published: beta +0.379, delta-AIC +0.786.
    assert beta[-1] == pytest.approx(0.379, abs=0.01)
    assert aic_f - aic_r == pytest.approx(0.786, abs=0.01)

"""Alt-dosage decomposition must not smuggle in Fan's heterozygosity column.

The dosage analysis exists because P(no WT) saturates at CN>2. Its
integrity depends on AFs coming from read depths (the v1.38 parser), not
from Fan's published heterozygosity calls, and on the alt+WT = CN identity
holding exactly, so the alt/|CN reparameterisation cannot drift.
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
def dosage():
    return _load("fan_erg11_alt_dosage")


def test_selftest_recovers_dosage_effects(dosage) -> None:
    assert dosage.selftest() == 0


def test_dosage_identity_and_bounds(dosage) -> None:
    rows, _excluded = dosage.load_dosage_rows()
    assert rows, "no dosage rows loaded - VCF dir or rows TSV missing"
    for r in rows:
        assert r["alt_dosage"] + r["wt_dosage"] == pytest.approx(r["cn"])
        assert 0.0 <= r["af_Y132F"] <= 1.0
        assert r["alt_dosage"] >= 0 and r["wt_dosage"] >= 0
    # Linkage sanity: Y132F and S154F alt fractions track each other.
    pairs = [(r["af_Y132F"], r["af_S154F"]) for r in rows
             if r.get("af_S154F") is not None]
    assert len(pairs) > 50
    corr = float(np.corrcoef([p[0] for p in pairs], [p[1] for p in pairs])[0, 1])
    assert corr > 0.9

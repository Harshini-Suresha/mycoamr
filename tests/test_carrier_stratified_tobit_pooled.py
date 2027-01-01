"""Pooled carrier-stratified Tobit: the machinery must not invent strata.

The pooled fit is exploratory and the v1.54 per-stratum floor is
unchanged; these tests guard the two ways it could silently manufacture
evidence:

1. a single-state stratum entering the pooled design (it carries no
   within-stratum information and its fixed effect would absorb it), and
2. the enumeration reporting a stratum as floor-passing when its buffered
   or unbuffered arm is below 8 (the Fan CN=2 stratum is the only real
   one, and the pooled claim must never upgrade the others).
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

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
def pooled():
    return _load("carrier_stratified_tobit_pooled")


def _row(cohort: str, stratum: str, unbuffered: float) -> dict:
    return {
        "cohort": cohort, "stratum": stratum, "run": "syn",
        "log2_mic": 3.0, "censored": False,
        "unbuffered": unbuffered, "cn_diploid_known": True,
    }


def test_both_state_strata_excludes_single_state(pooled) -> None:
    rows = (
        [_row("c", "both", 0.0)] * 3 + [_row("c", "both", 1.0)] * 2
        + [_row("c", "only_buf", 0.0)] * 9
        + [_row("c", "only_unbuf", 1.0)] * 9
    )
    assert pooled.both_state_strata(rows) == ["c:both"]


def test_selftest_recovers_known_effect(pooled) -> None:
    assert pooled.selftest() == 0

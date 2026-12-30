"""v1.51 secondary and tertiary: the trans prior is live, not inert.

Moving `p_trans_unresolved` between the assumed 0.5 and the shipped measured
0.097 moves P(no wild-type copy) by more than 0.05 on 62% of resistance calls
and flips 24% of buffered/not-buffered verdicts. This could have gone the
other way -- the LOH mean tract length is wrong by an order of magnitude and
moves 0.34% of calls -- so the pass is informative and is pinned here.

The tertiary is descriptive by registration. No bar is asserted on the flip
count; the test pins the recorded number so a change is visible, not a
threshold it must clear.
"""

from __future__ import annotations

import json
import pathlib

import pytest

DATA = pathlib.Path(__file__).resolve().parent.parent / "data" / "validation"
FULL = DATA / "v151_output_sensitivity.json"
NOCOSTE = DATA / "v151_output_sensitivity_nocoste.json"


def _load(p: pathlib.Path) -> dict:
    if not p.exists():
        pytest.skip(f"{p.name} absent")
    return json.loads(p.read_text())


def test_the_secondary_is_met() -> None:
    d = _load(FULL)
    assert d["secondary_met"] is True
    assert d["fraction_moved"] > d["criteria"]["secondary_bar"]
    assert d["fraction_moved"] == pytest.approx(0.6189, abs=5e-4)
    assert d["n_isolates"] == 28


def test_the_priors_compared_are_the_registered_pair() -> None:
    d = _load(FULL)
    assert d["priors_compared"]["assumed"] == 0.5
    assert d["priors_compared"]["measured"] == pytest.approx(0.097)


def test_the_tertiary_is_recorded_without_a_bar() -> None:
    d = _load(FULL)
    assert d["n_verdict_flips"] == 601
    assert "descriptive" in d["criteria"]["tertiary"]
    # no pass/fail key exists for the tertiary, by registration
    assert "tertiary_met" not in d


def test_the_parameter_is_live_rather_than_inert() -> None:
    """Contrast with the LOH tract length, which is wrong and changes 0.34%."""
    d = _load(FULL)
    assert d["fraction_moved"] > 0.5
    assert d["n_verdict_flips"] / d["n_calls"] > 0.20


def test_the_result_does_not_depend_on_the_coste_isolates() -> None:
    full, nc = _load(FULL), _load(NOCOSTE)
    assert nc["n_isolates"] == 25
    assert nc["secondary_met"] is True
    assert abs(full["fraction_moved"] - nc["fraction_moved"]) < 0.02


def test_the_scored_cohort_was_albicans_whatever_the_registration_said() -> None:
    """The registration called the 28-isolate cohort C. tropicalis; it is not.

    This test asserted that nothing shipped for C. tropicalis, which was true
    when written and is no longer: v1.43's five-study pool now ships. What
    matters for THIS endpoint is unchanged -- it was scored at the albicans
    value 0.097, because the cohort is albicans.
    """
    from mycoamr.zygosity.buffering import p_trans_unresolved_for

    d = _load(FULL)
    assert d["species"] == "Candida albicans"
    assert d["priors_compared"]["measured"] == p_trans_unresolved_for("Candida albicans")

"""v1.51: the population difference replicates, and the multiplier was wrong.

Two things are locked here. The first is the registered primary: in every
qualifying genome the unresolved-pair trans fraction's 95% Wilson lower bound
sits strictly above that same genome's own resolved fraction. The second is
the correction this endpoint produced, which matters more than the pass --
v1.50 compared its unresolved 0.3808 against 0.097, a value measured on a
different and laboratory-adjacent cohort, because its scorer never recorded
NCYC 4144's own resolved fraction. Measured directly, that fraction is 0.2959,
so the within-strain gap is +0.08 and not the published "about 3.9 times".

The margins are pinned so that a future change which quietly restores the
cross-cohort comparison fails here.
"""

from __future__ import annotations

import json
import pathlib

import pytest

DATA = pathlib.Path(__file__).resolve().parent.parent / "data" / "validation"
RESULT = DATA / "v151_population_replication.json"
DIAG = DATA / "v151_diagnostic_ncyc4144.json"


def _load(p: pathlib.Path) -> dict:
    if not p.exists():
        pytest.skip(f"{p.name} absent")
    return json.loads(p.read_text())


def test_both_genomes_are_evaluable() -> None:
    r = _load(RESULT)
    assert r["n_evaluable"] == 2
    assert r["evaluable"] is True
    for g in r["genomes"]:
        assert g["fraction_covered"] >= 0.60, g["genome"]
        assert g["unresolved"]["n"] >= 10_000, g["genome"]


def test_the_registered_primary_is_met_in_every_genome() -> None:
    r = _load(RESULT)
    assert r["primary_met"] is True
    for g in r["genomes"]:
        lo = g["unresolved"]["ci95"][0]
        assert lo > g["resolved"]["p_trans"], g["genome"]
        assert g["primary_met"] is True, g["genome"]


@pytest.mark.parametrize(
    "genome,resolved,unresolved",
    [("NCYC4145", 0.3080, 0.3897), ("NCYC4146", 0.2949, 0.3795)],
)
def test_the_measured_fractions_are_what_was_recorded(
    genome: str, resolved: float, unresolved: float
) -> None:
    r = _load(RESULT)
    g = next(x for x in r["genomes"] if x["genome"] == genome)
    assert g["resolved"]["p_trans"] == pytest.approx(resolved, abs=5e-4)
    assert g["unresolved"]["p_trans"] == pytest.approx(unresolved, abs=5e-4)


def test_the_population_gap_is_about_eight_points_not_a_factor_of_four() -> None:
    """The correction. A gap near 0.28 would mean the old framing is back."""
    r = _load(RESULT)
    for g in r["genomes"]:
        margin = g["unresolved"]["ci95"][0] - g["resolved"]["p_trans"]
        assert 0.05 < margin < 0.12, (g["genome"], margin)
        ratio = g["unresolved"]["p_trans"] / g["resolved"]["p_trans"]
        assert ratio < 1.5, (g["genome"], ratio)


def test_ncyc4144_reproduces_v150_and_refutes_the_0097_comparator() -> None:
    d = _load(DIAG)
    g = d["genomes"][0]
    assert g["genome"] == "NCYC4144"
    # v1.50's published unresolved figure, reproduced independently.
    assert g["unresolved"]["p_trans"] == pytest.approx(0.3808, abs=5e-4)
    # Its own resolved fraction is nothing like 0.097.
    assert g["resolved"]["p_trans"] == pytest.approx(0.2959, abs=5e-4)
    assert g["resolved"]["p_trans"] > 0.20


def test_the_default_prior_is_not_the_closer_value() -> None:
    """Pins why 0.5 is kept: direction of error, not accuracy."""
    d = _load(DIAG)
    g = d["genomes"][0]
    truth = g["unresolved"]["p_trans"]
    assert abs(0.5 - truth) > abs(g["resolved"]["p_trans"] - truth)


def test_the_shipped_default_is_still_one_half() -> None:
    from mycoamr.zygosity.buffering import DEFAULT_P_TRANS_UNRESOLVED

    assert DEFAULT_P_TRANS_UNRESOLVED == 0.5

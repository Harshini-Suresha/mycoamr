"""v1.37's builder and scorer must obey the registration, including its vetoes."""

import json
from pathlib import Path

from examples.build_v137_runs import AZOLE_LOCI, CONTROL_LOCI, summarise
from examples.score_v137_loh_selection import (
    ALPHA,
    MIN_DIFFERENCE,
    score_set,
    verdict_for,
)

REPO = Path(__file__).resolve().parents[1]
PLAN = (REPO / "ANALYSIS_PLAN.md").read_text(encoding="utf-8")
COHORT = REPO / "data/validation/v137_cohort.json"


class _Estimate:
    def __init__(self, probability):
        self.probability = probability


class _Record:
    """resistance_calls() filters on confidence direction, so say it explicitly."""

    def __init__(self, direction="resistance"):
        self.confidence = type("Conf", (), {"direction": direction, "strength": 1})()


class _Call:
    def __init__(self, gene, direction="resistance"):
        self.canonical_gene = gene
        self.call = type(
            "C", (), {"gene": gene, "matched": [_Record(direction)]}
        )()


class _Result:
    """Minimal stand-in carrying the fields resistance_calls() reads.

    ``buffering`` is parallel to the *filtered* resistance calls, not to every
    call, which is the contract the real pipeline holds and which
    ``locus_maxima`` asserts.
    """

    def __init__(self, pairs, direction="resistance"):
        self.calls = [_Call(g, direction) for g, _ in pairs]
        self.buffering = (
            [_Estimate(p) for _, p in pairs] if direction == "resistance" else []
        )


def test_cohort_matches_the_registration():
    cohort = json.loads(COHORT.read_text(encoding="utf-8"))
    arms = [r["arm"] for r in cohort["runs"]]
    assert arms.count("evolved") == 47
    assert arms.count("parent") == 4
    assert len({r["run"] for r in cohort["runs"]}) == 51


def test_loci_come_from_the_panel_by_rule():
    from mycoamr.panels import CANDIDA_ALBICANS as panel

    azole = {g.name for g in panel.genes if "azole" in g.drug_classes}
    control = {g.name for g in panel.genes if "azole" not in g.drug_classes}
    assert set(AZOLE_LOCI) == azole
    assert set(CONTROL_LOCI) == control


def test_absent_locus_contributes_zero_against_a_fixed_denominator():
    # One locus at 1.0, nine absent -> 1/10, not 1/1.
    out = summarise(_Result([("ERG11", 1.0)]), AZOLE_LOCI)
    assert out["mean"] == 1.0 / len(AZOLE_LOCI)
    assert out["conditional_mean"] == 1.0
    assert out["n_loci_with_variant"] == 1


def test_a_locus_with_several_variants_takes_the_maximum():
    out = summarise(_Result([("ERG11", 0.2), ("ERG11", 0.9)]), AZOLE_LOCI)
    assert out["per_locus"]["ERG11"] == 0.9
    assert out["n_loci_with_variant"] == 1


def test_no_variants_leaves_the_conditional_undefined():
    out = summarise(_Result([]), AZOLE_LOCI)
    assert out["mean"] == 0.0
    assert out["conditional_mean"] is None


def test_the_control_set_can_only_veto_never_create():
    runs = [{"arm": "evolved", "a": 0.6, "c": 0.6} for _ in range(47)]
    runs += [{"arm": "parent", "a": 0.1, "c": 0.1} for _ in range(4)]
    primary = score_set(runs, "a")
    control = score_set(runs, "c")
    verdict, _ = verdict_for(primary, control)
    # A real azole shift that the control set matches is uninterpretable.
    assert verdict == "UNINTERPRETABLE"

    flat = [dict(r, c=0.1) for r in runs]
    verdict2, _ = verdict_for(score_set(flat, "a"), score_set(flat, "c"))
    assert verdict2 == "POSITIVE"


def test_a_significant_but_small_shift_is_negative():
    runs = [{"arm": "evolved", "a": 0.150 + i * 1e-6, "c": 0.1} for i in range(47)]
    runs += [{"arm": "parent", "a": 0.100 + i * 1e-6, "c": 0.1} for i in range(4)]
    primary = score_set(runs, "a")
    assert primary["p_value"] < ALPHA
    assert primary["difference"] < MIN_DIFFERENCE
    verdict, _ = verdict_for(primary, score_set(runs, "c"))
    assert verdict == "NEGATIVE"


def test_the_plan_states_both_thresholds_and_the_burden_rule():
    assert "2cda1fdcb2ab6d1dbcb2bd0ed7f9e7ab3107d58e8ff6a1ad5c11471731f4669c" in PLAN
    assert "per-run burden" in PLAN
    assert "driven by variant burden rather than by zygosity" in PLAN


def test_sensitivity_only_calls_are_not_counted_as_resistance():
    # FungAMR confidence is signed. A matched sensitivity record is not a
    # resistance mutation, and counting it as one is the bait failure the
    # truth set exists to catch.
    out = summarise(_Result([("ERG11", 0.9)], direction="sensitivity"), AZOLE_LOCI)
    assert out["mean"] == 0.0
    assert out["n_loci_with_variant"] == 0

"""v1.50: phase against a long-read phased diploid assembly.

The endpoint split: read-backed phase agrees with the assembly almost
perfectly, and the prior's own population does not match the one it was
measured on. Both halves are locked here, the failure as firmly as the pass,
because the failure is the part a reader is owed.
"""

from __future__ import annotations

import json
import pathlib

import pytest

REPO = pathlib.Path(__file__).resolve().parents[1]
RESULT = REPO / "data/validation/v150_assembly_phase.json"
TRUTH = REPO / "data/validation/v150_assembly_truth.json"

pytestmark = pytest.mark.skipif(not RESULT.exists(), reason="v1.50 not scored")


@pytest.fixture(scope="module")
def score() -> dict:
    return json.loads(RESULT.read_text())


def test_the_endpoint_clears_both_registered_floors(score):
    c = score["criteria"]
    assert score["fraction_covered"] >= c["min_coverage"]
    assert (score["pairs_both_resolved"] + score["pairs_assembly_only"]
            >= c["min_pairs"])
    assert score["evaluable"] is True


def test_primary_met_read_backed_phase_matches_the_assembly(score):
    assert score["agreement"] >= score["criteria"]["agreement"]
    assert score["primary_met"] is True


def test_the_agreement_rests_on_hundreds_of_thousands_of_pairs(score):
    """A 99.87% agreement matters because of how many pairs it covers."""
    assert score["pairs_both_resolved"] > 100_000
    assert score["agreement"] > 0.99


def test_secondary_failed_and_that_is_the_finding(score):
    """Where the reads cannot resolve a pair, an independent method puts
    trans far above the registered 0.25 bar. The threshold is not moved."""
    assert score["unresolved_ci95"][1] > score["criteria"]["ci_upper_bound"]
    assert score["secondary_met"] is False


def test_tertiary_failed_the_measured_window_does_not_transfer(score):
    lo, hi = score["criteria"]["window"]
    assert not (lo <= score["unresolved_p_trans"] <= hi)
    assert score["tertiary_met"] is False


def test_one_half_is_still_excluded_by_the_orthogonal_method(score):
    """Section 3.3's central claim survives: 0.5 is wrong even here."""
    assert score["unresolved_ci95"][1] < 0.5


def test_the_unresolved_population_is_several_times_the_measured_value(score):
    """The gap, not its sign, is what the manuscript has to report."""
    assert score["unresolved_p_trans"] / 0.097 > 3.0


def test_the_shipped_default_is_still_one_half():
    """This result vindicates keeping 0.5 rather than promoting the measured
    value, so the default must not have drifted."""
    from mycoamr.zygosity.buffering import (
        DEFAULT_P_TRANS_UNRESOLVED,
        MEASURED_P_TRANS_UNRESOLVED,
    )
    assert DEFAULT_P_TRANS_UNRESOLVED == 0.5
    assert MEASURED_P_TRANS_UNRESOLVED != DEFAULT_P_TRANS_UNRESOLVED


@pytest.mark.skipif(not TRUTH.exists(), reason="truth not built")
def test_the_truth_file_warns_against_the_comparison_it_invites():
    """The all-pairs p_trans in the truth file is a different population from
    Section 3.3's and must not be quoted against it."""
    t = json.loads(TRUTH.read_text())
    assert "p_trans_is_not_comparable_to_section_3_3" in t
    assert t["p_trans"] > 0.3

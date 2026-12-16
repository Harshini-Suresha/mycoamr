"""Derived-state comparison: presence / hard GT / posterior / P(no WT)."""

import pytest

from mycoamr.benchmark.comparative import (
    pair_predictions,
    score_pairs,
    score_single_sites,
    simulate_het_pair_counts,
    single_site_predictions,
)
from mycoamr.zygosity.phase import Phase


def test_confident_het_is_buffered_by_every_state_but_presence() -> None:
    preds = single_site_predictions(40, 42)
    assert preds["presence_only"] is True
    assert preds["hard_threshold"] is False
    assert preds["posterior_map"] is False
    assert preds["p_no_wild_type_copy"] is False


def test_confident_hom_alt_is_unbuffered_by_all() -> None:
    preds = single_site_predictions(1, 89)
    assert all(preds.values())


def test_hom_ref_rows_are_excluded_and_counted() -> None:
    scored = score_single_sites([(0, 50, 0), (1, 40, 42), (2, 2, 88)])
    assert scored["n_hom_ref_excluded"] == 1
    presence = scored["presence_only"]
    assert presence["tp"] == 1 and presence["fp"] == 1
    assert presence["tn"] == 0 and presence["fn"] == 0
    assert scored["p_no_wild_type_copy"]["accuracy"] == 1.0


def test_ambiguous_band_site_is_unknown_to_threshold_caller() -> None:
    # AF 0.8 sits in the thresholds' ambiguous band (UNKNOWN), so the hard
    # call cannot assert unbuffered. Presence asserts anyway — the two
    # failure modes the posterior is measured against.
    preds = single_site_predictions(4, 16)
    assert preds["hard_threshold"] is False
    assert preds["presence_only"] is True


def test_cis_pair_keeps_wild_type_copy_trans_loses_it() -> None:
    focal, partner = (40, 42), (38, 44)
    assert pair_predictions(focal, partner, Phase.CIS)["p_no_wild_type_copy"] is False
    assert pair_predictions(focal, partner, Phase.TRANS)["p_no_wild_type_copy"] is True
    # Hard GT reads both sites het either way: it cannot see phase at all.
    assert pair_predictions(focal, partner, Phase.TRANS)["hard_threshold"] is False


def test_pair_scoring_on_simulated_hets() -> None:
    rows = simulate_het_pair_counts(60, 200, seed=7)
    cis = score_pairs(rows, [False] * 200, Phase.CIS)
    assert cis["presence_only"]["fp"] == 200
    assert cis["p_no_wild_type_copy"]["tn"] == 200
    trans = score_pairs(rows, [True] * 200, Phase.TRANS)
    assert trans["hard_threshold"]["fn"] == 200
    assert trans["p_no_wild_type_copy"]["accuracy"] is not None
    assert trans["p_no_wild_type_copy"]["accuracy"] > 0.9


def test_unresolved_phase_uses_prior_not_a_guess() -> None:
    rows = simulate_het_pair_counts(60, 100, seed=11)
    # Truth mixed 50/50 cis/trans at unknown phase: no classifier using
    # only these counts can beat the prior, and none may crash or claim
    # certainty. Every score stays a valid confusion.
    scored = score_pairs(rows, [i % 2 == 0 for i in range(100)], Phase.UNRESOLVED)
    for name, metrics in scored.items():
        assert metrics["n"] == 100, name


def test_invalid_inputs_raise() -> None:
    with pytest.raises(ValueError):
        simulate_het_pair_counts(0, 10)
    with pytest.raises(ValueError):
        score_pairs([(1, 1, 1, 1)], [True, False], Phase.CIS)

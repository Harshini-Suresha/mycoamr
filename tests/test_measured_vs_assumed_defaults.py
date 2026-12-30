"""The library must not present a refuted assumption as a recommendation.

Sections 3.3, v1.41 and v1.42 measure the large-separation trans asymptote far
below the conventional 0.5, and ``examples/loh_tract_length.py`` fits the mean
LOH tract an order of magnitude below the assumed megabase. Both conventional
values stay in the code, because the published comparisons are defined against
them -- ``loh_tract_length.py`` records ``DEFAULT_MEAN_TRACT`` as
``assumed_mean_tract``, so changing it would silently rewrite the comparison.
What must not happen is a reader taking ``DEFAULT_*`` for the value the authors
recommend. These tests pin that the measured values ship alongside, that the
docstrings say which is which, and that no species gets a shipped number before
its registration is settled.
"""

import inspect

from mycoamr.zygosity import buffering, hmm


def test_the_assumed_values_are_unchanged():
    # Deliberately not "corrected": the paper's own baselines are these.
    assert buffering.DEFAULT_P_TRANS_UNRESOLVED == 0.5
    assert hmm.DEFAULT_MEAN_TRACT == 1_000_000


def test_the_measured_values_ship_alongside_them():
    assert hmm.MEASURED_MEAN_TRACT == 100_000
    assert buffering.MEASURED_P_TRANS_UNRESOLVED["Candida albicans"] == 0.097


def test_every_measured_value_is_below_the_assumption_it_replaces():
    assert hmm.MEASURED_MEAN_TRACT < hmm.DEFAULT_MEAN_TRACT
    for value in buffering.MEASURED_P_TRANS_UNRESOLVED.values():
        assert 0.0 < value < buffering.DEFAULT_P_TRANS_UNRESOLVED


def test_c_tropicalis_is_shipped_now_that_v143_has_scored_it():
    # This test previously asserted the opposite, on the stated condition that
    # 0.1908 rested on one study (Fan 2023) and v1.43 had not yet been scored.
    # v1.43 met its primary, secondary and tertiary on four further studies
    # against a window fixed in advance, so the condition the old assertion
    # named has been discharged and the entry ships.
    #
    # The value is neither Fan 2023's 0.1908 nor the replication's 0.2096: it
    # pools all five studies, 705,306 trans of 3,542,857 read-resolved pairs.
    assert buffering.MEASURED_P_TRANS_UNRESOLVED["Candida tropicalis"] == 0.1991


def test_the_tropicalis_value_is_the_five_study_pool_not_either_half():
    """Guards against quietly reverting to a single study's number."""
    v = buffering.MEASURED_P_TRANS_UNRESOLVED["Candida tropicalis"]
    assert v != 0.1908, "that is Fan 2023 alone"
    assert round(v, 3) != 0.210, "that is the four replication studies alone"
    assert 0.198 < v < 0.200


def test_the_resolver_refuses_to_guess():
    # Returning None rather than 0.5 is the point: a caller that wants the
    # published assumption has to name it.
    assert buffering.p_trans_unresolved_for("Candida albicans") == 0.097
    assert buffering.p_trans_unresolved_for("Candida tropicalis") == 0.1991
    # Unmeasured species still get None rather than a guess.
    assert buffering.p_trans_unresolved_for("Saccharomyces cerevisiae") is None
    assert buffering.p_trans_unresolved_for("Pichia kudriavzevii") is None
    assert buffering.p_trans_unresolved_for(None) is None


def test_the_source_marks_which_is_assumed_and_which_measured():
    text = inspect.getsource(buffering) + inspect.getsource(hmm)
    assert "not a recommendation" in text.replace("\n#: ", " ")
    assert "assumed" in text
    assert "mycoamr calibrate" in text


def test_the_unresolved_phase_caveat_points_at_the_fix():
    # The caveat already fired when the prior was load-bearing, but it named
    # neither the value nor the remedy, so a user had no way to know the
    # fallback is one the paper refutes.
    assert "run `mycoamr calibrate` on this" in inspect.getsource(buffering)

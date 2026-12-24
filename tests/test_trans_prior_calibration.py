"""The calibration path a user follows to replace the packaged trans prior.

The packaged ``p_trans_given_het`` was measured on particular genomes and
does not transfer unchanged: laboratory-adjacent isolates sit near 0.042
while a divergent clinical isolate measures 0.272 on the same pipeline. The
library therefore has to let a user measure their own, and these tests
cover that path -- the arithmetic that turns measured pair counts into a
prior, the refusals when the counts cannot support one, and the warnings
when they can only support a bad one.

The measurement half shells out to samtools and is not exercised here; the
split between :func:`measure_trans_pairs` and
:func:`calibration_from_measurement` exists so everything after the reads
is testable without a BAM.
"""

from __future__ import annotations

import pytest

from mycoamr.zygosity.calibrate import (
    MIN_USABLE_RESOLVED_FRACTION,
    TransPriorCalibration,
    calibration_from_measurement,
)


def _records(
    *,
    cis: int = 900,
    trans: int = 100,
    ambiguous: int = 0,
    insufficient: int = 0,
    steps: int = 1,
    distance_bp: float = 120.0,
) -> list[dict[str, object]]:
    return [
        {
            "distance_bp": distance_bp,
            "steps": steps,
            "cis": cis,
            "trans": trans,
            "ambiguous": ambiguous,
            "insufficient": insufficient,
        }
    ]


def _measurement(records, subset: str = "genomewide") -> dict[str, object]:
    other = "same_gene_coding" if subset == "genomewide" else "genomewide"
    return {subset: records, other: [], "n_het_sites": 5000}


def test_prior_is_the_observed_trans_share_at_one_step() -> None:
    """The headline figure is an observed ratio, not a model prediction.

    That is what makes it comparable across isolates and pipelines, and
    what lets a user check their own number against the published table.
    """
    result = calibration_from_measurement(_measurement(_records(cis=900, trans=100)))
    assert isinstance(result, TransPriorCalibration)
    assert result.p_trans_adjacent == pytest.approx(0.1)
    assert result.resolved_fraction == pytest.approx(1.0)


def test_only_adjacent_pairs_set_the_prior() -> None:
    """Pairs further apart inform the fit but not the headline ratio.

    A distant pair carries more switch opportunities, so folding it into
    the adjacent ratio would inflate the prior for reasons that have
    nothing to do with the genome's haplotype structure.
    """
    records = _records(cis=900, trans=100, steps=1) + _records(
        cis=100, trans=900, steps=8, distance_bp=4000.0
    )
    result = calibration_from_measurement(_measurement(records))
    assert result.p_trans_adjacent == pytest.approx(0.1)


def test_unresolved_pairs_lower_the_resolved_fraction() -> None:
    """Ambiguous and insufficient pairs are counted, never dropped."""
    result = calibration_from_measurement(
        _measurement(_records(cis=450, trans=50, ambiguous=300, insufficient=200))
    )
    assert result.p_trans_adjacent == pytest.approx(0.1)
    assert result.resolved_fraction == pytest.approx(0.5)


def test_a_badly_resolved_measurement_is_flagged_not_returned_clean() -> None:
    """A prior from a BAM that cannot phase itself must not look sound.

    The ratio is still arithmetically computable, so the failure mode is a
    confident-looking number derived from whichever minority of pairs
    happened to resolve. Calibrating from it would swap one unsuitable
    prior for another, so the result has to say so.
    """
    result = calibration_from_measurement(
        _measurement(_records(cis=90, trans=10, ambiguous=800, insufficient=100))
    )
    assert result.resolved_fraction < MIN_USABLE_RESOLVED_FRACTION
    assert result.warnings
    assert any("phasing" in w for w in result.warnings)


def test_a_well_resolved_measurement_carries_no_warning() -> None:
    result = calibration_from_measurement(
        _measurement(_records(cis=9000, trans=1000, ambiguous=200, insufficient=100))
    )
    assert result.resolved_fraction > 0.9
    assert result.warnings == ()


def test_few_pairs_are_flagged_as_noisy() -> None:
    result = calibration_from_measurement(_measurement(_records(cis=18, trans=2)))
    assert any("noisy" in w for w in result.warnings)


def test_a_prior_above_the_divergent_reference_questions_the_reference() -> None:
    """Past the divergent isolate's value, suspect the wrong reference.

    Nothing in the model forbids it, but a value that high more often
    means the reads were mapped to a genome they do not belong to than
    that the isolate out-diverges the most divergent one measured.
    """
    result = calibration_from_measurement(_measurement(_records(cis=100, trans=900)))
    assert any("reference" in w for w in result.warnings)


def test_an_empty_subset_refuses_with_the_subset_to_try_instead() -> None:
    """same_gene_coding is routinely empty, so the refusal has to be useful.

    It held no pairs at all in the validated long-read runs, which is why
    it is not the default; a user who selects it anyway should be told
    what to do rather than shown a zero.
    """
    measurement = _measurement(_records(), subset="genomewide")
    with pytest.raises(ValueError, match="same_gene_coding"):
        calibration_from_measurement(measurement, subset="same_gene_coding")


def test_no_resolved_adjacent_pair_refuses_rather_than_returning_zero() -> None:
    """All-ambiguous counts mean no measurement, not a prior of zero.

    Returning 0.0 here would read as "the wild-type copy is never in
    trans", the most reassuring answer available, from data that says
    nothing at all.
    """
    records = _records(cis=0, trans=0, ambiguous=500, insufficient=500)
    with pytest.raises(ValueError, match="no adjacent heterozygous pairs"):
        calibration_from_measurement(_measurement(records))


def test_an_unknown_subset_is_rejected() -> None:
    with pytest.raises(ValueError, match="subset must be"):
        calibration_from_measurement(_measurement(_records()), subset="everything")


def test_the_result_builds_a_partner_carrying_the_measured_prior() -> None:
    """The round trip the CLI prints has to work as printed."""
    result = calibration_from_measurement(_measurement(_records(cis=900, trans=100)))
    partner = result.partner(het_probability=0.98)
    assert partner.het_probability == pytest.approx(0.98)
    assert partner.p_trans_given_het == pytest.approx(result.p_trans_adjacent)


def test_partner_keywords_pass_through() -> None:
    result = calibration_from_measurement(_measurement(_records()))
    partner = result.partner(het_probability=0.9, distance_bp=250.0)
    assert partner.distance_bp == pytest.approx(250.0)


def test_an_explicit_prior_overrides_the_measured_one() -> None:
    result = calibration_from_measurement(_measurement(_records()))
    partner = result.partner(het_probability=0.9, p_trans_given_het=0.5)
    assert partner.p_trans_given_het == pytest.approx(0.5)


def test_the_whole_user_path_is_importable_from_the_top_level() -> None:
    """A reader of the paper should not have to find submodules.

    Every name needed to go from counts to P(no wild-type copy) is
    exported from ``mycoamr`` itself.
    """
    import mycoamr

    for name in (
        "calibrate_trans_prior",
        "TransPriorCalibration",
        "BufferingPartner",
        "posterior_from_counts",
        "p_no_wild_type_copy",
    ):
        assert hasattr(mycoamr, name), name
        assert name in mycoamr.__all__, name


def test_pairs_resolved_only_beyond_one_step_still_refuse() -> None:
    """The fit succeeds here, so the refusal cannot be left to the fit.

    Distant pairs give the switch models plenty to work with, so fitting
    returns normally while the adjacent ratio has no denominator at all.
    Ordering the adjacent check after the fit would reach a division by
    zero on input the fit called fine.
    """
    records = _records(cis=400, trans=600, steps=4, distance_bp=2000.0)
    with pytest.raises(ValueError, match="no adjacent heterozygous pairs"):
        calibration_from_measurement(_measurement(records))

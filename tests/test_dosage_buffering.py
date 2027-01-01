"""P(no wild-type copy) from a dosage posterior — copy number other than two.

The library could already compute a dosage posterior over arbitrary copy
number, and could already compute P(no wild-type copy) from a three-state one,
but the two could not be joined: ``p_no_wild_type_copy`` called
``posterior.as_tuple()``, which ``DosagePosterior`` has no reason to have. On an
amplified locus that gap is not cosmetic. For an isolate with *ERG11* at about
eight copies and 52 reference against 766 alternate reads, the three-state path
reports P(no wild-type copy) = 1.0 -- it has to read all 52 reference reads as
error -- where the dosage path reports about 0.09, because seven of eight copies
carry the variant and one does not.

The load-bearing tests here are the two that constrain the generalisation
rather than exercise it: at ``copy_numbers=(2,)`` the dosage path must agree
with the three-state path to floating-point equality, including with partners
and at zero depth; and a partner variant must clear only the mass with exactly
one wild-type copy left, since a partner occupies one copy and cannot clear the
three wild-type copies of a ``1/4`` state. An implementation that pools every
intermediate dosage into ``het`` passes the first and fails the second.
"""

import pytest

from mycoamr import (
    p_no_wild_type_copy,
    posterior_from_counts,
    posterior_from_counts_extended,
)
from mycoamr.zygosity.buffering import (
    HIGH_COPY_CAVEAT_THRESHOLD,
    BufferingPartner,
    _dosage_components,
)

TRANS_PARTNER = BufferingPartner(het_probability=0.98, p_trans_given_het=1.0)

# ref, alt: the extremes, the ambiguous middle, zero depth, and the two real
# mBio isolates that motivated this path
COUNTS = [
    (0, 0), (100, 0), (0, 100), (5, 5), (1, 99), (99, 1), (23, 15),
    (300, 100), (57, 296), (52, 766), (56, 34),
]


def _diploid_dosage(ref: int, alt: int):
    """The dosage posterior restricted to two copies, with matching priors."""
    return posterior_from_counts_extended(
        ref, alt, copy_numbers=(2,), include_subclonal=False, priors=(0.6, 0.3, 0.1)
    )


@pytest.mark.parametrize(("ref", "alt"), COUNTS)
@pytest.mark.parametrize("partners", [(), (TRANS_PARTNER,)])
def test_two_copies_reproduces_the_three_state_path_exactly(ref, alt, partners):
    """A dosage posterior over two copies is the three-state model, not a rewrite.

    Equality to 1e-12 rather than approximate: the extended posterior documents
    that these settings reproduce ``posterior_from_counts`` exactly, so anything
    looser here would hide a drift between the two paths.
    """
    three_state = p_no_wild_type_copy(posterior_from_counts(ref, alt), partners=partners)
    dosage = p_no_wild_type_copy(_diploid_dosage(ref, alt), partners=partners)
    assert three_state.probability is not None
    assert dosage.probability is not None
    assert dosage.probability == pytest.approx(three_state.probability, abs=1e-12)


def test_amplified_locus_disagrees_with_the_diploid_reading():
    """The case the gap was costing: eight copies, one of them wild type."""
    counts = (52, 766)
    diploid = p_no_wild_type_copy(posterior_from_counts(*counts))
    dosage = p_no_wild_type_copy(
        posterior_from_counts_extended(*counts, copy_numbers=(8,), include_subclonal=False)
    )
    assert diploid.probability == pytest.approx(1.0, abs=1e-3)
    assert dosage.probability == pytest.approx(0.0852, abs=5e-3)
    # the modal state keeps one wild-type copy, which is why they differ
    assert dosage.dosage is not None
    assert dosage.dosage.most_likely_label == "7/8"
    # and the dosage posterior is carried, while the three-state slot stays empty
    assert dosage.genotype is None


def test_partner_clears_one_wild_type_copy_and_not_three():
    """A partner occupies one copy, so it cannot clear a ``1/4`` state.

    This is the test that fails if every intermediate dosage is pooled into the
    diploid ``het`` term, which would let a single partner take a state with
    three surviving wild-type copies all the way to "no wild-type copy".
    """
    one_left = posterior_from_counts_extended(
        57, 296, copy_numbers=(4,), include_subclonal=False
    )  # modal 3/4
    three_left = posterior_from_counts_extended(
        300, 100, copy_numbers=(4,), include_subclonal=False
    )  # modal 1/4
    assert one_left.most_likely_label == "3/4"
    assert three_left.most_likely_label == "1/4"

    bare_one = p_no_wild_type_copy(one_left)
    with_one = p_no_wild_type_copy(one_left, partners=(TRANS_PARTNER,))
    bare_three = p_no_wild_type_copy(three_left)
    with_three = p_no_wild_type_copy(three_left, partners=(TRANS_PARTNER,))

    assert bare_one.probability is not None and with_one.probability is not None
    assert with_one.probability > bare_one.probability + 0.5
    assert bare_three.probability is not None and with_three.probability is not None
    # Not exact equality: a posterior centred on 1/4 still puts a little mass on
    # 3/4, and the partner correctly clears that sliver. What must not happen is
    # the partner clearing the 1/4 mass itself -- pooling every intermediate
    # dosage into ``het`` would send this to about 0.98 instead of about 3e-5.
    assert with_three.probability < 1e-3
    assert any("more than one wild-type copy" in c for c in with_three.caveats)


def test_components_split_by_surviving_wild_type_copies():
    """The splitter counts surviving copies, not just "is it intermediate"."""
    posterior = posterior_from_counts_extended(
        57, 296, copy_numbers=(4,), include_subclonal=False
    )
    no_wt, single_wt, multi_wt, off_model, max_copies = _dosage_components(posterior)
    assert max_copies == 4
    assert off_model == pytest.approx(0.0, abs=1e-12)
    assert single_wt > 0.9  # 3/4 dominates
    assert no_wt + single_wt + multi_wt == pytest.approx(1.0, abs=1e-9)


def test_subclonal_mass_is_reported_and_excluded():
    """Subclonal states describe a population mix, not a copy count."""
    posterior = posterior_from_counts_extended(
        57, 296, copy_numbers=(4,), include_subclonal=True
    )
    _, _, _, off_model, _ = _dosage_components(posterior)
    assert off_model > 0.01
    estimate = p_no_wild_type_copy(posterior)
    assert any("subclonal states" in c for c in estimate.caveats)
    # the estimate is a probability over the dosage states only, so excluding
    # that mass must leave it below one rather than renormalising silently
    assert estimate.probability is not None
    assert 0.0 <= estimate.probability <= 1.0


def test_loh_is_not_applied_above_two_copies():
    """The LOH prior describes haplotype replacement, not tandem amplification."""
    posterior = posterior_from_counts_extended(
        57, 296, copy_numbers=(4,), include_subclonal=False
    )
    without = p_no_wild_type_copy(posterior)
    with_loh = p_no_wild_type_copy(posterior, 0.3)
    assert without.probability is not None and with_loh.probability is not None
    assert with_loh.probability == pytest.approx(without.probability, abs=1e-12)
    assert with_loh.p_loh == 0.3  # recorded, not silently dropped
    assert any("LOH not applied" in c for c in with_loh.caveats)


def test_haploid_still_refuses_with_a_dosage_posterior():
    """One copy has nothing to buffer with, whichever posterior is passed."""
    posterior = posterior_from_counts_extended(
        10, 90, copy_numbers=(1,), include_subclonal=False
    )
    estimate = p_no_wild_type_copy(posterior, ploidy=1)
    assert estimate.probability is None
    assert any("haploid genome has no second copy" in c for c in estimate.caveats)


def test_mixed_copy_numbers_stay_a_probability():
    """A posterior spanning several copy numbers still sums to a probability."""
    posterior = posterior_from_counts_extended(
        57, 296, copy_numbers=(2, 3, 4, 5), include_subclonal=False
    )
    no_wt, single_wt, multi_wt, off_model, max_copies = _dosage_components(posterior)
    assert max_copies == 5
    assert no_wt + single_wt + multi_wt + off_model == pytest.approx(1.0, abs=1e-9)
    estimate = p_no_wild_type_copy(posterior)
    assert estimate.probability is not None
    assert 0.0 <= estimate.probability <= 1.0


def test_high_copy_number_estimate_says_it_is_outside_its_validated_regime():
    """The supplement's high-copy weakness reaches the estimate itself.

    `learned_baseline_comparison.json` scores the analytic posterior at
    0.837 for copy numbers 10 and 12 against 0.955 in the regime it was
    registered against, and `supplied_copy_number_calibration.md` tops out
    at 0.564 at eight overdispersed copies. A user holding a single
    `BufferingEstimate` cannot be expected to know either, so the estimate
    carries it. A caveat in a supplement the caller never reads is not a
    caveat.
    """
    amplified = p_no_wild_type_copy(
        posterior_from_counts_extended(
            52, 766, copy_numbers=(HIGH_COPY_CAVEAT_THRESHOLD,),
            include_subclonal=False,
        )
    )
    assert any("outside the regime it was validated in" in c
               for c in amplified.caveats), amplified.caveats

    # A diploid locus is inside the validated regime and must stay quiet,
    # or the warning is noise and gets ignored where it matters.
    diploid = p_no_wild_type_copy(posterior_from_counts(52, 766))
    assert not any("validated in" in c for c in diploid.caveats), diploid.caveats


def test_the_high_copy_threshold_is_the_measured_one():
    """Pinned so the threshold cannot drift away from its evidence."""
    assert HIGH_COPY_CAVEAT_THRESHOLD == 8

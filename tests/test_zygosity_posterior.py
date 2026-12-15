"""Tests for the beta-binomial zygosity posterior.

The canonical cases are the ones this feature was specified with:
balanced counts are a heterozygote, one-sided counts are homozygous.
The rest pin down the numerical behaviour the first implementation
got wrong by construction — exponentiating log-likelihoods underflows
to 0/0 at high depth — and the edges where no posterior is warranted.
"""

import pytest

from mycoamr.model import Zygosity
from mycoamr.variants import AFSource, Variant
from mycoamr.zygosity import (
    DosagePosterior,
    DosageState,
    ZygosityPosterior,
    dosage_posterior_for_variant,
    dosage_states,
    posterior_for_variant,
    posterior_from_allele_fraction,
    posterior_from_allele_fraction_extended,
    posterior_from_counts,
    posterior_from_counts_extended,
    posterior_from_multiallelic_counts,
    posterior_from_states,
    validate_posterior_parameters,
)


class TestCanonicalCases:
    def test_balanced_counts_are_heterozygous(self):
        posterior = posterior_from_counts(50, 50)
        assert posterior.het == pytest.approx(1.0, abs=1e-3)
        assert posterior.most_likely is Zygosity.HETEROZYGOUS

    def test_all_reference_counts_are_hom_ref(self):
        posterior = posterior_from_counts(100, 0)
        assert posterior.hom_ref == pytest.approx(1.0, abs=1e-3)
        assert posterior.most_likely is Zygosity.HOMOZYGOUS_REF

    def test_all_alt_counts_are_hom_alt(self):
        posterior = posterior_from_counts(0, 100)
        assert posterior.hom_alt == pytest.approx(1.0, abs=1e-3)
        assert posterior.most_likely is Zygosity.HOMOZYGOUS_ALT


class TestNumericalStability:
    @pytest.mark.parametrize(
        ("ref_depth", "alt_depth"),
        [(500, 500), (5000, 5000), (10_000, 0), (0, 10_000), (1234, 876)],
    )
    def test_high_depth_sums_to_one(self, ref_depth, alt_depth):
        posterior = posterior_from_counts(ref_depth, alt_depth)
        assert posterior.as_tuple() == pytest.approx(
            (posterior.hom_ref, posterior.het, posterior.hom_alt)
        )
        assert sum(posterior.as_tuple()) == pytest.approx(1.0)
        assert all(0.0 <= p <= 1.0 for p in posterior.as_tuple())

    def test_high_depth_balanced_is_heterozygous(self):
        # exp(loglik) underflows to 0 for every genotype here; the
        # log-sum-exp normalisation must not.
        posterior = posterior_from_counts(500, 500)
        assert posterior.het > 0.99

    def test_symmetry_under_symmetric_priors(self):
        priors = (0.25, 0.5, 0.25)
        forward = posterior_from_counts(80, 20, priors=priors)
        mirrored = posterior_from_counts(20, 80, priors=priors)
        assert forward.hom_ref == pytest.approx(mirrored.hom_alt)
        assert forward.het == pytest.approx(mirrored.het)
        assert forward.hom_alt == pytest.approx(mirrored.hom_ref)


class TestUncertainty:
    def test_zero_depth_returns_the_prior_unchanged(self):
        posterior = posterior_from_counts(0, 0)
        assert posterior.as_tuple() == pytest.approx((0.6, 0.3, 0.1))

    def test_priors_are_normalised(self):
        posterior = posterior_from_counts(0, 0, priors=(2.0, 1.0, 1.0))
        assert posterior.as_tuple() == pytest.approx((0.5, 0.25, 0.25))

    def test_one_reference_read_is_evidence_not_certainty(self):
        posterior = posterior_from_counts(1, 0)
        assert 0.6 < posterior.hom_ref < 0.9

    def test_shallow_balanced_counts_are_less_certain_than_deep(self):
        shallow = posterior_from_counts(5, 5)
        deep = posterior_from_counts(50, 50)
        assert shallow.het < deep.het

    def test_lower_concentration_softens_a_biased_heterozygote(self):
        overdispersed = posterior_from_counts(70, 30, concentration=5.0)
        binomial_like = posterior_from_counts(70, 30, concentration=1000.0)
        assert overdispersed.het < binomial_like.het

    def test_biased_but_het_like_counts_stay_heterozygous(self):
        posterior = posterior_from_counts(70, 30)
        assert posterior.het > 0.9


class TestValidation:
    @pytest.mark.parametrize(
        ("ref_depth", "alt_depth"), [(-1, 5), (5, -1), (1.5, 5), (True, 5)]
    )
    def test_bad_counts_are_refused(self, ref_depth, alt_depth):
        with pytest.raises(ValueError, match="depth"):
            posterior_from_counts(ref_depth, alt_depth)

    @pytest.mark.parametrize("error_rate", [0.0, 0.5, -0.01, 1.0])
    def test_bad_error_rate_is_refused(self, error_rate):
        with pytest.raises(ValueError, match="error_rate"):
            posterior_from_counts(50, 50, error_rate=error_rate)

    @pytest.mark.parametrize("concentration", [0.0, -1.0, float("inf")])
    def test_bad_concentration_is_refused(self, concentration):
        with pytest.raises(ValueError, match="concentration"):
            posterior_from_counts(50, 50, concentration=concentration)

    @pytest.mark.parametrize(
        "priors", [(0.5, 0.5), (0.0, 0.0, 0.0), (0.6, -0.1, 0.5)]
    )
    def test_bad_priors_are_refused(self, priors):
        with pytest.raises(ValueError):
            posterior_from_counts(50, 50, priors=priors)

    def test_posterior_components_must_sum_to_one(self):
        with pytest.raises(ValueError, match="sum to 1"):
            ZygosityPosterior(0.5, 0.5, 0.5)

    def test_allele_fraction_out_of_range_is_refused(self):
        with pytest.raises(ValueError, match="allele_fraction"):
            posterior_from_allele_fraction(1.2, 100)


class TestConvenienceForms:
    def test_allele_fraction_form_matches_counts(self):
        from_fraction = posterior_from_allele_fraction(0.5, 100)
        from_counts = posterior_from_counts(50, 50)
        assert from_fraction.as_tuple() == pytest.approx(from_counts.as_tuple())

    def test_as_dict_shape(self):
        posterior = posterior_from_counts(50, 50)
        assert posterior.as_dict().keys() == {"AA", "Aa", "aa"}
        assert sum(posterior.as_dict().values()) == pytest.approx(1.0)

    def test_variant_with_measured_fraction_and_depth(self):
        variant = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="0/1",
            allele_fraction=0.5, af_source=AFSource.FORMAT_AD, depth=100,
        )
        posterior = posterior_for_variant(variant)
        assert posterior is not None
        assert posterior.het > 0.99

    def test_genotype_only_variant_gets_no_posterior(self):
        # A fraction of 0.5 inferred from GT is the caller's conclusion,
        # not a measurement; dressing it up as a posterior would be a guess.
        variant = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="0/1",
            allele_fraction=None, af_source=AFSource.GENOTYPE_ONLY, depth=100,
        )
        assert posterior_for_variant(variant) is None

    def test_variant_without_depth_gets_no_posterior(self):
        variant = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="0/1",
            allele_fraction=0.5, af_source=AFSource.FORMAT_AD, depth=None,
        )
        assert posterior_for_variant(variant) is None


class TestRetainedCounts:
    """Actual AD counts on the variant win over AF x depth reconstruction."""

    def test_counts_preferred_when_they_disagree_with_fraction(self):
        variant = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="0/1",
            allele_fraction=0.5, af_source=AFSource.FORMAT_AF, depth=100,
            ref_depth=90, alt_depth=10, counts_source=AFSource.FORMAT_AD,
        )
        posterior = posterior_for_variant(variant)
        assert posterior is not None
        assert posterior.as_tuple() == pytest.approx(
            posterior_from_counts(90, 10).as_tuple()
        )
        # And emphatically not the 50/50 the fraction x depth implies.
        assert posterior.het < 0.1

    def test_counts_work_without_depth_or_measured_fraction(self):
        variant = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="0/1",
            allele_fraction=None, af_source=AFSource.GENOTYPE_ONLY, depth=None,
            ref_depth=50, alt_depth=50, counts_source=AFSource.FORMAT_AD,
        )
        posterior = posterior_for_variant(variant)
        assert posterior is not None
        assert posterior.het > 0.99

    def test_zero_counts_get_no_posterior_not_the_prior(self):
        variant = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="0/1",
            allele_fraction=None, af_source=AFSource.FORMAT_AD, depth=0,
            ref_depth=0, alt_depth=0, counts_source=AFSource.FORMAT_AD,
        )
        assert posterior_for_variant(variant) is None

    def test_validate_posterior_parameters(self):
        assert validate_posterior_parameters((2.0, 1.0, 1.0)) == pytest.approx(
            (0.5, 0.25, 0.25)
        )
        with pytest.raises(ValueError, match="error_rate"):
            validate_posterior_parameters(error_rate=0.0)
        with pytest.raises(ValueError, match="concentration"):
            validate_posterior_parameters(concentration=0.0)
        with pytest.raises(ValueError, match="priors"):
            validate_posterior_parameters(priors=(0.5, 0.5))


class TestSubclonalState:
    def test_minor_population_is_not_confidently_hom_ref(self):
        # The three-state model's documented failure: 10% alt reads at
        # depth 1000 are called hom-ref with P ≈ 0.999. The extended
        # model must put the minor-alt state first.
        legacy = posterior_from_counts(900, 100)
        assert legacy.hom_ref > 0.99
        extended = posterior_from_counts_extended(900, 100)
        assert extended.most_likely_label == "subclonal_minor_alt"
        assert extended.prob("subclonal_minor_alt") > extended.prob("hom_ref")
        assert extended.zygosity is Zygosity.UNKNOWN

    def test_minor_ref_mirror(self):
        extended = posterior_from_counts_extended(100, 900)
        assert extended.most_likely_label == "subclonal_minor_ref"

    def test_clean_hom_ref_stays_hom_ref(self):
        extended = posterior_from_counts_extended(990, 10)
        assert extended.most_likely_label == "hom_ref"
        assert extended.prob("subclonal_minor_alt") < 0.1

    def test_subclonal_theta_is_a_parameter(self):
        # A 25% minor fraction is expressible only by moving theta;
        # the 0.10 state should not absorb it as confidently.
        at_default = posterior_from_counts_extended(750, 250)
        at_quarter = posterior_from_counts_extended(
            750, 250, subclonal_theta=0.25, include_subclonal=True,
            copy_numbers=(2,),
        )
        assert at_quarter.prob("subclonal_minor_alt") > at_default.prob("subclonal_minor_alt")

    def test_subclonal_collision_with_dosage_is_refused(self):
        with pytest.raises(ValueError, match="collides"):
            dosage_states((3,), include_subclonal=True, subclonal_theta=1 / 3)

    def test_subclonal_can_be_disabled(self):
        extended = posterior_from_counts_extended(
            900, 100, include_subclonal=False, copy_numbers=(2,)
        )
        assert extended.labels() == ("hom_ref", "1/2", "hom_alt")


class TestDosageStates:
    def test_triploid_third_is_not_confidently_het(self):
        legacy = posterior_from_counts(670, 330)
        assert legacy.het > 0.99
        extended = posterior_from_counts_extended(670, 330)
        assert extended.most_likely_label == "1/3"
        # Honestly split: a biased het explains 1/3 nearly as well
        # under the shared concentration. The point is that the
        # three-state model's 0.999 certainty is gone.
        assert extended.prob("1/3") > 0.5
        assert extended.prob("1/2") > 0.2
        assert extended.zygosity is Zygosity.UNKNOWN

    def test_triploid_two_thirds_mirror(self):
        extended = posterior_from_counts_extended(330, 670)
        assert extended.most_likely_label == "2/3"
        mirror = posterior_from_counts_extended(670, 330)
        assert extended.prob("2/3") == pytest.approx(mirror.prob("1/3"), abs=0.05)

    def test_balanced_counts_still_het_but_diluted(self):
        extended = posterior_from_counts_extended(500, 500)
        assert extended.most_likely_label == "1/2"
        assert extended.zygosity is Zygosity.HETEROZYGOUS
        # Neighbouring dosage states take their honest share.
        assert extended.prob("1/3") > 0.05
        assert extended.prob("1/2") < 0.9

    def test_same_fraction_from_different_copy_numbers_merges(self):
        states = dosage_states((2, 3, 4))
        by_label = {s.label: s for s in states}
        # 2:1 and 4:2 are the same expected fraction; one merged state.
        assert by_label["1/2"].representations == ((2, 1), (4, 2))
        assert by_label["hom_ref"].representations == ((2, 0), (3, 0), (4, 0))
        labels = [s.label for s in states]
        assert len(labels) == len(set(labels))

    def test_diploid_only_reproduces_legacy_with_legacy_priors(self):
        legacy = posterior_from_counts(70, 30)
        extended = posterior_from_counts_extended(
            70, 30, copy_numbers=(2,), include_subclonal=False,
            priors=(0.6, 0.3, 0.1),
        )
        assert extended.probabilities == pytest.approx(legacy.as_tuple())

    def test_zero_depth_returns_extended_priors(self):
        extended = posterior_from_counts_extended(0, 0)
        assert sum(extended.probabilities) == pytest.approx(1.0)
        assert extended.prob("subclonal_minor_alt") == pytest.approx(0.05)

    def test_high_depth_stays_finite(self):
        extended = posterior_from_counts_extended(5000, 5000)
        assert sum(extended.probabilities) == pytest.approx(1.0)
        assert all(0.0 <= p <= 1.0 for p in extended.probabilities)


class TestHaploid:
    def test_no_heterozygous_state_exists(self):
        states = dosage_states((1,), include_subclonal=True)
        assert "1/2" not in {s.label for s in states}
        assert {s.label for s in states} == {
            "hom_ref", "hom_alt", "subclonal_minor_alt", "subclonal_minor_ref",
        }

    def test_intermediate_fraction_is_never_called_het(self):
        extended = posterior_from_counts_extended(50, 50, copy_numbers=(1,))
        assert extended.prob("subclonal_minor_alt") == pytest.approx(
            extended.prob("subclonal_minor_ref")
        )
        assert extended.prob("subclonal_minor_alt") > 0.4
        assert extended.zygosity is Zygosity.UNKNOWN

    def test_clean_haploid_counts(self):
        assert posterior_from_counts_extended(
            100, 0, copy_numbers=(1,)
        ).most_likely_label == "hom_ref"
        assert posterior_from_counts_extended(
            0, 100, copy_numbers=(1,)
        ).most_likely_label == "hom_alt"


class TestMultiallelic:
    def test_alt_alleles_are_not_summed(self):
        # 34/33/33 summed to (34, 66) is a balanced het. Un-summed, the
        # two het-like compositions tie: counts cannot tell which alt
        # sits with the ref copy.
        posterior = posterior_from_multiallelic_counts([34, 33, 33])
        top = posterior.prob("1/0/1") + posterior.prob("1/1/0")
        assert top > 0.8
        assert posterior.prob("1/0/1") == pytest.approx(posterior.prob("1/1/0"))
        assert posterior.prob("2/0/0") < 0.01

    def test_distinguishing_counts_break_the_tie(self):
        # 60 ref / 30 alt1 / 10 alt2 favours 1/1/0 over 1/0/1.
        posterior = posterior_from_multiallelic_counts([60, 30, 10])
        assert posterior.most_likely_label == "1/1/0"

    def test_all_ref_composition(self):
        posterior = posterior_from_multiallelic_counts([90, 5, 5])
        assert posterior.most_likely_label == "2/0/0"

    def test_biallelic_counts_through_multiallelic_path(self):
        posterior = posterior_from_multiallelic_counts([50, 50])
        assert posterior.most_likely_label == "1/2"

    def test_single_allele_is_refused(self):
        with pytest.raises(ValueError, match="at least 2 alleles"):
            posterior_from_multiallelic_counts([100])

    def test_subclonal_is_refused_for_multiallelic_states(self):
        with pytest.raises(ValueError, match="biallelic only"):
            dosage_states((2,), n_alleles=3, include_subclonal=True)


class TestExtendedValidation:
    def test_bad_copy_numbers_are_refused(self):
        for bad in [(), (0,), (2.0,), (True,), (-1,)]:
            with pytest.raises(ValueError, match="copy"):
                posterior_from_counts_extended(50, 50, copy_numbers=bad)

    def test_misaligned_priors_are_refused(self):
        with pytest.raises(ValueError, match="priors"):
            posterior_from_counts_extended(50, 50, priors=(0.5, 0.5))

    def test_negative_counts_are_refused(self):
        with pytest.raises(ValueError, match="counts"):
            posterior_from_multiallelic_counts([10, -1, 5])

    def test_float_counts_are_refused(self):
        with pytest.raises(ValueError, match="counts"):
            posterior_from_states(
                (1.5, 2), dosage_states((2,), include_subclonal=False)
            )

    def test_state_components_must_sum_to_one(self):
        with pytest.raises(ValueError, match="sum to 1"):
            DosagePosterior(
                (DosageState("x", (0.5, 0.4), prior=1.0),), (1.0,)
            )

    def test_unknown_label_is_refused(self):
        posterior = posterior_from_counts_extended(50, 50)
        with pytest.raises(KeyError):
            posterior.prob("tetraploid")

    def test_bad_subclonal_theta_is_refused(self):
        with pytest.raises(ValueError, match="subclonal_theta"):
            posterior_from_counts_extended(50, 50, subclonal_theta=0.6)


class TestExtendedVariantForms:
    def test_variant_with_exact_counts(self):
        variant = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="0/1",
            allele_fraction=0.1, af_source=AFSource.FORMAT_AD, depth=1000,
            ref_depth=900, alt_depth=100,
        )
        posterior = dosage_posterior_for_variant(variant)
        assert posterior is not None
        assert posterior.most_likely_label == "subclonal_minor_alt"

    def test_variant_from_fraction_and_depth(self):
        variant = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="0/1",
            allele_fraction=0.5, af_source=AFSource.FORMAT_AD, depth=500,
        )
        posterior = dosage_posterior_for_variant(variant)
        assert posterior is not None
        assert posterior.most_likely_label == "1/2"

    def test_genotype_only_variant_gets_no_posterior(self):
        variant = Variant(
            chrom="chr1", pos=100, ref="A", alt="T", genotype="0/1",
            allele_fraction=None, af_source=AFSource.GENOTYPE_ONLY, depth=100,
        )
        assert dosage_posterior_for_variant(variant) is None

    def test_fraction_form_matches_counts_form(self):
        from_fraction = posterior_from_allele_fraction_extended(0.33, 1000)
        from_counts = posterior_from_counts_extended(670, 330)
        assert from_fraction.probabilities == pytest.approx(from_counts.probabilities)

    def test_posterior_from_states_engine(self):
        states = dosage_states((2,), include_subclonal=False)
        posterior = posterior_from_states((50, 50), states, priors=(0.6, 0.3, 0.1))
        assert isinstance(posterior, DosagePosterior)
        assert posterior.most_likely_label == "1/2"

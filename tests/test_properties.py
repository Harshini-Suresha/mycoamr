"""Property-based tests for the statistical core (`hypothesis`).

Example-based tests pin the cases somebody already thought of. The
properties here state the invariants the zygosity/LOH mathematics claims
for *every* valid input -- posteriors are distributions, normalisation is
idempotent (the `sum` vs `fsum` drift that the fsum change fixed),
hom-alt mass is monotone in alt count at fixed depth, the HMM cannot see
variant order -- plus the refusal behaviour for invalid inputs, which is
where most uncovered lines used to live.

Each property was checked to fail under a deliberate mutation of the code
it states (see the session notes in the commit that adds this file):
breaking the normaliser trips properties 1/4, reversing a theta trips
2/3, and making the HMM order-sensitive trips its permutation property.
"""

from __future__ import annotations

import math
import random
import tempfile
from pathlib import Path
from types import SimpleNamespace

import pytest
from hypothesis import assume, given
from hypothesis import strategies as st

from mycoamr.variants import AFSource, Variant, read_vcf
from mycoamr.zygosity.buffering import (
    BufferingEstimate,
    BufferingPartner,
    estimate_for_variant,
    joint_genotype_posterior,
    p_no_wild_type_copy,
    p_trans_unresolved_at,
    summarise_buffering,
)
from mycoamr.zygosity.hmm import scan_hmm
from mycoamr.zygosity.posterior import (
    DosageState,
    ZygosityPosterior,
    dosage_posterior_for_variant,
    dosage_states,
    posterior_from_counts,
    posterior_from_counts_extended,
    posterior_from_multiallelic_counts,
    posterior_from_states,
    validate_posterior_parameters,
)

depths = st.integers(min_value=0, max_value=2000)
priors = st.lists(
    st.floats(min_value=0.0, max_value=2.0, allow_nan=False, allow_infinity=False),
    min_size=3,
    max_size=3,
).filter(lambda p: sum(p) > 0)
error_rates = st.floats(min_value=0.001, max_value=0.49, allow_nan=False)
concentrations = st.floats(min_value=0.1, max_value=1000.0, allow_nan=False)


# ---------------------------------------------------------------------------
# Posterior invariants
# ---------------------------------------------------------------------------


@given(depths, depths, priors, error_rates, concentrations)
def test_posterior_is_a_distribution_for_any_valid_input(ref, alt, pri, err, conc):
    post = posterior_from_counts(ref, alt, priors=tuple(pri), error_rate=err, concentration=conc)
    assert post.hom_ref >= 0.0 and post.het >= 0.0 and post.hom_alt >= 0.0
    assert math.fsum(post.as_tuple()) == pytest.approx(1.0, abs=1e-12)


@given(
    st.integers(min_value=1, max_value=500),
    st.integers(min_value=0, max_value=500),
    st.integers(min_value=0, max_value=500),
    error_rates,
    concentrations,
)
def test_hom_alt_mass_is_monotone_in_alt_count_at_fixed_depth(n, k1, k2, err, conc):
    assume(k1 <= k2 <= n)
    p1 = posterior_from_counts(n - k1, k1, error_rate=err, concentration=conc)
    p2 = posterior_from_counts(n - k2, k2, error_rate=err, concentration=conc)
    assert p2.hom_alt >= p1.hom_alt
    assert p2.hom_ref <= p1.hom_ref


@given(priors)
def test_prior_normalisation_is_idempotent(pri):
    # Idempotent to within rounding -- NOT bit-exact for arbitrary vectors.
    # Hypothesis found the counterexample to the stronger claim (e.g.
    # pri=[1.5, 0.952..., 0.125] moves by 1 ulp on the second pass): the
    # divisions round, so fsum(once) can sit 1 ulp from 1 and the second
    # division moves a component by that ulp. fsum's contribution is
    # cross-version determinism of each single normalisation, which is
    # what the golden tests need; exact idempotence holds only when
    # fsum(priors) is already exactly 1.
    once = validate_posterior_parameters(tuple(pri))
    twice = validate_posterior_parameters(once)
    assert twice == pytest.approx(once, rel=1e-15, abs=1e-18)


@given(priors, error_rates, concentrations)
def test_zero_depth_returns_the_normalised_prior(pri, err, conc):
    post = posterior_from_counts(0, 0, priors=tuple(pri), error_rate=err, concentration=conc)
    assert post.as_tuple() == validate_posterior_parameters(tuple(pri))


@given(depths, depths, st.lists(st.sampled_from([1, 2, 3, 4]), min_size=1, max_size=3, unique=True))
def test_extended_posterior_is_a_distribution(ref, alt, copy_numbers):
    post = posterior_from_counts_extended(ref, alt, copy_numbers=tuple(copy_numbers))
    assert all(0.0 <= p <= 1.0 for p in post.probabilities)
    assert math.fsum(post.probabilities) == pytest.approx(1.0, abs=1e-12)


@given(st.lists(st.sampled_from([1, 2, 3, 4]), min_size=1, max_size=3, unique=True))
def test_dosage_states_are_sorted_with_unique_labels(copy_numbers):
    states = dosage_states(tuple(copy_numbers))
    fractions = [s.raw_fractions[1] for s in states]
    assert fractions == sorted(fractions)
    assert len({s.label for s in states}) == len(states)
    assert math.fsum(s.prior for s in states) == pytest.approx(1.0, abs=1e-9)


@given(st.lists(st.integers(min_value=0, max_value=200), min_size=2, max_size=4))
def test_multiallelic_posterior_is_a_distribution(counts):
    assume(sum(counts) > 0)
    post = posterior_from_multiallelic_counts(list(counts))
    assert math.fsum(post.probabilities) == pytest.approx(1.0, abs=1e-12)


# ---------------------------------------------------------------------------
# Buffering invariants
# ---------------------------------------------------------------------------


@given(depths, depths, st.floats(min_value=0.0, max_value=1.0, allow_nan=False))
def test_p_no_wild_type_copy_is_a_probability(ref, alt, p_loh):
    post = posterior_from_counts(ref, alt)
    estimate = p_no_wild_type_copy(post, p_loh)
    assert estimate.probability is not None
    assert 0.0 <= estimate.probability <= 1.0
    assert estimate.buffered_probability == pytest.approx(1.0 - estimate.probability)


@given(depths, depths)
def test_joint_posterior_without_loh_is_the_identity(ref, alt):
    post = posterior_from_counts(ref, alt)
    assert joint_genotype_posterior(post, None) == post


@given(
    st.lists(
        st.one_of(
            st.floats(min_value=0.0, max_value=1.0, allow_nan=False),
            st.none(),
        ),
        max_size=12,
    )
)
def test_buffering_summary_counts_what_it_sums(probabilities):
    summary = summarise_buffering([BufferingEstimate(p) for p in probabilities])
    assessed = [p for p in probabilities if p is not None]
    assert summary.n_variants == len(probabilities)
    assert summary.n_assessed == len(assessed)
    assert summary.assessed_expected == pytest.approx(sum(assessed), abs=1e-12)
    if len(assessed) == len(probabilities):
        assert summary.expected_unbuffered == pytest.approx(sum(assessed), abs=1e-12)
    else:
        assert summary.expected_unbuffered is None


# ---------------------------------------------------------------------------
# HMM invariance: variant order cannot change window posteriors
# ---------------------------------------------------------------------------


def _hmm_variant(chrom: str, pos: int) -> Variant:
    return Variant(
        chrom=chrom,
        pos=pos,
        ref="A",
        alt="T",
        genotype="0/1",
        allele_fraction=0.5,
        af_source=AFSource.FORMAT_AD,
        filter_="PASS",
    )


@given(st.lists(st.integers(min_value=0, max_value=40), min_size=60, max_size=60))
def test_hmm_posteriors_are_invariant_to_variant_order(per_window_counts):
    variants = []
    for index, count in enumerate(per_window_counts):
        for i in range(count):
            variants.append(_hmm_variant("chr1", index * 10_000 + i * 200 + 1))
    lengths = {"chr1": 600_000}
    first = scan_hmm(variants, "Candida albicans", lengths, min_windows=10)
    assume(first.usable)
    shuffled = list(variants)
    random.Random(20261220).shuffle(shuffled)
    second = scan_hmm(shuffled, "Candida albicans", lengths, min_windows=10)
    assert second.window_posteriors == first.window_posteriors
    assert 0.0 <= first.expected_false_bp <= first.called_bp


# ---------------------------------------------------------------------------
# VCF round-trip: generated counts survive a write/read cycle
# ---------------------------------------------------------------------------


@given(st.integers(min_value=1, max_value=900_000), depths, st.integers(min_value=1, max_value=500))
def test_vcf_counts_round_trip(pos, ref_depth, alt_depth):
    total = ref_depth + alt_depth
    assume(total > 0)
    text = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=1000000>\n"
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
        f"chr1\t{pos}\t.\tA\tT\t.\tPASS\t.\tGT:AD:DP\t0/1:{ref_depth},{alt_depth}:{total}\n"
    )
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "x.vcf"
        path.write_text(text, encoding="utf-8")
        variants, _ = read_vcf(path)
    assert len(variants) == 1
    variant = variants[0]
    assert (variant.ref_depth, variant.alt_depth) == (ref_depth, alt_depth)
    assert variant.allele_fraction == pytest.approx(alt_depth / total)


# ---------------------------------------------------------------------------
# Refusals: invalid inputs are rejected, never silently normalised away
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "kwargs",
    [
        {"ref_depth": -1},
        {"alt_depth": -1},
        {"error_rate": 0.0},
        {"error_rate": 0.5},
        {"concentration": 0.0},
        {"concentration": -1.0},
        {"concentration": math.inf},
        {"priors": (0.5, 0.5)},
        {"priors": (-0.1, 0.6, 0.5)},
        {"priors": (0.0, 0.0, 0.0)},
        {"priors": (math.nan, 0.5, 0.5)},
    ],
)
def test_posterior_from_counts_refuses_invalid_parameters(kwargs):
    call = {"ref_depth": 10, "alt_depth": 10}
    call.update(kwargs)
    with pytest.raises(ValueError):
        posterior_from_counts(**call)


def test_thresholds_refusals():
    from mycoamr.zygosity.thresholds import ZygosityThresholds, get_preset

    with pytest.raises(ValueError, match="hom_ref_max"):
        ZygosityThresholds(het_min=0.2, het_max=0.8, hom_alt_min=0.9, source="t", hom_ref_max=0.3)
    with pytest.raises(KeyError, match="unknown preset"):
        get_preset("no-such-preset")


def test_posterior_type_refuses_non_distributions():
    with pytest.raises(ValueError):
        ZygosityPosterior(0.5, 0.5, 0.5)
    with pytest.raises(ValueError):
        ZygosityPosterior(1.5, -0.5, 0.0)
    with pytest.raises(ValueError):
        ZygosityPosterior(-0.1, 0.6, 0.5)


def test_dosage_state_and_posterior_refusals():
    with pytest.raises(ValueError):
        DosageState("", (0.5, 0.5), 1.0)
    with pytest.raises(ValueError):
        DosageState("x", (0.5,), 1.0)
    with pytest.raises(ValueError):
        DosageState("x", (0.5, 0.6), 1.0)
    with pytest.raises(ValueError):
        DosageState("x", (0.5, 0.5), -1.0)
    with pytest.raises(ValueError):
        DosageState("x", (0.5, 0.5), 1.0, representations=((1, 2, 3),))
    states = dosage_states((2,))
    with pytest.raises(ValueError, match="at least one state"):
        posterior_from_states((5, 5), ())
    with pytest.raises(ValueError, match="align"):
        posterior_from_states((5, 5), states, priors=(0.5, 0.5))
    with pytest.raises(KeyError):
        posterior_from_states((5, 5), states).probability("nope")


def test_dosage_builder_refusals():
    with pytest.raises(ValueError):
        dosage_states(())
    with pytest.raises(ValueError):
        dosage_states((2,), n_alleles=1)
    with pytest.raises(ValueError):
        dosage_states((2,), n_alleles=3, include_subclonal=True)
    with pytest.raises(ValueError):
        dosage_states((2, 3), include_subclonal=True, subclonal_theta=1 / 3)
    with pytest.raises(ValueError):
        dosage_states((2,), include_subclonal=True, subclonal_prior=0.6)


def test_buffering_refusals_and_missingness():
    post = posterior_from_counts(10, 10)
    assert p_no_wild_type_copy(post, 0.5, ploidy=1).probability is None
    assert p_no_wild_type_copy(None, 0.5).probability is None
    with pytest.raises(ValueError):
        joint_genotype_posterior(post, 1.5)
    with pytest.raises(ValueError):
        joint_genotype_posterior(post, 0.5, loh_residual_het=1.0)
    with pytest.raises(ValueError):
        # `post` carries hom-ref mass, so re-weighting under a prior that
        # assigns AA zero probability is a contradiction, not a refresh.
        joint_genotype_posterior(post, 0.5, priors=(0.0, 0.5, 0.5))
    with pytest.raises(ValueError):
        p_trans_unresolved_at(steps=2, q=0.75)


def test_more_refusal_branches_in_posterior_module():
    with pytest.raises(ValueError, match="sequence of 3"):
        validate_posterior_parameters(priors=5)  # type: ignore[arg-type]
    from mycoamr.zygosity.posterior import posterior_for_variant

    # Measured fraction needs a measured source; GENOTYPE_ONLY is a guess.
    assert (
        posterior_for_variant(
            SimpleNamespace(
                ref_depth=None,
                alt_depth=None,
                allele_fraction=0.5,
                depth=20,
                af_source=AFSource.GENOTYPE_ONLY,
            )
        )
        is None
    )
    states = dosage_states((2,))
    with pytest.raises(ValueError, match="one depth per allele"):
        posterior_from_states((5,), states)
    with pytest.raises(ValueError, match="must be ints"):
        posterior_from_states((5.5, 5), states)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="finite and non-negative"):
        posterior_from_states((5, 5), states, priors=(0.5, -0.1, 0.6))
    with pytest.raises(ValueError, match="positive"):
        posterior_from_states((5, 5), states, priors=(0.0, 0.0, 0.0))
    from mycoamr.zygosity.posterior import posterior_from_allele_fraction_extended

    with pytest.raises(ValueError, match="allele_fraction"):
        posterior_from_allele_fraction_extended(1.5, 10)
    subclonal = [s for s in dosage_states((2,), include_subclonal=True) if s.is_subclonal]
    assert subclonal


def test_dosage_posterior_object_refusals_and_zygosity_mapping():
    from mycoamr.zygosity.posterior import DosagePosterior

    states = dosage_states((2,))
    with pytest.raises(ValueError, match="at least one state"):
        DosagePosterior((), ())
    with pytest.raises(ValueError, match="align"):
        DosagePosterior(states, (1.0,))
    with pytest.raises(ValueError, match="unique"):
        DosagePosterior((states[0], states[0]), (0.5, 0.5))
    with pytest.raises(ValueError, match="in \\[0, 1\\]"):
        DosagePosterior(states, (1.5, -0.5, 0.0))
    with pytest.raises(ValueError, match="sum to 1"):
        DosagePosterior(states, (0.5, 0.5, 0.5))
    triploid = posterior_from_counts_extended(20, 10, copy_numbers=(3,))
    if triploid.most_likely_label == "1/3":
        from mycoamr.model import Zygosity

        assert triploid.zygosity is Zygosity.UNKNOWN


def test_more_refusal_branches_in_buffering_module():
    with pytest.raises(ValueError, match="het_probability"):
        BufferingPartner(1.5, 0.5)
    with pytest.raises(ValueError, match="distance_bp"):
        BufferingPartner(0.5, 0.5, distance_bp=-1)
    with pytest.raises(ValueError, match="het_steps"):
        BufferingPartner(0.5, 0.5, het_steps=-1)
    post = posterior_from_counts(10, 10)
    with pytest.raises(ValueError, match="3 components"):
        joint_genotype_posterior(post, 0.5, priors=(0.5, 0.5))
    with pytest.raises(ValueError, match="non-negative"):
        joint_genotype_posterior(post, 0.5, priors=(-0.1, 0.6, 0.5))
    with pytest.raises(ValueError, match="positive"):
        joint_genotype_posterior(post, 0.5, priors=(0.0, 0.0, 0.0))
    with pytest.raises(ValueError, match="steps"):
        p_trans_unresolved_at(steps=-1)
    with pytest.raises(ValueError, match="distance_bp"):
        p_trans_unresolved_at(distance_bp=-5)
    with pytest.raises(TypeError, match="loh must be"):
        estimate_for_variant(
            SimpleNamespace(chrom="chr1", pos=10, ref_depth=5, alt_depth=5),
            loh="bogus",
        )
    assert BufferingEstimate(None).buffered_probability is None


def test_dosage_posterior_for_variant_paths():
    from_counts = dosage_posterior_for_variant(SimpleNamespace(read_counts=(10, 10)))
    assert from_counts is not None
    assert math.fsum(from_counts.probabilities) == pytest.approx(1.0, abs=1e-12)
    assert dosage_posterior_for_variant(SimpleNamespace(read_counts=None)) is None
    measured = SimpleNamespace(
        read_counts=None,
        allele_fraction=0.5,
        depth=40,
        af_source=AFSource.FORMAT_AD,
    )
    from_fraction = dosage_posterior_for_variant(measured)
    assert from_fraction is not None

"""Probabilistic zygosity: a posterior instead of a hard call.

:func:`mycoamr.variants.vcf.Variant.zygosity` answers "which genotype?"
from an allele fraction, using the threshold windows in
:mod:`mycoamr.zygosity.thresholds`. That is a point classification: at
10x a fraction of 0.5 and at 200x a fraction of 0.5 produce the same
call, although the second is far stronger evidence. This module instead
returns ``P(AA), P(Aa), P(aa)`` — how much of the probability mass sits
on each diploid genotype given the read counts — so the strength of the
evidence is reported rather than collapsed away.

**Model.** Let ``k`` of ``n`` reads carry the alt allele. Each genotype
fixes an expected alt fraction ``theta``: ``error_rate`` for AA,
``0.5`` for Aa and ``1 - error_rate`` for aa, with the sequencing /
mapping error folded into the homozygous states so that one stray alt
read at a hom-ref site is expected, not damning. The likelihood of ``k``
under a genotype is beta-binomial: the per-locus alt fraction is drawn
from ``Beta(theta * concentration, (1 - theta) * concentration)`` and
reads are then binomial. Small ``concentration`` allows the fraction to
wander away from ``theta`` — allelic bias at a genuinely heterozygous
site can easily produce 0.35 or 0.65 — while large values approach the
plain binomial. The posterior is those three likelihoods weighted by
``priors`` and normalised in log space (log-sum-exp), which stays finite
where a naive ``exp(loglik)`` underflows to ``0 / 0`` at high depth.

**What this is not (the default).** :func:`posterior_from_counts` is
*conditional on one of the three diploid genotypes*. A variant at 10%
allele fraction in a mixed sample is none of them — see
``ZygosityThresholds.is_possible_minor_population`` — and the three-state
model will still split its mass (at 900 ref / 100 alt reads it says
``P(AA) ≈ 0.999``). Likewise a triploid or aneuploid locus has expected
fractions of 1/3 and 2/3 that a three-state model cannot express; at
670/330 it says ``P(Aa) ≈ 0.999``. That default is kept unchanged
because existing calibration work is scored against it, but it is no
longer the only model on offer.

**Extended states.** :func:`posterior_from_counts_extended` (and
:func:`dosage_states` / :func:`posterior_from_states` beneath it) adds
the states the three-state model cannot express:

- **Copy-number dosage.** For each requested copy number ``C`` the
  states ``d/C`` for alt copies ``d`` — triploid 1/3 and 2/3, tetraploid
  quarters, and (``copy_numbers=(1,)``) the two haploid states, which
  have no heterozygous state at all. States with the same expected
  fraction from different copy numbers (all-ref, all-alt, 2:1 vs 4:2)
  are merged, because read counts cannot tell them apart; a split
  invented by a prior would be false precision.
- **Subclonal / minor-population states.** A minor-alt state at a
  caller-set expected fraction (default 0.10) and its mirror
  minor-ref state at 0.90. These are *fraction* states, not biological
  claims: 10% alt reads are equally consistent with a small het clone
  and a smaller hom-alt clone, and one site cannot distinguish them.
- **Multiallelic sites.** :func:`posterior_from_multiallelic_counts`
  scores the full per-allele count vector under a
  Dirichlet-multinomial over per-allele copy compositions, instead of
  summing alt depths. Summing treats ``0/1/2`` and ``1/1/1`` as the same
  site; they are not.

None of this manufactures separability that is not there. With the
shared beta concentration, a genuinely triploid 1/3 site at 670/330
reads comes back roughly ``P(3:1) ≈ 0.6, P(Aa) ≈ 0.35`` — a biased
heterozygote explains 1/3 almost as well — where the three-state model
claimed ``P(Aa) ≈ 0.999``. The extended posterior is less certain
*because the data are*, and clean heterozygotes pay for the extra
states the same way.

**Priors** default to ``(0.6, 0.3, 0.1)`` for (AA, Aa, aa). They are a
parameter, not a finding: at any reasonable depth the likelihood
dominates them, and at zero depth the posterior is exactly the prior —
which is the correct statement that nothing was learned. The
zero-depth case is why callers writing output (see
``examples/bayes_zyg_loh.py``) should emit a missing value rather than
the prior when a site has no read counts at all.

**Are the defaults calibrated?** Measured, in
``data/validation/zygosity_posterior_calibration.md`` (reproduce with
``examples/calibrate_zygosity_posterior.py``). Method-of-moments fits
to ~350k heterozygous sites per caller in the batch4 orthogonal
(bcftools vs FreeBayes) data give pooled concentrations 17.6 and
18.7 — the default 20 sits on the pooled estimate, with honest
per-isolate spread (12–34). Heterozygote AF means are 0.46–0.48
(reference bias), well inside the Beta(10, 10) spread, and synthetic
grids under that empirical bias keep pooled ECE ≈ 0.006; the
misspecified scenarios (overdispersion κ=5, het biased to 0.35, 3%
error) degrade calibration gracefully (ECE ≤ 0.04) while still
beating the threshold classifier. The hom-alt error tails are 0.022
(bcftools) and 0.008 (FreeBayes); the default error rate 0.01 lies
between them. No GATK or DeepVariant VCFs were in the validation
folder, so concordance there is bcftools↔FreeBayes only.
"""

from __future__ import annotations

import math
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import Any

from mycoamr.model import Zygosity

#: Default prior over (hom-ref, het, hom-alt) at a site. Explicit and
#: overridable everywhere it is used; see the module docstring.
DEFAULT_PRIORS: tuple[float, float, float] = (0.6, 0.3, 0.1)

#: Default error rate folded into the homozygous expected fractions.
#: Empirical hom-alt tails in batch4: 0.022 (bcftools), 0.008
#: (FreeBayes); 0.01 sits between the callers.
DEFAULT_ERROR_RATE = 0.01

#: Default beta concentration. 20 puts the heterozygous alt fraction at
#: Beta(10, 10), SD about 0.11 — wide enough for ordinary allelic bias,
#: narrow enough that 500 alt reads cannot be explained away as a noisy
#: hom-ref site.
DEFAULT_CONCENTRATION = 20.0

#: Default expected alt fraction of the subclonal minor-alt state (and
#: one minus it for the minor-ref state) in the extended model. A
#: parameter, not a finding: a minor population can sit at any fraction,
#: and one site's counts identify the fraction, not the clone structure
#: behind it — see the module docstring.
DEFAULT_SUBCLONAL_THETA = 0.10

#: Default prior mass of each subclonal state in the extended model.
DEFAULT_SUBCLONAL_PRIOR = 0.05


@dataclass(frozen=True)
class ZygosityPosterior:
    """Posterior probabilities for the three diploid genotypes.

    The components are ``P(AA)``, ``P(Aa)`` and ``P(aa)`` for a biallelic
    site: homozygous reference, heterozygous, homozygous alternate.
    """

    hom_ref: float
    het: float
    hom_alt: float

    def __post_init__(self) -> None:
        for name, value in (
            ("hom_ref", self.hom_ref),
            ("het", self.het),
            ("hom_alt", self.hom_alt),
        ):
            if not 0.0 <= value <= 1.0:
                raise ValueError(f"{name} must be in [0, 1], got {value}")
        total = self.hom_ref + self.het + self.hom_alt
        if not math.isclose(total, 1.0, abs_tol=1e-6):
            raise ValueError(
                f"posterior components must sum to 1, got {total}"
            )

    @property
    def most_likely(self) -> Zygosity:
        """The genotype carrying the most probability mass."""
        best = max(
            (
                (self.hom_ref, Zygosity.HOMOZYGOUS_REF),
                (self.het, Zygosity.HETEROZYGOUS),
                (self.hom_alt, Zygosity.HOMOZYGOUS_ALT),
            ),
            key=lambda pair: pair[0],
        )
        return best[1]

    def as_tuple(self) -> tuple[float, float, float]:
        """``(P(AA), P(Aa), P(aa))``."""
        return (self.hom_ref, self.het, self.hom_alt)

    def as_dict(self) -> dict[str, float]:
        """``{"AA": ..., "Aa": ..., "aa": ...}``."""
        return {"AA": self.hom_ref, "Aa": self.het, "aa": self.hom_alt}


def _validate_priors(
    priors: tuple[float, float, float],
) -> tuple[float, float, float]:
    if len(priors) != 3:
        raise ValueError(f"priors must have 3 components, got {len(priors)}")
    if any(p < 0.0 or not math.isfinite(p) for p in priors):
        raise ValueError(f"priors must be finite and non-negative, got {priors}")
    # math.fsum for the same reason as in _normalise_weights below: the
    # builtin changed its float summation in CPython 3.12, and priors pass
    # through normalisation more than once on the way to a report.
    total = math.fsum(priors)
    if total <= 0.0:
        raise ValueError("priors must sum to a positive value")
    return tuple(p / total for p in priors)  # type: ignore[return-value]


def _beta_binomial_logpmf(k: int, n: int, theta: float, concentration: float) -> float:
    """Log P(k alt reads of n) with per-locus fraction ~ Beta(theta*c, ...)."""
    a = theta * concentration
    b = (1.0 - theta) * concentration
    return (
        math.lgamma(n + 1)
        - math.lgamma(k + 1)
        - math.lgamma(n - k + 1)
        + math.lgamma(k + a)
        + math.lgamma(n - k + b)
        - math.lgamma(n + a + b)
        - (math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b))
    )


def posterior_from_counts(
    ref_depth: int,
    alt_depth: int,
    *,
    priors: tuple[float, float, float] = DEFAULT_PRIORS,
    error_rate: float = DEFAULT_ERROR_RATE,
    concentration: float = DEFAULT_CONCENTRATION,
) -> ZygosityPosterior:
    """Posterior over (AA, Aa, aa) given reference and alt read counts.

    Args:
        ref_depth: reads supporting the reference allele.
        alt_depth: reads supporting the alt allele. For a multiallelic
            site this two-count form cannot represent the site: summing
            the alt alleles into one number is the caller's choice and
            discards which alt each read supported. Prefer
            :func:`posterior_from_multiallelic_counts` with the full
            per-allele counts there.
        priors: (AA, Aa, aa) prior probabilities; normalised if they do
            not sum to 1. With zero total depth the prior is returned
            unchanged, which is the correct "nothing learned" answer.
        error_rate: expected alt fraction at a hom-ref site (and one
            minus itself at a hom-alt site). Must lie in (0, 0.5).
        concentration: beta-binomial concentration; smaller allows more
            overdispersion (allelic bias) around each expected fraction.

    Returns:
        A :class:`ZygosityPosterior`.

    Raises:
        ValueError: on negative or non-integer counts, invalid priors,
            ``error_rate`` outside (0, 0.5), or non-positive
            ``concentration``.
    """
    for name, value in (("ref_depth", ref_depth), ("alt_depth", alt_depth)):
        if isinstance(value, bool) or not isinstance(value, int):
            raise ValueError(f"{name} must be an int, got {value!r}")
        if value < 0:
            raise ValueError(f"{name} must be non-negative, got {value}")
    if not 0.0 < error_rate < 0.5:
        raise ValueError(f"error_rate must be in (0, 0.5), got {error_rate}")
    if not concentration > 0.0 or not math.isfinite(concentration):
        raise ValueError(f"concentration must be positive, got {concentration}")

    weights = _validate_priors(priors)
    n = ref_depth + alt_depth
    if n == 0:
        return ZygosityPosterior(*weights)

    thetas = (error_rate, 0.5, 1.0 - error_rate)
    log_post = [
        _beta_binomial_logpmf(alt_depth, n, theta, concentration)
        + math.log(prior)
        if prior > 0.0
        else -math.inf
        for theta, prior in zip(thetas, weights, strict=True)
    ]
    top = max(log_post)
    if top == -math.inf:  # every prior was zero; _validate_priors prevents this
        raise ValueError("priors assign zero probability to every genotype")
    scaled = [math.exp(v - top) for v in log_post]
    total = sum(scaled)
    return ZygosityPosterior(*(v / total for v in scaled))


def posterior_from_allele_fraction(
    allele_fraction: float,
    depth: int,
    *,
    priors: tuple[float, float, float] = DEFAULT_PRIORS,
    error_rate: float = DEFAULT_ERROR_RATE,
    concentration: float = DEFAULT_CONCENTRATION,
) -> ZygosityPosterior:
    """Posterior from an allele fraction and a total depth.

    This reconstructs counts as ``round(allele_fraction * depth)``, so it
    is a convenience for callers holding only a fraction. Prefer
    :func:`posterior_from_counts` when the counts are available (a
    parsed :class:`mycoamr.variants.Variant` now retains them):
    rounding loses a little information and, for a multiallelic site,
    ``depth`` may include alleles other than the one in question.
    """
    if not 0.0 <= allele_fraction <= 1.0:
        raise ValueError(
            f"allele_fraction must be in [0, 1], got {allele_fraction}"
        )
    alt_depth = round(allele_fraction * depth)
    return posterior_from_counts(
        depth - alt_depth,
        alt_depth,
        priors=priors,
        error_rate=error_rate,
        concentration=concentration,
    )


def validate_posterior_parameters(
    priors: tuple[float, float, float] = DEFAULT_PRIORS,
    error_rate: float = DEFAULT_ERROR_RATE,
    concentration: float = DEFAULT_CONCENTRATION,
) -> tuple[float, float, float]:
    """Validate posterior parameters up front; return normalised priors.

    Lets entry points that compute posteriors for many variants
    (annotation, CLI, ``annotate_vcf``) refuse bad parameters before
    doing any work, rather than failing — or silently not failing —
    part-way through a call set. Raises :class:`ValueError` on the
    same conditions :func:`posterior_from_counts` refuses.
    """
    if not 0.0 < error_rate < 0.5:
        raise ValueError(f"error_rate must be in (0, 0.5), got {error_rate}")
    if not concentration > 0.0 or not math.isfinite(concentration):
        raise ValueError(f"concentration must be positive, got {concentration}")
    try:
        priors_tuple = tuple(priors)
    except TypeError:
        raise ValueError(f"priors must be a sequence of 3 numbers, got {priors!r}") from None
    return _validate_priors(priors_tuple)  # type: ignore[arg-type]


def posterior_for_variant(
    variant: object,
    *,
    priors: tuple[float, float, float] = DEFAULT_PRIORS,
    error_rate: float = DEFAULT_ERROR_RATE,
    concentration: float = DEFAULT_CONCENTRATION,
) -> ZygosityPosterior | None:
    """Posterior for a parsed variant, or ``None`` when none is warranted.

    Actual read counts retained on the variant (``ref_depth`` /
    ``alt_depth``, parsed from ``AD``/``AO+RO``/``DP4``) are used
    verbatim when present — that is the measurement. Only when a
    variant carries no counts does this fall back to reconstructing
    them lossily as ``round(allele_fraction * depth)``, and then only
    when the fraction was itself measured.

    ``None`` — not the prior — when neither is available: no counts at
    all, a zero count total, a genotype-only fraction, or no depth.
    A posterior computed from a caller's genotype would dress a guess
    up as evidence. The variant is duck-typed
    (:class:`mycoamr.variants.Variant`) to keep this module free of an
    import cycle through ``mycoamr.variants``.
    """
    ref_depth = getattr(variant, "ref_depth", None)
    alt_depth = getattr(variant, "alt_depth", None)
    if ref_depth is not None and alt_depth is not None:
        if ref_depth + alt_depth <= 0:
            return None
        return posterior_from_counts(
            ref_depth,
            alt_depth,
            priors=priors,
            error_rate=error_rate,
            concentration=concentration,
        )

    allele_fraction = getattr(variant, "allele_fraction", None)
    depth = getattr(variant, "depth", None)
    af_source = getattr(variant, "af_source", None)
    if allele_fraction is None or depth is None or depth <= 0:
        return None
    if af_source is None or not af_source.is_measured:
        return None
    return posterior_from_allele_fraction(
        allele_fraction,
        depth,
        priors=priors,
        error_rate=error_rate,
        concentration=concentration,
    )


# ---------------------------------------------------------------------------
# Extended states: copy-number dosage, subclonal fractions, multiallelic
# ---------------------------------------------------------------------------
#
# The three-state posterior above is conditional on diploidy and two
# alleles. The types below generalise the same beta-binomial likelihood
# (in its Dirichlet-multinomial form, identical for two alleles) to any
# set of states, each fixing an expected fraction per allele. Builders
# construct the states a caller actually wants — dosage d/C for chosen
# copy numbers, optionally subclonal fraction states — so the honesty
# gap is closed by *choosing* the wider model, not by silently widening
# the default that calibration is scored against.


@dataclass(frozen=True)
class DosageState:
    """One state in an extended posterior: an expected fraction per allele.

    ``expected_fractions`` is post-error-folding (see
    :func:`dosage_states`); ``raw_fractions`` is the pre-folding dosage
    the state name refers to. ``representations`` holds the
    ``(copy_number, alt_copies)`` pairs — biallelic — or per-allele copy
    compositions — multiallelic — that produce this fraction. It is
    empty for subclonal states, which are fractions without a copy
    number. ``prior`` is a weight: priors are normalised before use, so
    only their ratios matter. ``kind`` is ``"dosage"``,
    ``"subclonal_minor_alt"`` or ``"subclonal_minor_ref"``.
    """

    label: str
    expected_fractions: tuple[float, ...]
    prior: float
    representations: tuple[tuple[int, ...], ...] = ()
    raw_fractions: tuple[float, ...] = ()
    kind: str = "dosage"

    def __post_init__(self) -> None:
        if not self.label:
            raise ValueError("state label must be non-empty")
        if len(self.expected_fractions) < 2:
            raise ValueError(
                "expected_fractions must cover at least 2 alleles, "
                f"got {self.expected_fractions!r}"
            )
        if any(not math.isfinite(p) or not 0.0 < p < 1.0 for p in self.expected_fractions):
            raise ValueError(
                "expected_fractions must lie in (0, 1), "
                f"got {self.expected_fractions!r}"
            )
        total = sum(self.expected_fractions)
        if not math.isclose(total, 1.0, abs_tol=1e-6):
            raise ValueError(f"expected_fractions must sum to 1, got {total}")
        if self.prior < 0.0 or not math.isfinite(self.prior):
            raise ValueError(f"prior must be finite and non-negative, got {self.prior}")
        if self.raw_fractions and len(self.raw_fractions) != len(self.expected_fractions):
            raise ValueError(
                "raw_fractions must align with expected_fractions, "
                f"got {self.raw_fractions!r}"
            )
        for rep in self.representations:
            if len(rep) != len(self.expected_fractions):
                raise ValueError(
                    "representation must give a copy count per allele, "
                    f"got {rep!r} for {len(self.expected_fractions)} alleles"
                )

    @property
    def theta(self) -> float:
        """Expected alt fraction. Only defined for biallelic states."""
        if len(self.expected_fractions) != 2:
            raise ValueError(
                "theta is only defined for biallelic states; "
                f"{self.label!r} has {len(self.expected_fractions)} alleles"
            )
        return self.expected_fractions[1]

    @property
    def is_subclonal(self) -> bool:
        return self.kind != "dosage"


@dataclass(frozen=True)
class DosagePosterior:
    """Posterior over a caller-chosen set of :class:`DosageState`\\ s.

    ``probabilities`` aligns with ``states`` and sums to 1. Unlike
    :class:`ZygosityPosterior` there is no fixed state order imposed by
    the type: the order is whatever :func:`dosage_states` built, and
    :meth:`as_dict` keys are the state labels.
    """

    states: tuple[DosageState, ...]
    probabilities: tuple[float, ...]

    def __post_init__(self) -> None:
        if not self.states:
            raise ValueError("a posterior needs at least one state")
        if len(self.states) != len(self.probabilities):
            raise ValueError(
                "states and probabilities must align, got "
                f"{len(self.states)} states and {len(self.probabilities)} probabilities"
            )
        if len({s.label for s in self.states}) != len(self.states):
            raise ValueError("state labels must be unique")
        for name, value in zip(
            (s.label for s in self.states), self.probabilities, strict=True
        ):
            if not 0.0 <= value <= 1.0:
                raise ValueError(f"probability for {name!r} must be in [0, 1], got {value}")
        total = sum(self.probabilities)
        if not math.isclose(total, 1.0, abs_tol=1e-6):
            raise ValueError(f"posterior components must sum to 1, got {total}")

    @property
    def most_likely(self) -> DosageState:
        """The state carrying the most probability mass."""
        index = max(range(len(self.probabilities)), key=lambda i: self.probabilities[i])
        return self.states[index]

    @property
    def most_likely_label(self) -> str:
        return self.most_likely.label

    @property
    def zygosity(self) -> Zygosity:
        """Diploid zygosity of the MAP state, ``UNKNOWN`` if it has none.

        Only ``hom_ref`` / ``1/2`` / ``hom_alt`` map onto the diploid
        enum. A triploid-dosage, subclonal or multiallelic MAP state is
        real evidence the three-state enum cannot express, so it
        reports ``UNKNOWN`` rather than rounding to the nearest
        diploid genotype.
        """
        return {
            "hom_ref": Zygosity.HOMOZYGOUS_REF,
            "1/2": Zygosity.HETEROZYGOUS,
            "hom_alt": Zygosity.HOMOZYGOUS_ALT,
        }.get(self.most_likely_label, Zygosity.UNKNOWN)

    def probability(self, label: str) -> float:
        """Posterior probability of the state labelled ``label``."""
        for state, probability in zip(self.states, self.probabilities, strict=True):
            if state.label == label:
                return probability
        raise KeyError(
            f"no state labelled {label!r}; available: {[s.label for s in self.states]}"
        )

    # Short alias: callers reaching for a dosage posterior usually want
    # "how much mass on 1/3?" without the ceremony.
    prob = probability

    def as_dict(self) -> dict[str, float]:
        """``{label: probability}`` over all states."""
        return {
            state.label: probability
            for state, probability in zip(self.states, self.probabilities, strict=True)
        }

    def labels(self) -> tuple[str, ...]:
        """State labels, in posterior order."""
        return tuple(state.label for state in self.states)


def _fold_error(raw: Sequence[float], error_rate: float) -> tuple[float, ...]:
    """Per-allele expected fractions with sequencing error folded in.

    A read shows its true allele with probability ``1 - error_rate``
    and each other allele with probability
    ``error_rate / (n_alleles - 1)``. For two alleles this is exactly
    the legacy folding: raw 0 → ``error_rate``, 0.5 → 0.5, 1 →
    ``1 - error_rate``.
    """
    k = len(raw)
    if k < 2:
        raise ValueError("folding needs at least 2 alleles")
    return tuple(
        (1.0 - error_rate) * r + error_rate * (1.0 - r) / (k - 1) for r in raw
    )


def _compositions(total: int, parts: int) -> Iterator[tuple[int, ...]]:
    """All ways to split ``total`` copies across ``parts`` alleles."""
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in _compositions(total - first, parts - 1):
            yield (first, *rest)


def _validate_copy_numbers(copy_numbers: Sequence[int]) -> tuple[int, ...]:
    numbers = tuple(copy_numbers)
    if not numbers:
        raise ValueError("copy_numbers must name at least one copy number")
    for c in numbers:
        if isinstance(c, bool) or not isinstance(c, int):
            raise ValueError(f"copy numbers must be ints, got {c!r}")
        if c < 1:
            raise ValueError(f"copy numbers must be >= 1, got {c}")
    return tuple(sorted(set(numbers)))


def _normalise_weights(weights: Sequence[float], *, what: str) -> tuple[float, ...]:
    if any(w < 0.0 or not math.isfinite(w) for w in weights):
        raise ValueError(f"{what} must be finite and non-negative, got {tuple(weights)!r}")
    # math.fsum, not sum: builtin sum over floats is plain left-to-right
    # addition before CPython 3.12 and Neumaier-compensated from 3.12 on,
    # so sum((0.6, 0.3, 0.1)) is 0.9999999999999999 on 3.10 and 3.11 and
    # exactly 1.0 from 3.12. These weights are normalised more than once
    # on the way to a report, and under the drifting total the second pass
    # moves a prior by one ULP, which is enough to make an exact-equality
    # golden comparison pass on one interpreter and fail on another.
    # fsum is exactly rounded on every version, which makes normalising an
    # already-normalised vector a genuine no-op and the result identical
    # across the whole supported range.
    total = math.fsum(weights)
    if total <= 0.0:
        raise ValueError(f"{what} must sum to a positive value")
    return tuple(w / total for w in weights)


def dosage_states(
    copy_numbers: Sequence[int] = (2, 3),
    *,
    n_alleles: int = 2,
    include_subclonal: bool = False,
    subclonal_theta: float = DEFAULT_SUBCLONAL_THETA,
    subclonal_prior: float = DEFAULT_SUBCLONAL_PRIOR,
    error_rate: float = DEFAULT_ERROR_RATE,
) -> tuple[DosageState, ...]:
    """States for the extended model, with default priors attached.

    For each copy number ``C`` in ``copy_numbers``, every allocation of
    ``C`` copies across ``n_alleles`` alleles is a candidate state with
    raw per-allele fractions ``copies / C``. Allocations from different
    copy numbers that give the same raw fractions (all-ref, all-alt,
    2:1 vs 4:2) are merged into one state whose ``representations``
    record all of them — counts cannot distinguish them. Biallelic
    labels are ``hom_ref``, the reduced alt fraction (``1/3``, ``1/2``,
    …) or ``hom_alt``; multiallelic labels are the per-allele copy
    counts of the smallest representation (``1/1/0``).

    Priors (weights; normalised by the posterior functions): copy
    numbers are weighted ``0.5 ** |C - 2|`` so diploid dominates unless
    the caller says otherwise. Within a copy number, intermediate
    dosages carry equal weight, the all-ref endpoint twice that and
    the all-alt endpoint half — ``copy_numbers=(2,)`` gives
    ``(4/7, 2/7, 1/7)`` rather than the legacy ``(0.6, 0.3, 0.1)``, and
    triploid 1/3 and 2/3 start equal, so neither is unreachable behind
    a dosage-counting prior. Merged states sum the weights of their
    representations. With ``copy_numbers=(1,)`` (haploid) there are
    exactly two states and no heterozygous one exists to be assigned.

    Args:
        copy_numbers: candidate total copy numbers. ``(1,)`` is a
            haploid species/locus; ``(2, 3)`` admits aneuploid trisomy
            alongside diploidy.
        n_alleles: 2 for a biallelic site, more for a multiallelic one.
        include_subclonal: add minor-population fraction states
            (biallelic only). The minor-alt state sits at raw alt
            fraction ``subclonal_theta`` and its mirror at
            ``1 - subclonal_theta``; each carries prior weight
            ``subclonal_prior`` against the dosage states' ``1 - 2 *
            subclonal_prior``.
        subclonal_theta: raw alt fraction of the minor-alt state; must
            lie in (0, 0.5) and not collide with a dosage fraction.
        subclonal_prior: prior mass of each subclonal state.
        error_rate: see :func:`posterior_from_counts`.

    Returns states sorted by raw fraction (biallelic: ascending alt
    fraction; multiallelic: lexicographic by raw fractions), which is
    also the order custom ``priors`` must follow.
    """
    copies = _validate_copy_numbers(copy_numbers)
    if isinstance(n_alleles, bool) or not isinstance(n_alleles, int) or n_alleles < 2:
        raise ValueError(f"n_alleles must be an int >= 2, got {n_alleles!r}")
    if not 0.0 < error_rate < 0.5:
        raise ValueError(f"error_rate must be in (0, 0.5), got {error_rate}")
    if include_subclonal:
        if n_alleles != 2:
            raise ValueError(
                "subclonal fraction states are biallelic only; a "
                "multiallelic minor population needs its own fraction "
                "per allele, which one theta cannot express"
            )
        if not 0.0 < subclonal_theta < 0.5:
            raise ValueError(
                f"subclonal_theta must lie in (0, 0.5), got {subclonal_theta}"
            )
        if not subclonal_prior > 0.0 or 2.0 * subclonal_prior >= 1.0:
            raise ValueError(
                "subclonal_prior must lie in (0, 0.5) so both subclonal "
                f"states together leave mass for dosage states, got {subclonal_prior}"
            )

    # Merge by exact raw fractions before error folding, so identical
    # dosages from different copy numbers share one state and one prior
    # mass (the sum of their weights).
    merged: dict[tuple[Fraction, ...], dict[str, Any]] = {}
    for c in copies:
        copy_weight = 0.5 ** abs(c - 2)
        for comp in _compositions(c, n_alleles):
            raw = tuple(Fraction(k, c) for k in comp)
            alt_copies = c - comp[0]
            if alt_copies == 0:
                dosage_weight = 2.0
            elif alt_copies == c:
                dosage_weight = 0.5
            else:
                dosage_weight = 1.0
            weight = copy_weight * dosage_weight
            # Biallelic representations are (copy_number, alt_copies);
            # multiallelic ones are the full per-allele composition.
            rep = (c, comp[1]) if n_alleles == 2 else comp
            entry = merged.setdefault(
                raw, {"weight": 0.0, "representations": [], "smallest": comp}
            )
            entry["weight"] += weight
            entry["representations"].append(rep)
            if sum(entry["smallest"]) > c:
                entry["smallest"] = comp

    dosage_weight_total = (
        1.0 - 2.0 * subclonal_prior if include_subclonal else 1.0
    )
    raw_total = sum(float(e["weight"]) for e in merged.values())
    states: list[DosageState] = []
    for raw, entry in merged.items():
        raw_floats = tuple(float(r) for r in raw)
        if n_alleles == 2:
            alt = raw[1]
            if alt == 0:
                label = "hom_ref"
            elif alt == 1:
                label = "hom_alt"
            else:
                label = f"{alt.numerator}/{alt.denominator}"
        else:
            label = "/".join(str(k) for k in entry["smallest"])
        states.append(
            DosageState(
                label=label,
                expected_fractions=_fold_error(raw_floats, error_rate),
                prior=dosage_weight_total * entry["weight"] / raw_total,
                representations=tuple(sorted(set(entry["representations"]))),
                raw_fractions=raw_floats,
            )
        )

    if include_subclonal:
        for raw_alt, label, kind in (
            (subclonal_theta, "subclonal_minor_alt", "subclonal_minor_alt"),
            (1.0 - subclonal_theta, "subclonal_minor_ref", "subclonal_minor_ref"),
        ):
            raw_pair = (1.0 - raw_alt, raw_alt)
            if any(
                math.isclose(raw_alt, s.raw_fractions[1])
                for s in states
                if len(s.raw_fractions) == 2
            ):
                raise ValueError(
                    f"subclonal_theta {subclonal_theta} collides with a "
                    "dosage fraction; pick a minor fraction the dosage "
                    "states do not already express"
                )
            states.append(
                DosageState(
                    label=label,
                    expected_fractions=_fold_error(raw_pair, error_rate),
                    prior=subclonal_prior,
                    raw_fractions=raw_pair,
                    kind=kind,
                )
            )

    if n_alleles == 2:
        states.sort(key=lambda s: s.raw_fractions[1])
    else:
        states.sort(key=lambda s: s.raw_fractions)
    return tuple(states)


def _dirichlet_multinomial_logpmf(
    counts: Sequence[int],
    fractions: Sequence[float],
    concentration: float,
) -> float:
    """Log P(counts) with per-locus fractions ~ Dirichlet(fractions * c).

    For two alleles this is exactly the beta-binomial of the legacy
    model, term for term.
    """
    n = sum(counts)
    alphas = [f * concentration for f in fractions]
    alpha_total = sum(alphas)
    return (
        math.lgamma(n + 1)
        - sum(math.lgamma(k + 1) for k in counts)
        + math.lgamma(alpha_total)
        - math.lgamma(n + alpha_total)
        + sum(
            math.lgamma(k + a) - math.lgamma(a)
            for k, a in zip(counts, alphas, strict=True)
        )
    )


def posterior_from_states(
    counts: Sequence[int],
    states: Sequence[DosageState],
    *,
    priors: Sequence[float] | None = None,
    concentration: float = DEFAULT_CONCENTRATION,
) -> DosagePosterior:
    """Posterior over ``states`` given exact per-allele read counts.

    The generic engine under the extended wrappers: each state's
    likelihood is Dirichlet-multinomial (beta-binomial for two
    alleles), weighted by ``priors`` if given — aligned with
    ``states`` — else by each state's own ``prior``, normalised in log
    space. Zero total counts return the (normalised) priors: nothing
    was learned.

    Raises:
        ValueError: on negative/non-integer counts, a count vector
            that does not match the states' allele count, misaligned
            or invalid priors, or non-positive ``concentration``.
    """
    state_tuple = tuple(states)
    if not state_tuple:
        raise ValueError("posterior_from_states needs at least one state")
    n_alleles = len(state_tuple[0].expected_fractions)
    if any(len(s.expected_fractions) != n_alleles for s in state_tuple):
        raise ValueError("all states must cover the same number of alleles")
    count_tuple = tuple(counts)
    if len(count_tuple) != n_alleles:
        raise ValueError(
            f"counts must give one depth per allele ({n_alleles}), "
            f"got {count_tuple!r}"
        )
    for value in count_tuple:
        if isinstance(value, bool) or not isinstance(value, int):
            raise ValueError(f"counts must be ints, got {value!r}")
        if value < 0:
            raise ValueError(f"counts must be non-negative, got {value}")
    if not concentration > 0.0 or not math.isfinite(concentration):
        raise ValueError(f"concentration must be positive, got {concentration}")

    weights = _normalise_weights(
        [s.prior for s in state_tuple] if priors is None else tuple(priors),
        what="priors",
    )
    if len(weights) != len(state_tuple):
        raise ValueError(
            f"priors must align with states ({len(state_tuple)}), got {len(weights)}"
        )
    if sum(count_tuple) == 0:
        return DosagePosterior(state_tuple, weights)

    log_post = [
        _dirichlet_multinomial_logpmf(count_tuple, s.expected_fractions, concentration)
        + math.log(weight)
        if weight > 0.0
        else -math.inf
        for s, weight in zip(state_tuple, weights, strict=True)
    ]
    top = max(log_post)
    if top == -math.inf:
        raise ValueError("priors assign zero probability to every state")
    scaled = [math.exp(v - top) for v in log_post]
    total = sum(scaled)
    return DosagePosterior(state_tuple, tuple(v / total for v in scaled))


def posterior_from_counts_extended(
    ref_depth: int,
    alt_depth: int,
    *,
    copy_numbers: Sequence[int] = (2, 3),
    include_subclonal: bool = True,
    subclonal_theta: float = DEFAULT_SUBCLONAL_THETA,
    subclonal_prior: float = DEFAULT_SUBCLONAL_PRIOR,
    priors: Sequence[float] | None = None,
    error_rate: float = DEFAULT_ERROR_RATE,
    concentration: float = DEFAULT_CONCENTRATION,
) -> DosagePosterior:
    """Extended (dosage + subclonal) posterior from biallelic counts.

    Defaults: diploid *and* triploid dosages plus both subclonal
    states — the model that can say "minor population" and "1/3
    dosage" instead of forcing AA/Aa/aa. Pass ``copy_numbers=(1,)``
    for a haploid species/locus: no het state exists, so an
    intermediate fraction lands on a subclonal state (or splits
    between the haploid states) rather than being called heterozygous.
    Pass ``copy_numbers=(2,)`` and ``include_subclonal=False`` with
    ``priors=(0.6, 0.3, 0.1)`` to reproduce
    :func:`posterior_from_counts` exactly.

    ``priors``, when given, aligns with
    ``dosage_states(copy_numbers, include_subclonal=..., ...)`` — call
    that to inspect the order. At zero depth the priors are returned.
    """
    states = dosage_states(
        copy_numbers,
        include_subclonal=include_subclonal,
        subclonal_theta=subclonal_theta,
        subclonal_prior=subclonal_prior,
        error_rate=error_rate,
    )
    return posterior_from_states(
        (ref_depth, alt_depth), states, priors=priors, concentration=concentration
    )


def posterior_from_allele_fraction_extended(
    allele_fraction: float,
    depth: int,
    *,
    copy_numbers: Sequence[int] = (2, 3),
    include_subclonal: bool = True,
    subclonal_theta: float = DEFAULT_SUBCLONAL_THETA,
    subclonal_prior: float = DEFAULT_SUBCLONAL_PRIOR,
    priors: Sequence[float] | None = None,
    error_rate: float = DEFAULT_ERROR_RATE,
    concentration: float = DEFAULT_CONCENTRATION,
) -> DosagePosterior:
    """Extended posterior from a fraction and depth (lossy; see legacy).

    Reconstructs counts as ``round(allele_fraction * depth)``. Prefer
    exact counts when available; for a multiallelic site ``depth`` may
    include alleles other than the one in question.
    """
    if not 0.0 <= allele_fraction <= 1.0:
        raise ValueError(
            f"allele_fraction must be in [0, 1], got {allele_fraction}"
        )
    alt_depth = round(allele_fraction * depth)
    return posterior_from_counts_extended(
        depth - alt_depth,
        alt_depth,
        copy_numbers=copy_numbers,
        include_subclonal=include_subclonal,
        subclonal_theta=subclonal_theta,
        subclonal_prior=subclonal_prior,
        priors=priors,
        error_rate=error_rate,
        concentration=concentration,
    )


def posterior_from_multiallelic_counts(
    counts: Sequence[int],
    *,
    copy_numbers: Sequence[int] = (2,),
    priors: Sequence[float] | None = None,
    error_rate: float = DEFAULT_ERROR_RATE,
    concentration: float = DEFAULT_CONCENTRATION,
) -> DosagePosterior:
    """Posterior over per-allele copy compositions for a multiallelic site.

    ``counts`` is the exact per-allele depth vector, reference first,
    e.g. ``[34, 33, 33]`` for ``AD`` at a 0/1/2 site. States are every
    allocation of each candidate copy number across the alleles,
    merged where different copy numbers give identical fractions.
    ``priors`` aligns with
    ``dosage_states(copy_numbers, n_alleles=len(counts))``.

    This function exists because the alternative — summing the alt
    depths into one number for the biallelic model — asserts that
    ``0/1/2`` and ``1/1/1`` are the same site. They produce the same
    summed counts and different biology.
    """
    count_tuple = tuple(counts)
    if len(count_tuple) < 2:
        raise ValueError(
            f"multiallelic counts need at least 2 alleles, got {count_tuple!r}"
        )
    states = dosage_states(
        copy_numbers, n_alleles=len(count_tuple), error_rate=error_rate
    )
    return posterior_from_states(
        count_tuple, states, priors=priors, concentration=concentration
    )


def dosage_posterior_for_variant(
    variant: object,
    *,
    copy_numbers: Sequence[int] = (2, 3),
    include_subclonal: bool = True,
    subclonal_theta: float = DEFAULT_SUBCLONAL_THETA,
    subclonal_prior: float = DEFAULT_SUBCLONAL_PRIOR,
    priors: Sequence[float] | None = None,
    error_rate: float = DEFAULT_ERROR_RATE,
    concentration: float = DEFAULT_CONCENTRATION,
) -> DosagePosterior | None:
    """Extended posterior for a parsed variant, or ``None`` if unwarranted.

    Uses the exact retained counts (``read_counts``) when present —
    per the VCF reader those are this ALT's counts with other ALT
    alleles at the site excluded, so for a multiallelic site this is
    the ref-vs-this-alt thinning, not the full site: use
    :func:`posterior_from_multiallelic_counts` on the site's full
    ``AD`` vector when the other alleles matter. Falls back to
    reconstructing counts from a measured allele fraction and depth,
    and returns ``None`` — never the prior — when neither is
    available, mirroring :func:`posterior_for_variant`.
    """
    read_counts = getattr(variant, "read_counts", None)
    if read_counts is not None and sum(read_counts) > 0:
        return posterior_from_counts_extended(
            read_counts[0],
            read_counts[1],
            copy_numbers=copy_numbers,
            include_subclonal=include_subclonal,
            subclonal_theta=subclonal_theta,
            subclonal_prior=subclonal_prior,
            priors=priors,
            error_rate=error_rate,
            concentration=concentration,
        )
    allele_fraction = getattr(variant, "allele_fraction", None)
    depth = getattr(variant, "depth", None)
    af_source = getattr(variant, "af_source", None)
    if allele_fraction is None or depth is None or depth <= 0:
        return None
    if af_source is None or not af_source.is_measured:
        return None
    return posterior_from_allele_fraction_extended(
        allele_fraction,
        depth,
        copy_numbers=copy_numbers,
        include_subclonal=include_subclonal,
        subclonal_theta=subclonal_theta,
        subclonal_prior=subclonal_prior,
        priors=priors,
        error_rate=error_rate,
        concentration=concentration,
    )

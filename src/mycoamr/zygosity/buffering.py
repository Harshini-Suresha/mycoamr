"""The joint quantity: P(no wild-type copy remains), per resistance variant.

The three probabilistic ingredients elsewhere in this package answer three
different questions:

- :mod:`mycoamr.zygosity.posterior` — given this site's read counts, how much
  mass sits on AA / Aa / aa?
- :mod:`mycoamr.zygosity.hmm` — given the genome-wide heterozygous-site
  density, how probable is LOH at this locus?
- :mod:`mycoamr.zygosity.phase` — given two heterozygous variants in one
  gene, are they in cis (wild-type copy remains) or in trans (none does)?

None of them is the buffering thesis. The thesis (``STRATEGY.md``) is about
whether an intact copy of the gene remains, so the measurement the
serial-isolate design needs is the joint probability

    P(no wild-type copy) = P(variant is homozygous-alt)
                         + P(variant is heterozygous AND a partner
                             variant in the same gene sits in trans)

computed per resistance variant. Summed over an isolate's resistance
variants it is the *expected* unbuffered count — the probabilistic analogue
of the hard count in :mod:`mycoamr.zygosity.transitions`, which it feeds
as a labelled sensitivity analysis (see ``ANALYSIS_PLAN.md`` v1.2). No
existing fungal AMR tool produces this quantity: each ingredient exists
somewhere, the joint does not.

**Why this is not a product of the three ingredients.** Multiplying
``P(aa) * P(LOH)`` would be wrong twice over. A confidently homozygous-alt
call is unbuffered whether or not LOH caused it — LOH is a mechanism, not
an additional requirement. And read counts that confidently say
heterozygous should not be dragged to "unbuffered" merely because the
surrounding window looks like a tract: that pattern is a tract-edge or
short-conversion signal, not proof. So LOH enters here the way it should,
as a *prior over genotypes*: if a locus is in LOH, one haplotype was
duplicated and the other lost, so a previously heterozygous site becomes
AA or aa with equal probability and Aa only at the small residual rate
: data:`DEFAULT_LOH_RESIDUAL_HET`. The per-variant posterior is then
re-weighted from its original prior to this LOH-mixture prior
(:func:`joint_genotype_posterior`). Deep counts still win over the prior;
shallow counts are sharpened by it, which is exactly the strength-of-
evidence behaviour the posterior module exists to provide.

**Phase** enters the same probability calculus rather than as a verdict.
Phase is usually absent, and "unresolved" is not evidence for cis. For an
unresolved partner the trans probability is modelled, not flat:
:data:`p_trans_unresolved_at` puts a reference-matching block switch
between the two sites with probability ``q`` per intervening
heterozygous-site step (:data:`DEFAULT_TRANS_SWITCH_Q`, measured —
see below), so adjacent het sites are usually cis and the probability
rises toward the independence asymptote
:data:`DEFAULT_P_TRANS_UNRESOLVED` (0.5) as steps accumulate. Where no
het-site positions are supplied to count steps from, the flat asymptote
is used and the estimate says so in its caveats; separations beyond the
measured range (:data:`DEFAULT_TRANS_MEASURED_MAX_DISTANCE_BP` bp /
:data:`DEFAULT_TRANS_MEASURED_MAX_STEPS` het steps) are likewise flagged
as extrapolations in the estimate's caveats. Resolved cis
contributes 0, resolved trans contributes the partner's full heterozygous
probability. A partner's heterozygous probability is itself the
LOH-updated one, so a partner inside a confident tract contributes almost
nothing through phase — it is already accounted for through its own
homozygous component.

**What remains approximate, stated plainly.**

- The HMM window posterior is used as a prior for the locus's LOH state.
  The focal variant contributed one heterozygous count to its own window,
  so the evidence is not perfectly independent; at ~50 heterozygous sites
  per 10 kb window the self-influence is small, but it is not zero.
- Genotype posteriors at different sites in a gene are combined as if
  conditionally independent given their LOH priors. Shared-read phase
  information beyond the VCF's own ``GT`` is not used.
- Aneuploidy is not modelled (as elsewhere in this package): a triploid
  locus has no state in this three-genotype model.
- ``priors`` must be the priors the supplied posterior was computed with
  (default :data:`mycoamr.zygosity.posterior.DEFAULT_PRIORS`); the
  likelihood is recovered as posterior/prior, which is only valid then.

Missing ingredients degrade gracefully and visibly: no measured counts
gives ``probability=None`` (never the prior dressed as a measurement, the
same rule as :func:`mycoamr.zygosity.posterior.posterior_for_variant`);
no assessed LOH gives the genotype-only estimate with
``loh_assessed=False``; haploid ploidy gives ``None``, because there is no
second copy to buffer with and the question does not arise.
"""

from __future__ import annotations

import math
from bisect import bisect_left, bisect_right
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Protocol

from mycoamr.zygosity.phase import Phase, phase_of
from mycoamr.zygosity.posterior import (
    DEFAULT_CONCENTRATION,
    DEFAULT_ERROR_RATE,
    DEFAULT_PRIORS,
    DosagePosterior,
    ZygosityPosterior,
    posterior_for_variant,
)

#: P(heterozygous | LOH) allocated to residual heterozygosity: tract edges,
#: conversions shorter than a window, and gene-conversion tracts the HMM
#: window absorbs. Calibrated on batch4 (see
#: ``data/validation/buffering_calibration.md``): the heterozygous-site
#: density ratio inside called tracts vs outside pools to 0.074
#: (per-isolate 0.056-0.107), above this default, while sensitivity on
#: real panel-gene variants is negligible (median |ΔP(no WT)| ≈ 0
#: moving 0.02 → pooled estimate → 0.20; synthetic Brier ≤ 0.006 even
#: at a true rate of 0.20). The default is kept at the conservative
#: end of the measured range. The HMM's ``residual_rate`` is a
#: different quantity (a Poisson rate ratio) that happens to share
#: the default value.
DEFAULT_LOH_RESIDUAL_HET = 0.02

#: Asymptote of P(trans | both heterozygous, phase unresolved): with
#: no linkage information and no shared block, a second mutation lands
#: on either haplotype equally often a priori. It is the large-separation
#: limit of :func:`p_trans_unresolved_at`, and the flat value used when
#: no het-site positions are supplied to count steps from. Measured
#: bound from read-backed phased panel pairs (≤500 bp): 53 cis / 0 trans,
#: Wilson 95% CI [0, 0.068]. Sensitivity is load-bearing exactly where
#: it applies: median |ΔP(no WT)| = 0.5 between this prior and either
#: extreme for het-het pairs, which is why estimates carrying it emit a
#: caveat. See ``data/validation/buffering_calibration.md``.
DEFAULT_P_TRANS_UNRESOLVED = 0.5

#: Copy number at or above which :func:`p_no_wild_type_copy` attaches a
#: caveat saying the estimate is outside its validated regime. Two
#: independent measurements put the limit here, both on synthetic counts:
#: the supplied-copy-number calibration tops out at 0.564 at eight
#: overdispersed copies even at depth 400
#: (`data/validation/supplied_copy_number_calibration.md`), and the learned
#: baseline comparison scores the analytic posterior at 0.837 for copy
#: numbers 10 and 12 against 0.955 in the regime it was registered against
#: (`data/validation/learned_baseline_comparison.json`, v1.26). The
#: registration licenses marginalising over copy number, which is not yet
#: done; until it is, the honest thing the library can do is say so on the
#: estimate itself rather than only in a supplement.
HIGH_COPY_CAVEAT_THRESHOLD = 8

#: Measured large-separation trans asymptotes, by species, from
#: read-backed phasing of real isolates. **These, not
#: :data:`DEFAULT_P_TRANS_UNRESOLVED`, are the values to use when the
#: species is one of these and the genome has not been calibrated
#: directly.** 0.5 is the a priori convention, and every genome measured
#: so far sits far below it, so 0.5 is retained only as the baseline the
#: published comparisons are defined against -- it is not a
#: recommendation. Prefer ``mycoamr calibrate`` on the genome in hand:
#: the asymptote is genome-specific, so a species entry is a fallback,
#: not a substitute for measuring.
#:
#: - ``Candida albicans``: 0.097, from six isolates, replicated
#:   independently at 0.1083 in a second study (765,719 read-resolved
#:   pairs, Wilson 95% CI [0.1076, 0.1090]).
#:
#: - ``Candida tropicalis``: 0.1991, pooled over **five** studies and 23
#:   isolates (705,306 trans of 3,542,857 read-resolved pairs, Wilson 95%
#:   CI [0.1987, 0.1995]). This entry was deliberately withheld while the
#:   estimate rested on one study: 0.1908 from Fan 2023 alone left open
#:   whether that was the species' value or that study's. v1.43 answered
#:   it, on four further studies registered in advance around a window
#:   fixed at [0.150, 0.230] -- three of four inside it individually, and
#:   0.2096 pooled. The value shipped here pools all five rather than
#:   quoting either, so it is neither Fan 2023's number nor the
#:   replication's.
#:
#: **Both entries are measured on pairs the reads RESOLVE, and the
#: parameter is applied to pairs they cannot.** Those populations differ:
#: in all three genomes with long-read haplotype assemblies the unresolved
#: trans fraction exceeds that genome's own resolved fraction by about
#: 0.08 (v1.50, v1.51). Substituting a value from this table lowers
#: P(no wild-type copy) on exactly the pairs where trans is more common,
#: not less, which is why :data:`DEFAULT_P_TRANS_UNRESOLVED` remains 0.5
#: and why nothing in this library reads this table automatically --
#: a caller has to ask for it and should read that caveat first.
MEASURED_P_TRANS_UNRESOLVED: dict[str, float] = {
    "Candida albicans": 0.097,
    "Candida tropicalis": 0.1991,
}

#: *Trans* fraction measured on the pairs this parameter actually governs:
#: pairs a long-read haplotype assembly resolves and short reads **cannot**.
#:
#: :data:`MEASURED_P_TRANS_UNRESOLVED` is named for where its value is
#: *applied* and not for where it was *measured*, which has proved to be a
#: trap. Those entries come from pairs the reads resolve. This table comes
#: from the complementary population, and the two do not agree:
#:
#: - ``Candida albicans``: 0.3808 (NCYC 4144), 0.3897 (NCYC 4145), 0.3795
#:   (NCYC 4146) --- three genomes, each measured against its own two
#:   haplotype assemblies, each exceeding that same genome's resolved-pair
#:   fraction by about 0.08 (v1.50, v1.51).
#:
#: Read together: 0.5 is wrong on the resolved population and a resolved-pair
#: value is wrong on the unresolved one. Neither table is a safe default, and
#: :data:`DEFAULT_P_TRANS_UNRESOLVED` deliberately matches neither --- it
#: stays at 0.5 because overstating *trans* raises P(no wild-type copy) and so
#: errs towards reporting resistance, while understating it misses resistance.
#: Moving the parameter between 0.5 and a resolved-pair value shifts 62% of
#: resistance calls by more than 0.05 and flips 24% of buffered verdicts
#: (v1.51 secondary), so this is not a distinction without a difference.
#:
#: Three genomes, all *C. albicans*, all divergent wild isolates whose
#: assemblies are themselves inferred. Not shipped as a default and not keyed
#: for lookup: the entries sit here as measurements with their genomes named,
#: so that a caller reaching for a number sees which population it came from.
MEASURED_P_TRANS_ON_UNRESOLVED_PAIRS: dict[str, dict[str, float]] = {
    "Candida albicans": {
        "NCYC 4144": 0.3808,
        "NCYC 4145": 0.3897,
        "NCYC 4146": 0.3795,
    },
}


def p_trans_unresolved_for(species: str | None) -> float | None:
    """The measured trans asymptote for ``species``, or ``None``.

    ``None`` means no genome of this species has been measured here, and
    the caller must either run ``mycoamr calibrate`` or decide knowingly
    to fall back on :data:`DEFAULT_P_TRANS_UNRESOLVED`, which every
    measurement so far contradicts. Returning ``None`` rather than 0.5 is
    the point: a caller that wants the published assumption should have
    to name it.
    """
    if species is None:
        return None
    return MEASURED_P_TRANS_UNRESOLVED.get(species)

#: Per-step block-switch probability in :func:`p_trans_unresolved_at`:
#: P(the reference-matching haplotype switches) per heterozygous-site
#: interval, so a pair ``k`` het-site steps apart is trans with
#: probability ``0.5 * (1 - (1 - 2q)**k)`` (times an optional per-bp
#: survival factor). Measured genome-wide by read-backed phasing of
#: adjacent het pairs in the four BAM-retained isolates
#: (``examples/measure_trans_prior.py``; counts in
#: ``data/validation/trans_prior/``): the step-only fit on same-coding-
#: gene pairs — the population buffering applies it to — gives
#: q = 0.0271 over 46,641 resolved pairs (trans fraction 0.041 at
#: steps=1 rising to 0.15 at steps=8); the genome-wide fit is
#: q = 0.0375 over 872,382 pairs. A per-bp switch component fitted
#: jointly is weak within the ≤600 bp short-read reach (same-gene
#: both-model q = 0.024, block ≈ 13 kb; ΔAIC ≈ 6) and is off by default
#: here because it extrapolates strongly beyond the measured range —
#: long reads (``docs/LONGREAD_VALIDATION_PLAN.md``) are the measurement
#: that can turn it on.
DEFAULT_TRANS_SWITCH_Q = 0.0271

#: Separation range over which the shipped :data:`DEFAULT_TRANS_SWITCH_Q`
#: step model was directly measured (read-backed resolved cis/trans
#: verdicts; ``examples/measure_trans_prior.py`` counts in
#: ``data/validation/trans_prior/`` for the short-read isolates, and the
#: long-read SC5314 pilot in ``data/validation/longread/`` assessed in
#: ``data/validation/buffering_calibration.json`` under
#: ``longread_trans_prior``). Within this range the prior is a
#: measurement; beyond it, :func:`buffering_estimates` still applies the
#: model (the 0.5 asymptote is the independence limit) but flags the
#: estimate as extrapolating, so no caller silently reads an
#: extrapolation as a measurement. Same-gene partners — the only pairs
#: buffering consumes — sit well inside the long-read range.
DEFAULT_TRANS_MEASURED_MAX_DISTANCE_BP = 600
DEFAULT_TRANS_MEASURED_MAX_STEPS = 8


class _LOHProbabilities(Protocol):
    """Anything that can report P(LOH) at a position (e.g. ``HMMReport``)."""

    def loh_probability(self, chrom: str, pos: int) -> float | None:
        ...


def _validate_probability(name: str, value: float) -> float:
    if (
        isinstance(value, bool)
        or not isinstance(value, (int, float))
        or not math.isfinite(value)
        or not 0.0 <= value <= 1.0
    ):
        raise ValueError(f"{name} must be a probability in [0, 1], got {value!r}")
    return float(value)


def _validate_priors(
    priors: tuple[float, float, float],
) -> tuple[float, float, float]:
    if len(priors) != 3:
        raise ValueError(f"priors must have 3 components, got {len(priors)}")
    if any(p < 0.0 or not math.isfinite(p) for p in priors):
        raise ValueError(f"priors must be finite and non-negative, got {priors}")
    # fsum: exactly rounded on every supported version, unlike the
    # builtin, whose float summation changed in CPython 3.12. Priors
    # are normalised more than once on the way to a report.
    total = math.fsum(priors)
    if total <= 0.0:
        raise ValueError("priors must sum to a positive value")
    return tuple(p / total for p in priors)  # type: ignore[return-value]


def _p_loh_at(loh: object, chrom: str, pos: int) -> float | None:
    """Resolve an LOH source (report, callable, constant, or None) at a locus."""
    if loh is None:
        return None
    if isinstance(loh, (int, float)) and not isinstance(loh, bool):
        return _validate_probability("p_loh", float(loh))
    probability = getattr(loh, "loh_probability", None)
    if callable(probability):
        value = probability(chrom, pos)
        return None if value is None else _validate_probability("p_loh", value)
    if callable(loh):
        value = loh(chrom, pos)
        return None if value is None else _validate_probability("p_loh", value)
    raise TypeError(
        "loh must be None, a probability, a callable (chrom, pos) -> float | None, "
        f"or an object with loh_probability(chrom, pos); got {type(loh).__name__}"
    )


def joint_genotype_posterior(
    posterior: ZygosityPosterior | None,
    p_loh: float | None,
    *,
    priors: tuple[float, float, float] = DEFAULT_PRIORS,
    loh_residual_het: float = DEFAULT_LOH_RESIDUAL_HET,
    ploidy: int = 2,
) -> ZygosityPosterior | None:
    """Re-weight a genotype posterior by the probability the locus is in LOH.

    The posterior's likelihoods are recovered as posterior/prior, then
    combined with the LOH-mixture prior
    ``(1 - p_loh) * priors + p_loh * P(genotype | LOH)`` where
    ``P(genotype | LOH)`` allocates a heterozygous site equally to AA and
    aa (either haplotype may be the duplicated one) plus
    ``loh_residual_het`` of residual heterozygosity.

    Args:
        posterior: from :func:`mycoamr.zygosity.posterior_from_counts` or
            :func:`mycoamr.zygosity.posterior_for_variant`.
        p_loh: P(LOH) at the locus, e.g. from
            :meth:`mycoamr.zygosity.hmm.HMMReport.loh_probability`.
            ``None`` (LOH not assessed) returns the posterior unchanged.
        priors: the priors ``posterior`` was computed with. Must match;
            see the module docstring.
        loh_residual_het: P(Aa | LOH) before mixing. In [0, 1).
        ploidy: below 2 the question does not arise and ``None`` is returned.

    Returns:
        The joint posterior, or ``None`` when there is no posterior to
        re-weight or the genome is haploid.
    """
    if ploidy < 2 or posterior is None:
        return None
    if p_loh is None:
        return posterior
    p = _validate_probability("p_loh", p_loh)
    eps = _validate_probability("loh_residual_het", loh_residual_het)
    if eps >= 1.0:
        raise ValueError(f"loh_residual_het must be < 1, got {eps}")
    pi = _validate_priors(priors)
    # Genotype distribution given LOH: a heterozygous site's duplicated
    # haplotype is the reference or the alternate with equal probability.
    given_loh = (
        (1.0 - eps) * (pi[0] + pi[1] / 2.0),
        eps,
        (1.0 - eps) * (pi[2] + pi[1] / 2.0),
    )
    effective = tuple((1.0 - p) * base + p * loh for base, loh in zip(pi, given_loh, strict=True))
    components = posterior.as_tuple()
    weights: list[float] = []
    for post, base, eff in zip(components, pi, effective, strict=True):
        if base == 0.0:
            if post > 0.0:
                raise ValueError(
                    "posterior has mass where priors assign zero probability; "
                    "pass the priors the posterior was computed with"
                )
            weights.append(0.0)
        else:
            # likelihood ∝ posterior / prior; joint ∝ likelihood * effective prior
            weights.append(post * eff / base)
    # fsum here too: these weights are a product of posteriors and
    # priors, so the summation error is the one most likely to matter.
    total = math.fsum(weights)
    if total <= 0.0:
        raise ValueError("joint genotype weights sum to zero; priors and posterior disagree")
    return ZygosityPosterior(*(w / total for w in weights))


def p_trans_given_phase(
    phase: Phase,
    *,
    p_trans_unresolved: float = DEFAULT_P_TRANS_UNRESOLVED,
) -> float:
    """P(partner is on the opposite haplotype | both heterozygous), by phase."""
    if phase is Phase.TRANS:
        return 1.0
    if phase is Phase.CIS:
        return 0.0
    return _validate_probability("p_trans_unresolved", p_trans_unresolved)


def p_trans_unresolved_at(
    distance_bp: int | float | None = None,
    steps: int | None = None,
    *,
    asymptote: float = DEFAULT_P_TRANS_UNRESOLVED,
    q: float = DEFAULT_TRANS_SWITCH_Q,
    block_bp: float | None = None,
) -> float:
    """P(trans | both heterozygous, phase unresolved) at a separation.

    Reference-matching block-switch model: the pair is trans iff an odd
    number of switches falls between the sites. Switches survive
    independently per het-site step (factor ``1 - 2q`` per step) and,
    when ``block_bp`` is given, per base pair (Poisson factor
    ``exp(-2d/block_bp)``), so

        P(trans) = asymptote * (1 - (1 - 2q)**steps * exp(-2d/block_bp))

    ``steps`` is the number of heterozygous-site intervals between the
    variants (1 = adjacent het sites, i.e. no het site between them);
    ``distance_bp`` alone only enters through the optional per-bp term.
    With neither steps nor a per-bp block supplied this is the flat
    ``asymptote`` — the pre-measurement behaviour, kept for callers that
    cannot count steps. Adjacent sites (steps=1, no per-bp term) give
    ``asymptote * 2q`` ≈ 0.027 at the defaults, against 0.5 flat.
    """
    asym = _validate_probability("p_trans_unresolved", asymptote)
    switch_q = _validate_probability("trans_q", q)
    if switch_q > 0.5:
        raise ValueError(f"trans_q must be in [0, 0.5], got {q!r}")
    if block_bp is not None and (
        isinstance(block_bp, bool)
        or not isinstance(block_bp, (int, float))
        or not math.isfinite(block_bp)
        or block_bp <= 0
    ):
        raise ValueError(f"trans_block_bp must be positive, got {block_bp!r}")
    if steps is not None and steps < 0:
        raise ValueError(f"steps must be >= 0, got {steps!r}")
    if distance_bp is not None and distance_bp < 0:
        raise ValueError(f"distance_bp must be >= 0, got {distance_bp!r}")
    if steps is None and block_bp is None:
        return asym
    survival = 1.0
    if steps is not None:
        survival *= (1.0 - 2.0 * switch_q) ** steps
    if block_bp is not None:
        survival *= math.exp(
            -2.0 * float(distance_bp or 0) / float(block_bp)
        )
    return asym * (1.0 - survival)


@dataclass(frozen=True)
class BufferingPartner:
    """One other variant in the same gene that could remove the wild-type copy.

    ``het_probability`` is the partner's LOH-updated P(heterozygous);
    ``p_trans_given_het`` is P(on the opposite haplotype | heterozygous),
    from :func:`p_trans_given_phase` or :func:`p_trans_unresolved_at`.
    Their product is the probability this partner alone leaves no
    wild-type copy. ``distance_bp``/``het_steps`` record the separation
    the modelled probability came from, when there was one.
    """

    het_probability: float
    p_trans_given_het: float
    phase: Phase | None = None
    distance_bp: int | None = None
    het_steps: int | None = None

    def __post_init__(self) -> None:
        _validate_probability("het_probability", self.het_probability)
        _validate_probability("p_trans_given_het", self.p_trans_given_het)
        if self.distance_bp is not None and self.distance_bp < 0:
            raise ValueError(f"distance_bp must be >= 0, got {self.distance_bp!r}")
        if self.het_steps is not None and self.het_steps < 0:
            raise ValueError(f"het_steps must be >= 0, got {self.het_steps!r}")

    @property
    def removes_wild_type_probability(self) -> float:
        return self.het_probability * self.p_trans_given_het


def partner_from_phase(
    het_probability: float,
    phase: Phase | None,
    *,
    p_trans_unresolved: float = DEFAULT_P_TRANS_UNRESOLVED,
    distance_bp: int | None = None,
    het_steps: int | None = None,
    trans_q: float | None = DEFAULT_TRANS_SWITCH_Q,
    trans_block_bp: float | None = None,
) -> BufferingPartner:
    """Build a partner from a phase classification (None = phase unknown).

    Resolved cis/trans ignore the separation arguments. Unresolved
    phase uses :func:`p_trans_unresolved_at` with ``p_trans_unresolved``
    as the asymptote: pass ``het_steps`` (from the isolate's het-site
    positions) for the measured model, or nothing for the flat prior.
    ``trans_q=None`` selects the flat prior explicitly (the measured
    model switched off), whatever separation was supplied.
    """
    if phase is None or phase in (Phase.UNRESOLVED, Phase.DIFFERENT_PHASE_SETS):
        if trans_q is None and trans_block_bp is None:
            p_trans = _validate_probability(
                "p_trans_unresolved", p_trans_unresolved
            )
        else:
            p_trans = p_trans_unresolved_at(
                distance_bp,
                het_steps if trans_q is not None else None,
                asymptote=p_trans_unresolved,
                q=trans_q if trans_q is not None else 0.0,
                block_bp=trans_block_bp,
            )
    else:
        p_trans = p_trans_given_phase(phase, p_trans_unresolved=p_trans_unresolved)
    return BufferingPartner(
        het_probability=het_probability,
        p_trans_given_het=p_trans,
        phase=phase,
        distance_bp=distance_bp,
        het_steps=het_steps,
    )


@dataclass(frozen=True)
class BufferingEstimate:
    """P(no wild-type copy remains) for one variant, with its components.

    ``probability`` is ``hom_alt_component + trans_component``: the variant
    is homozygous-alt, or heterozygous with at least one partner variant in
    the same gene on the opposite haplotype. ``None`` when it cannot be
    computed (no measured counts, or haploid) — missing, never invented.
    ``genotype`` is the LOH-updated posterior the components came from.
    """

    probability: float | None
    genotype: ZygosityPosterior | None = None
    p_loh: float | None = None
    hom_alt_component: float | None = None
    trans_component: float | None = None
    #: The dosage posterior this estimate came from, when the caller supplied
    #: one instead of a three-state posterior. ``genotype`` stays ``None`` in
    #: that case: a dosage posterior over 4 copies does not collapse to
    #: AA/Aa/aa without discarding the dosage, which is the whole point of
    #: having passed it.
    dosage: DosagePosterior | None = None
    partners: tuple[BufferingPartner, ...] = field(default_factory=tuple)
    caveats: tuple[str, ...] = field(default_factory=tuple)

    @property
    def loh_assessed(self) -> bool:
        """Whether an LOH posterior informed this estimate (vs genotype-only)."""
        return self.p_loh is not None

    @property
    def buffered_probability(self) -> float | None:
        """P(at least one wild-type copy remains) = 1 - probability."""
        return None if self.probability is None else 1.0 - self.probability

    def as_dict(self) -> dict[str, object]:
        return {
            "p_no_wild_type_copy": self.probability,
            "p_hom_alt": self.hom_alt_component,
            "p_trans_unbuffered": self.trans_component,
            "p_loh": self.p_loh,
            "loh_assessed": self.loh_assessed,
            "genotype_posterior": (
                None if self.genotype is None else self.genotype.as_dict()
            ),
            "n_partners": len(self.partners),
            "caveats": list(self.caveats),
        }


@dataclass(frozen=True)
class BufferingSummary:
    """Expected unbuffered count for a set of variants, with completeness.

    ``expected_unbuffered`` is the sum of per-variant probabilities and is
    ``None`` unless every variant was assessed: a partial sum reported as a
    total would understate the isolate. ``assessed_expected`` is the sum
    over assessed variants only, for readers who need the assessed subset.
    """

    expected_unbuffered: float | None
    assessed_expected: float
    n_variants: int
    n_assessed: int

    @property
    def complete(self) -> bool:
        return self.n_assessed == self.n_variants


def summarise_buffering(
    estimates: Iterable[BufferingEstimate],
) -> BufferingSummary:
    """Sum per-variant P(no wild-type copy) into an expected unbuffered count."""
    items = list(estimates)
    assessed = [e.probability for e in items if e.probability is not None]
    total = sum(assessed)
    return BufferingSummary(
        expected_unbuffered=total if len(assessed) == len(items) else None,
        assessed_expected=total,
        n_variants=len(items),
        n_assessed=len(assessed),
    )


def _dosage_components(
    posterior: DosagePosterior,
) -> tuple[float, float, float, float, int]:
    """Split a dosage posterior by whether a wild-type copy remains.

    Returns ``(no_wild_type, single_wild_type, multi_wild_type, off_model,
    max_copies)``:

    * ``no_wild_type`` -- mass on states where every copy carries the variant,
      the dosage analogue of ``hom_alt``. This is P(no wild-type copy) before
      any partner is considered.
    * ``single_wild_type`` -- mass on states with exactly one wild-type copy
      left, such as ``1/2`` at two copies, ``3/4`` at four or ``7/8`` at
      eight. One partner variant in trans removes one wild-type copy, so this
      is the only mass the partner term can clear, and it is the exact
      analogue of ``het`` in the diploid path.
    * ``multi_wild_type`` -- mass on states with two or more wild-type copies,
      such as ``1/4``. A partner variant sits on one copy and so cannot clear
      these, and the model does not know which copy any partner occupies, so
      the partner term is not applied to them. Reported separately rather than
      pooled with ``single_wild_type``, which would overstate what a partner
      can do.
    * ``off_model`` -- mass on subclonal states, which describe a mixed
      population rather than a copy count and so answer a different question.
      It is reported, never folded into any of the above.
    * ``max_copies`` -- the largest copy number the posterior ranges over, so
      the caller can tell a diploid posterior from an amplified one.

    A state whose representations disagree about how many wild-type copies
    survive is counted on the conservative side -- the one that leaves more
    wild type standing -- since the estimate should not claim the wild type is
    gone, or removable, on a state where it may be neither.
    """
    no_wild_type = 0.0
    single_wild_type = 0.0
    multi_wild_type = 0.0
    off_model = 0.0
    max_copies = 0
    for state in posterior.states:
        p = posterior.probability(state.label)
        reps = state.representations
        if state.kind != "dosage" or not reps:
            off_model += p
            continue
        max_copies = max(max_copies, *(n for n, _ in reps))
        surviving = [total - alt for total, alt in reps]
        if all(n == 0 for n in surviving):
            no_wild_type += p
        elif all(alt == 0 for _, alt in reps):
            pass  # no variant copy at all; neither buffered nor unbuffered
        elif all(n == 1 for n in surviving):
            single_wild_type += p
        else:
            multi_wild_type += p
    return no_wild_type, single_wild_type, multi_wild_type, off_model, max_copies


def p_no_wild_type_copy(
    posterior: ZygosityPosterior | DosagePosterior | None,
    p_loh: float | None = None,
    *,
    partners: tuple[BufferingPartner, ...] = (),
    priors: tuple[float, float, float] = DEFAULT_PRIORS,
    loh_residual_het: float = DEFAULT_LOH_RESIDUAL_HET,
    ploidy: int = 2,
) -> BufferingEstimate:
    """Joint P(no wild-type copy) from a genotype posterior, LOH and partners.

    Args:
        posterior: per-variant posterior (see :func:`joint_genotype_posterior`),
            or a :class:`DosagePosterior` from
            :func:`posterior_from_counts_extended` for a locus whose copy
            number is not two. A dosage posterior is read by copy count: the
            estimate is the mass on states where every copy carries the
            variant, plus the partner term over states where at least one
            wild-type copy remains. Its LOH update is diploid-specific and is
            not applied above two copies -- see the caveats on the result.
        p_loh: P(LOH) at the locus, or ``None`` for genotype-only.
        partners: other variants in the same gene, as
            :class:`BufferingPartner` (their heterozygous probabilities
            should already be LOH-updated at their own loci).
        priors, loh_residual_het, ploidy: as in
            :func:`joint_genotype_posterior`.
    """
    caveats: list[str] = []
    if ploidy < 2:
        return BufferingEstimate(
            probability=None,
            p_loh=p_loh,
            partners=tuple(partners),
            caveats=(
                (
                    f"ploidy is {ploidy}; a haploid genome has no second copy "
                    "to buffer with, so P(no wild-type copy) is not defined"
                ),
            ),
        )
    if posterior is None:
        return BufferingEstimate(
            probability=None,
            p_loh=p_loh,
            partners=tuple(partners),
            caveats=(
                (
                    "no measured read counts, so no genotype posterior exists; "
                    "the probability is missing rather than the prior"
                ),
            ),
        )
    if isinstance(posterior, DosagePosterior):
        no_wt, single_wt, multi_wt, off_model, max_copies = _dosage_components(posterior)
        survival = 1.0
        for partner in partners:
            survival *= 1.0 - partner.removes_wild_type_probability
        # only the mass with exactly one wild-type copy can be cleared by
        # partners: a partner variant occupies one copy, and which copy it
        # occupies is not known, so states holding two or more wild-type
        # copies keep them.
        trans_component = single_wt * (1.0 - survival)
        if partners and multi_wt > 1e-9:
            caveats.append(
                f"{multi_wt:.3f} of the mass sits on states with more than one "
                "wild-type copy, which a partner variant cannot clear on its "
                "own; the partner term is applied only to the mass with a "
                "single wild-type copy remaining"
            )
        if off_model > 1e-9:
            caveats.append(
                f"{off_model:.3f} of the posterior mass sits on subclonal "
                "states, which describe a mixed population rather than a copy "
                "count; that mass is excluded from this estimate rather than "
                "assigned to a dosage"
            )
        if max_copies >= HIGH_COPY_CAVEAT_THRESHOLD:
            caveats.append(
                f"copy number reaches {max_copies}, at or above "
                f"{HIGH_COPY_CAVEAT_THRESHOLD}, where this posterior is "
                "outside the regime it was validated in: on synthetic counts "
                "it scores 0.837 at copy numbers 10 and 12 against 0.955 in "
                "the registered regime, and supplied-copy-number calibration "
                "tops out at 0.564 at eight overdispersed copies. The value "
                "is indicative; copy-number uncertainty is not marginalised "
                "over and a dedicated copy-number caller should be preferred"
            )
        if p_loh is not None and max_copies > 2:
            caveats.append(
                f"LOH not applied: the locus carries up to {max_copies} copies "
                "and the LOH model describes one haplotype replacing the other "
                "in a diploid, not the tandem amplification that produces these "
                "states; p_loh is recorded but did not re-weight the posterior"
            )
        elif p_loh is None:
            caveats.append(
                "LOH not assessed at this locus; estimate uses the genotype "
                "posterior without an LOH update"
            )
        if partners and any(
            p.phase in (Phase.UNRESOLVED, Phase.DIFFERENT_PHASE_SETS, None) for p in partners
        ):
            caveats.append(
                "phase unresolved for at least one partner variant; its trans "
                "probability is modelled from het-site steps/distance where "
                "supplied (flat asymptote otherwise), so the estimate sits "
                "between the cis and trans extremes; the asymptote is "
                "genome-specific and the 0.5 default is contradicted by every "
                "genome measured so far, so run `mycoamr calibrate` on this "
                "genome, or pass a measured value, rather than relying on it"
            )
        return BufferingEstimate(
            probability=no_wt + trans_component,
            dosage=posterior,
            p_loh=p_loh,
            hom_alt_component=no_wt,
            trans_component=trans_component,
            partners=tuple(partners),
            caveats=tuple(caveats),
        )
    joint = joint_genotype_posterior(
        posterior,
        p_loh,
        priors=priors,
        loh_residual_het=loh_residual_het,
        ploidy=ploidy,
    )
    assert joint is not None  # ploidy >= 2 and posterior present, above
    if p_loh is None:
        caveats.append(
            "LOH not assessed at this locus; estimate uses the genotype "
            "posterior without an LOH update"
        )
    survival = 1.0
    for partner in partners:
        survival *= 1.0 - partner.removes_wild_type_probability
    trans_component = joint.het * (1.0 - survival)
    if partners and any(p.phase in (Phase.UNRESOLVED, Phase.DIFFERENT_PHASE_SETS, None) for p in partners):
        caveats.append(
            "phase unresolved for at least one partner variant; its trans "
            "probability is modelled from het-site steps/distance where "
            "supplied (flat asymptote otherwise), so the estimate sits "
            "between the cis and trans extremes"
        )
    probability = joint.hom_alt + trans_component
    return BufferingEstimate(
        probability=probability,
        genotype=joint,
        p_loh=p_loh,
        hom_alt_component=joint.hom_alt,
        trans_component=trans_component,
        partners=tuple(partners),
        caveats=tuple(caveats),
    )


def estimate_for_variant(
    variant: object,
    loh: object = None,
    *,
    partners: tuple[BufferingPartner, ...] = (),
    priors: tuple[float, float, float] = DEFAULT_PRIORS,
    error_rate: float = DEFAULT_ERROR_RATE,
    concentration: float = DEFAULT_CONCENTRATION,
    loh_residual_het: float = DEFAULT_LOH_RESIDUAL_HET,
    ploidy: int = 2,
) -> BufferingEstimate:
    """P(no wild-type copy) for one parsed variant.

    ``loh`` may be an ``HMMReport`` (anything with ``loh_probability``), a
    callable ``(chrom, pos) -> float | None``, a constant probability, or
    ``None``. The variant is duck-typed like
    :func:`mycoamr.zygosity.posterior.posterior_for_variant`; a variant
    without measured counts yields ``probability=None``.
    """
    posterior = posterior_for_variant(
        variant, priors=priors, error_rate=error_rate, concentration=concentration
    )
    chrom = getattr(variant, "chrom", "")
    pos = getattr(variant, "pos", 0)
    p_loh = _p_loh_at(loh, str(chrom), int(pos))
    return p_no_wild_type_copy(
        posterior,
        p_loh,
        partners=partners,
        priors=priors,
        loh_residual_het=loh_residual_het,
        ploidy=ploidy,
    )


def _gene_of(call: object) -> str:
    gene = getattr(call, "canonical_gene", "") or ""
    if not gene:
        inner = getattr(call, "call", None)
        gene = getattr(inner, "gene", "") if inner is not None else ""
    return str(gene).upper()


def _variant_of(call: object) -> object:
    variant = getattr(call, "variant", None)
    return variant if variant is not None else call


def call_key(call: object) -> tuple[str, int, str, str]:
    """Stable key for a call: (chrom, pos, gene, mutation)."""
    variant = _variant_of(call)
    inner = getattr(call, "call", None)
    mutation = (
        str(getattr(inner, "mutation", ""))
        if inner is not None
        else str(getattr(call, "mutation", ""))
    )
    return (
        str(getattr(variant, "chrom", "")),
        int(getattr(variant, "pos", 0) or 0),
        _gene_of(call),
        mutation,
    )


def buffering_estimates(
    calls: Iterable[object],
    loh: object = None,
    *,
    partner_calls: Iterable[object] | None = None,
    priors: tuple[float, float, float] = DEFAULT_PRIORS,
    error_rate: float = DEFAULT_ERROR_RATE,
    concentration: float = DEFAULT_CONCENTRATION,
    loh_residual_het: float = DEFAULT_LOH_RESIDUAL_HET,
    p_trans_unresolved: float = DEFAULT_P_TRANS_UNRESOLVED,
    trans_q: float | None = DEFAULT_TRANS_SWITCH_Q,
    trans_block_bp: float | None = None,
    het_positions: Mapping[str, Sequence[int]] | None = None,
    ploidy: int = 2,
) -> list[BufferingEstimate]:
    """P(no wild-type copy) for each call, gene-aware.

    Args:
        calls: annotated calls (objects with ``variant``, and ideally
            ``canonical_gene`` and ``call.gene``/``call.mutation``), e.g.
            the resistance-directed subset of an annotation. One estimate
            is returned per call, in order.
        loh: as in :func:`estimate_for_variant`.
        partner_calls: calls whose heterozygous variants in the same gene
            can remove the wild-type copy. Defaults to ``calls`` itself.
            Pass the full annotation here so a novel (unmatched) partner
            variant still counts: whether a wild-type copy remains is a
            property of the gene, not of the database.
        priors, error_rate, concentration, loh_residual_het, ploidy: as in
            :func:`estimate_for_variant`.
        p_trans_unresolved: asymptote of the trans probability where
            phase is unresolved or in different phase sets.
        trans_q / trans_block_bp: block-switch model parameters for
            that probability (see :func:`p_trans_unresolved_at`);
            ``trans_q=None`` (with no block) restores the flat asymptote.
        het_positions: sorted heterozygous-site positions per
            chromosome for this isolate (all het sites in the VCF, not
            only annotated calls). When supplied, an unresolved
            partner's steps are counted from it — the number of het
            sites strictly between focal and partner, plus one — and
            the measured model replaces the flat asymptote. When
            ``None``, unresolved partners ride on the flat asymptote.
            Partners beyond the measured range
            (:data:`DEFAULT_TRANS_MEASURED_MAX_DISTANCE_BP` bp /
            :data:`DEFAULT_TRANS_MEASURED_MAX_STEPS` het steps) keep the
            modelled probability but the estimate carries an explicit
            extrapolation caveat.

    Partner phase is taken pairwise from the VCF genotypes via
    :func:`mycoamr.zygosity.phase.phase_of`; partners whose own genotype
    posterior is missing contribute nothing and are named in the focal
    estimate's caveats, because silently dropping them would read as
    evidence they are homozygous.
    """
    # Fail fast on model parameters, even if no partner ends up needing them.
    if trans_q is not None or trans_block_bp is not None:
        p_trans_unresolved_at(
            None,
            1,
            asymptote=p_trans_unresolved,
            q=trans_q if trans_q is not None else 0.0,
            block_bp=trans_block_bp,
        )
    else:
        _validate_probability("p_trans_unresolved", p_trans_unresolved)
    targets = list(calls)
    pool = list(partner_calls) if partner_calls is not None else targets

    # LOH-updated genotype posterior per pool variant, computed once.
    joint_by_id: dict[int, ZygosityPosterior | None] = {}
    for item in pool:
        variant = _variant_of(item)
        posterior = posterior_for_variant(
            variant, priors=priors, error_rate=error_rate, concentration=concentration
        )
        p_loh = _p_loh_at(
            loh,
            str(getattr(variant, "chrom", "")),
            int(getattr(variant, "pos", 0) or 0),
        )
        joint_by_id[id(item)] = joint_genotype_posterior(
            posterior,
            p_loh,
            priors=priors,
            loh_residual_het=loh_residual_het,
            ploidy=ploidy,
        )

    by_gene: dict[str, list[object]] = {}
    for item in pool:
        by_gene.setdefault(_gene_of(item), []).append(item)

    estimates: list[BufferingEstimate] = []
    for call in targets:
        variant = _variant_of(call)
        posterior = posterior_for_variant(
            variant, priors=priors, error_rate=error_rate, concentration=concentration
        )
        p_loh = _p_loh_at(
            loh,
            str(getattr(variant, "chrom", "")),
            int(getattr(variant, "pos", 0) or 0),
        )
        partners: list[BufferingPartner] = []
        missing_partners = 0
        extrapolated_partners = 0
        for other in by_gene.get(_gene_of(call), ()):
            if other is call:
                continue
            joint_other = joint_by_id.get(id(other))
            if joint_other is None:
                missing_partners += 1
                continue
            other_variant = _variant_of(other)
            phase = phase_of(
                getattr(variant, "genotype", None),
                getattr(other_variant, "genotype", None),
            )
            distance_bp: int | None = None
            het_steps: int | None = None
            if str(getattr(variant, "chrom", "")) == str(
                getattr(other_variant, "chrom", "")
            ):
                focal_pos = int(getattr(variant, "pos", 0) or 0)
                other_pos = int(getattr(other_variant, "pos", 0) or 0)
                distance_bp = abs(other_pos - focal_pos)
                if het_positions is not None:
                    positions = het_positions.get(str(getattr(variant, "chrom", "")))
                    if positions:
                        lo, hi = min(focal_pos, other_pos), max(focal_pos, other_pos)
                        between = bisect_left(positions, hi) - bisect_right(
                            positions, lo
                        )
                        het_steps = max(0, between) + 1
            partners.append(
                partner_from_phase(
                    joint_other.het,
                    phase,
                    p_trans_unresolved=p_trans_unresolved,
                    distance_bp=distance_bp,
                    het_steps=het_steps,
                    trans_q=trans_q,
                    trans_block_bp=trans_block_bp,
                )
            )
            # The measured step model is only a measurement inside the
            # separation range it was fit on (see the constants' comment);
            # beyond it the same formula is an extrapolation toward the
            # 0.5 asymptote and the estimate must say so.
            if (
                (trans_q is not None or trans_block_bp is not None)
                and phase in (None, Phase.UNRESOLVED, Phase.DIFFERENT_PHASE_SETS)
                and (
                    (
                        distance_bp is not None
                        and distance_bp > DEFAULT_TRANS_MEASURED_MAX_DISTANCE_BP
                    )
                    or (
                        het_steps is not None
                        and het_steps > DEFAULT_TRANS_MEASURED_MAX_STEPS
                    )
                )
            ):
                extrapolated_partners += 1
        estimate = p_no_wild_type_copy(
            posterior,
            p_loh,
            partners=tuple(partners),
            priors=priors,
            loh_residual_het=loh_residual_het,
            ploidy=ploidy,
        )
        if missing_partners:
            estimate = replace(
                estimate,
                caveats=(
                    *estimate.caveats,
                    (
                        f"{missing_partners} same-gene partner variant(s) had no "
                        "genotype posterior and contribute nothing to the trans "
                        "component"
                    ),
                ),
            )
        if extrapolated_partners:
            estimate = replace(
                estimate,
                caveats=(
                    *estimate.caveats,
                    (
                        f"{extrapolated_partners} unresolved same-gene partner "
                        "variant(s) lie beyond the trans-prior measured range "
                        f"(≤{DEFAULT_TRANS_MEASURED_MAX_DISTANCE_BP} bp, "
                        f"≤{DEFAULT_TRANS_MEASURED_MAX_STEPS} het steps), so their "
                        "trans probability extrapolates the measured step model "
                        "toward the 0.5 asymptote rather than resting on a "
                        "long-range measurement"
                    ),
                ),
            )
        estimates.append(estimate)
    return estimates


__all__ = [
    "DEFAULT_LOH_RESIDUAL_HET",
    "DEFAULT_P_TRANS_UNRESOLVED",
    "DEFAULT_TRANS_MEASURED_MAX_DISTANCE_BP",
    "DEFAULT_TRANS_MEASURED_MAX_STEPS",
    "DEFAULT_TRANS_SWITCH_Q",
    "BufferingEstimate",
    "BufferingPartner",
    "BufferingSummary",
    "buffering_estimates",
    "call_key",
    "estimate_for_variant",
    "joint_genotype_posterior",
    "p_no_wild_type_copy",
    "p_trans_given_phase",
    "p_trans_unresolved_at",
    "partner_from_phase",
    "summarise_buffering",
]

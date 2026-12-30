"""A coverage-aware hidden Markov model for LOH, with posterior false calls.

The window scan in :mod:`mycoamr.zygosity.loh` is a threshold rule: windows
whose heterozygous count is depleted relative to the genome median are
called, and contiguous depleted windows are merged. It is transparent, but a
single threshold gives no answer to "how much of this call is probably
wrong", and its median can be dragged down by a large tract.

This module states the same question as a two-state model:

- state 0, *buffered*: heterozygous variants occur at the genome's rate;
- state 1, *LOH*: that rate is reduced by ``residual_rate``.

Emission is Poisson, scaled by the fraction of each window that has coverage,
so a partially sequenced window contributes proportionally less evidence
rather than counting as a zero. A geometric prior on tract length keeps
isolated low-count windows from becoming one-window calls. Forward–backward
gives a posterior probability for every window; a tract is called where that
probability passes ``posterior_threshold``.

The useful output is not just the tract list but
:attr:`HMMReport.expected_false_bp`: for every called base, the model's own
probability that the state is wrong, summed. A caller that reports 4 Mb of
LOH and 3 Mb of expected false discovery is telling a different story from
one that reports 4 Mb and 40 kb, and a threshold-only scan cannot say which
it is.

This is a method, not a proof. The Poisson rate is estimated from the data's
upper quartile, which stays in the buffered state as long as less than three
quarters of the genome is LOH; that assumption is stated in the report
rather than hidden. The model is a sensitivity analysis for the cohort, whose
pre-registered LOH endpoint remains the window scan.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from mycoamr.variants.vcf import Variant

from mycoamr.model import Zygosity

DEFAULT_WINDOW = 10_000
#: A tract is expected to run about a megabase; this sets the geometric
#: prior. This is the *assumed* value, kept because the published
#: comparison is defined against it (``examples/loh_tract_length.py``
#: records it as ``assumed_mean_tract``). It is not the fitted value:
#: see :data:`MEASURED_MEAN_TRACT`, and prefer that, or a value fitted on
#: the genome in hand, for real work.
DEFAULT_MEAN_TRACT = 1_000_000
#: Mean tract length selected by the HMM's own marginal likelihood, in
#: six of six held-out folds -- an order of magnitude below the assumed
#: megabase. Fitted on C. albicans; no other species has been fitted, so
#: for another genome fit it rather than assuming this transfers.
MEASURED_MEAN_TRACT = 100_000
#: A true LOH window may retain a little heterozygosity at its edges.
DEFAULT_RESIDUAL_RATE = 0.02
#: Posterior probability needed before a window is called LOH.
DEFAULT_POSTERIOR = 0.8
#: Same floor as the window scan: below this the sample is not a usable
#: heterozygous diploid, whatever the model would say.
MIN_HET_PER_10KB = 5.0


@dataclass(frozen=True)
class HMMCandidate:
    """A run of windows whose posterior probability clears the threshold."""

    chrom: str
    start: int
    end: int
    windows: int
    mean_posterior: float

    @property
    def bp(self) -> int:
        return self.end - self.start


@dataclass
class HMMReport:
    """Posterior LOH inference, with the quantities a reader needs to judge it."""

    species: str
    ploidy: int
    window_size: int = DEFAULT_WINDOW
    usable: bool = False
    refusal: str = ""
    caveat: str = ""
    coverage_checked: bool = False
    lambda_buffered: float | None = None
    lambda_loh: float | None = None
    residual_rate: float = DEFAULT_RESIDUAL_RATE
    mean_tract: int = DEFAULT_MEAN_TRACT
    posterior_threshold: float = DEFAULT_POSTERIOR
    windows_total: int = 0
    windows_informative: int = 0
    #: Model-averaged LOH length: sum of posterior probabilities times length.
    expected_loh_bp: float = 0.0
    #: Length called at the posterior threshold.
    called_bp: int = 0
    #: For called bases, the summed probability of being wrong.
    expected_false_bp: float = 0.0
    candidates: list[HMMCandidate] = field(default_factory=list)
    #: Per-window posterior P(LOH) by contig, in window order. Kept so a
    #: caller can annotate individual variants with the probability the
    #: point estimate throws away; empty when the scan was refused.
    window_posteriors: dict[str, tuple[float, ...]] = field(default_factory=dict)

    def loh_probability(self, chrom: str, pos: int) -> float | None:
        """Posterior P(LOH) for the window containing ``pos``, or ``None``.

        ``None`` when the scan was not usable or the position falls
        outside every scanned contig: unassessed is not assessed-and-zero,
        and conflating them is how a tool reports absence it never
        tested for. Positions are 1-based, as in a VCF.
        """
        if not self.usable:
            return None
        posteriors = self.window_posteriors.get(chrom)
        if not posteriors or pos < 1:
            return None
        index = (pos - 1) // self.window_size
        if index >= len(posteriors):
            return None
        # Forward-backward exponentiation can land a few ulp outside
        # [0, 1]; consumers validate probabilities strictly.
        return min(1.0, max(0.0, posteriors[index]))

    @property
    def summary(self) -> str:
        if not self.usable:
            return f"LOH HMM not assessed: {self.refusal}"
        out = (
            f"{len(self.candidates)} tract(s), {self.called_bp:,} bp at "
            f"posterior >= {self.posterior_threshold:.2f}; expected false "
            f"{self.expected_false_bp:,.0f} bp; model-averaged "
            f"{self.expected_loh_bp:,.0f} bp"
        )
        if self.caveat:
            out += f" ({self.caveat})"
        return out


def _poisson_logpmf(k: int, mean: float) -> float:
    if mean <= 0:
        return 0.0 if k == 0 else -math.inf
    return k * math.log(mean) - mean - math.lgamma(k + 1)


def _logsumexp(values: list[float]) -> float:
    finite = [v for v in values if v != -math.inf]
    if not finite:
        return -math.inf
    top = max(finite)
    return top + math.log(sum(math.exp(v - top) for v in values))


def _window_lengths(contig_lengths: dict[str, int], window: int) -> dict[str, list[int]]:
    out = {}
    for chrom, length in contig_lengths.items():
        if length <= 0:
            continue
        lengths = [window] * (length // window)
        if length % window:
            lengths.append(length % window)
        out[chrom] = lengths
    return out


def _covered_fraction(
    chrom: str,
    start: int,
    end: int,
    covered: dict[str, list[tuple[int, int]]] | None,
) -> float:
    if covered is None:
        return 1.0
    overlap = 0
    for c_start, c_end in covered.get(chrom, ()):
        if c_end <= start:
            continue
        if c_start >= end:
            break
        overlap += max(0, min(end, c_end) - max(start, c_start))
    return min(1.0, overlap / (end - start))


def _tracts(
    chrom: str,
    starts: list[int],
    lengths: list[int],
    posterior: list[float],
    threshold: float,
) -> list[HMMCandidate]:
    out: list[HMMCandidate] = []
    run_start: int | None = None
    run_end = 0
    run_windows = 0
    weight = 0.0
    for start, length, p in zip(starts, lengths, posterior, strict=True):
        if p >= threshold:
            if run_start is None:
                run_start = start
                weight = 0.0
                run_windows = 0
            run_end = start + length
            run_windows += 1
            weight += p * length
        elif run_start is not None:
            bp = run_end - run_start
            out.append(
                HMMCandidate(
                    chrom=chrom,
                    start=run_start,
                    end=run_end,
                    windows=run_windows,
                    mean_posterior=weight / bp,
                )
            )
            run_start = None
    if run_start is not None:
        bp = run_end - run_start
        out.append(
            HMMCandidate(
                chrom=chrom,
                start=run_start,
                end=run_end,
                windows=run_windows,
                mean_posterior=weight / bp,
            )
        )
    return out


def scan_hmm(
    variants: list[Variant],
    species: str,
    contig_lengths: dict[str, int] | None = None,
    ploidy: int = 2,
    window_size: int = DEFAULT_WINDOW,
    covered_regions: dict[str, list[tuple[int, int]]] | None = None,
    mean_tract: int = DEFAULT_MEAN_TRACT,
    residual_rate: float = DEFAULT_RESIDUAL_RATE,
    posterior_threshold: float = DEFAULT_POSTERIOR,
    min_windows: int = 50,
) -> HMMReport:
    """Infer LOH tracts with a two-state Poisson HMM.

    Args:
        variants: genome-wide :class:`mycoamr.variants.Variant` objects.
        species: for the report.
        contig_lengths: chromosome lengths. Required: without them the
            variant-free windows an LOH tract produces cannot be built.
        ploidy: LOH is only meaningful above 1.
        window_size: bases per window.
        covered_regions: per-contig spans known to be sequenced. Without it
            the model runs but cannot distinguish a genuine zero from an
            unsequenced window, and says so in ``caveat``.
        mean_tract: geometric prior mean tract length, in bases.
        residual_rate: expected heterozygous rate in LOH relative to buffered.
        posterior_threshold: per-window posterior needed to call LOH.
        min_windows: refuse below this many windows.

    Returns:
        An :class:`HMMReport`. Check ``usable`` before using ``candidates``.
    """
    report = HMMReport(
        species=species,
        ploidy=ploidy,
        window_size=window_size,
        mean_tract=mean_tract,
        residual_rate=residual_rate,
        posterior_threshold=posterior_threshold,
        coverage_checked=covered_regions is not None,
    )
    if ploidy < 2:
        report.refusal = f"ploidy is {ploidy}; LOH is not defined below 2"
        return report
    if not contig_lengths:
        report.refusal = (
            "contig lengths are required; without them the variant-free "
            "windows a tract produces cannot be built"
        )
        return report
    if not 0.0 <= residual_rate < 1.0:
        report.refusal = f"residual_rate must be in [0, 1), got {residual_rate}"
        return report
    if not 0.0 < posterior_threshold < 1.0:
        report.refusal = (
            f"posterior_threshold must be in (0, 1), got {posterior_threshold}"
        )
        return report

    lengths_by_chrom = _window_lengths(contig_lengths, window_size)
    total_windows = sum(len(v) for v in lengths_by_chrom.values())
    report.windows_total = total_windows
    dynamic_min = max(10, total_windows // 10)
    if total_windows < dynamic_min:
        report.refusal = (
            f"{total_windows} windows, fewer than the {dynamic_min} needed"
        )
        return report

    counts: dict[str, list[int]] = {
        chrom: [0] * len(lengths) for chrom, lengths in lengths_by_chrom.items()
    }
    for variant in variants:
        if variant.zygosity is not Zygosity.HETEROZYGOUS:
            continue
        lengths = lengths_by_chrom.get(variant.chrom)
        if not lengths:
            continue
        index = (variant.pos - 1) // window_size
        if 0 <= index < len(lengths):
            counts[variant.chrom][index] += 1

    covered_fraction: dict[str, list[float]] = {}
    for chrom, lengths in lengths_by_chrom.items():
        fractions = []
        offset = 0
        for length in lengths:
            fractions.append(
                _covered_fraction(
                    chrom, offset, offset + length, covered_regions
                )
            )
            offset += length
        covered_fraction[chrom] = fractions

    informative = [
        (counts[chrom][i], covered_fraction[chrom][i])
        for chrom in lengths_by_chrom
        for i in range(len(lengths_by_chrom[chrom]))
        if covered_fraction[chrom][i] > 0
    ]
    report.windows_informative = len(informative)
    if len(informative) < min_windows:
        report.refusal = (
            f"{len(informative)} covered window(s), fewer than the "
            f"{min_windows} needed"
        )
        return report
    rates = sorted(k / e for k, e in informative)
    upper_quartile = rates[int(0.75 * (len(rates) - 1))]
    min_het = MIN_HET_PER_10KB * window_size / 10_000
    if upper_quartile < min_het:
        report.refusal = (
            f"upper-quartile heterozygosity is {upper_quartile:.1f} per "
            f"{window_size:,} bp, below the {min_het:.1f} needed; this does "
            "not look like a heterozygous diploid"
        )
        return report
    lambda_buffered = upper_quartile
    lambda_loh = residual_rate * lambda_buffered
    report.lambda_buffered = lambda_buffered
    report.lambda_loh = lambda_loh

    p_switch = min(0.5, window_size / max(mean_tract, window_size))
    p_enter = p_exit = p_switch
    log_emit: dict[str, list[tuple[float, float]]] = {}
    for chrom, lengths in lengths_by_chrom.items():
        rows = []
        for i in range(len(lengths)):
            exposure = covered_fraction[chrom][i]
            if exposure == 0:
                rows.append((0.0, 0.0))
                continue
            k = counts[chrom][i]
            rows.append(
                (
                    _poisson_logpmf(k, lambda_buffered * exposure),
                    _poisson_logpmf(k, lambda_loh * exposure),
                )
            )
        log_emit[chrom] = rows

    # Stationary initial distribution for the two-state chain.
    pi_loh = p_enter / (p_enter + p_exit)
    pi = (1 - pi_loh, pi_loh)

    posteriors: dict[str, list[float]] = {}
    full_loglik = 0.0
    for chrom, rows in log_emit.items():
        n = len(rows)
        alpha: list[list[float]] = [[0.0, 0.0] for _ in range(n)]
        alpha[0] = [
            math.log(pi[0]) + rows[0][0],
            math.log(pi[1]) + rows[0][1],
        ]
        for i in range(1, n):
            stay = math.log(1 - p_switch)
            switch = math.log(p_switch)
            alpha[i][0] = rows[i][0] + _logsumexp(
                [alpha[i - 1][0] + stay, alpha[i - 1][1] + switch]
            )
            alpha[i][1] = rows[i][1] + _logsumexp(
                [alpha[i - 1][0] + switch, alpha[i - 1][1] + stay]
            )
        loglik = _logsumexp(alpha[-1])
        full_loglik += loglik
        beta: list[list[float]] = [[0.0, 0.0] for _ in range(n)]
        for i in range(n - 2, -1, -1):
            stay = math.log(1 - p_switch)
            switch = math.log(p_switch)
            beta[i][0] = _logsumexp(
                [
                    stay + rows[i + 1][0] + beta[i + 1][0],
                    switch + rows[i + 1][1] + beta[i + 1][1],
                ]
            )
            beta[i][1] = _logsumexp(
                [
                    switch + rows[i + 1][0] + beta[i + 1][0],
                    stay + rows[i + 1][1] + beta[i + 1][1],
                ]
            )
        posterior = [
            min(1.0, max(0.0, math.exp(alpha[i][1] + beta[i][1] - loglik)))
            for i in range(n)
        ]
        posteriors[chrom] = posterior
        report.window_posteriors[chrom] = tuple(posterior)
        lengths = lengths_by_chrom[chrom]
        starts = []
        offset = 0
        for length in lengths:
            starts.append(offset)
            offset += length
        for cand in _tracts(
            chrom, starts, lengths, posterior, posterior_threshold
        ):
            report.candidates.append(cand)
        report.expected_loh_bp += sum(
            p * length for p, length in zip(posterior, lengths, strict=True)
        )
        for p, length in zip(posterior, lengths, strict=True):
            if p >= posterior_threshold:
                report.called_bp += length
                report.expected_false_bp += (1 - p) * length

    report.candidates.sort(key=lambda c: (c.chrom, c.start))
    report.usable = True
    if covered_regions is None:
        report.caveat = (
            "no coverage supplied: a zero-count window may be unsequenced "
            "rather than LOH"
        )
    if full_loglik == -math.inf:
        report.usable = False
        report.refusal = "the model likelihood is zero under every state"
    return report


__all__ = [
    "DEFAULT_MEAN_TRACT",
    "DEFAULT_POSTERIOR",
    "DEFAULT_RESIDUAL_RATE",
    "DEFAULT_WINDOW",
    "HMMCandidate",
    "HMMReport",
    "scan_hmm",
]

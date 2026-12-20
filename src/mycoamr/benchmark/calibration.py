"""Is the zygosity posterior calibrated, or only confident?

:mod:`mycoamr.zygosity.posterior` returns probabilities, and a
probability is only worth more than a hard call if it means what it
says: sites assigned 0.9 should be that genotype about 90% of the
time. This module measures that claim three ways, because each has a
different blind spot:

- **Synthetic truth grids.** Counts simulated under known genotypes,
  depths and generating processes — including processes the fitted
  model does *not* assume (pure binomial reads, stronger
  overdispersion, a heterozygote biased to 0.35, a 3% error rate).
  Simulating only from the fitted model would be circular: of course
  a well-specified model calibrates under its own assumptions. The
  misspecified scenarios are the ones that show where it breaks.
- **Empirical fits.** The model's defaults (concentration, error
  rate) estimated from real heterozygote/homozygote allele fractions
  by method of moments, so the defaults are measurements rather than
  assertions.
- **Orthogonal callers.** At sites two callers both saw, does the
  posterior computed from one caller's counts assign its mass to the
  genotype the other caller reported? The other caller is a proxy
  for truth, not truth — caller-specific counting differences are
  part of what is being measured — and the results say so.

Metrics are the standard proper scoring rules: multiclass Brier
score and log-loss (lower is better; log-loss punishes confident
errors, which is exactly the failure mode a posterior exists to
avoid), MAP accuracy, and expected calibration error (ECE) of the
MAP confidence from a reliability table.
"""

from __future__ import annotations

import math
import random
import statistics
from collections.abc import Callable, Iterable, Sequence
from typing import Any

from mycoamr.model import Zygosity
from mycoamr.zygosity.posterior import (
    DEFAULT_ERROR_RATE,
    DEFAULT_PRIORS,
    posterior_from_counts,
)
from mycoamr.zygosity.thresholds import DEFAULT as DEFAULT_THRESHOLDS

#: Genotype index order used everywhere here: AA, Aa, aa — the same
#: order as ``ZygosityPosterior.as_tuple()``.
GENOTYPE_INDEX = {
    Zygosity.HOMOZYGOUS_REF: 0,
    Zygosity.HETEROZYGOUS: 1,
    Zygosity.HOMOZYGOUS_ALT: 2,
}
GT_INDEX = {"0/0": 0, "0/1": 1, "1/1": 2}

#: Generating processes for the synthetic grid. ``kappa=None`` means
#: fixed-theta binomial reads (no per-locus overdispersion). Scenarios
#: other than ``well_specified`` deliberately violate the fitted
#: model's assumptions; see the module docstring.
SCENARIOS: dict[str, tuple[tuple[float, float, float], float | None]] = {
    "well_specified": ((0.01, 0.5, 0.99), 20.0),
    "binomial": ((0.01, 0.5, 0.99), None),
    "overdispersed": ((0.01, 0.5, 0.99), 5.0),
    "empirical_ref_bias": ((0.01, 0.46, 0.99), 18.0),
    "biased_het": ((0.01, 0.35, 0.99), 20.0),
    "high_error": ((0.03, 0.5, 0.97), 20.0),
}

DEFAULT_DEPTHS = (10, 30, 60, 100, 200)


# ---------------------------------------------------------------------------
# Synthetic truth
# ---------------------------------------------------------------------------


def simulate_counts(
    scenario: str, depth: int, reps: int, seed: int = 20261214
) -> list[tuple[int, int, int]]:
    """Simulate ``(truth_index, ref_depth, alt_depth)`` rows.

    Genotypes are drawn uniformly over (AA, Aa, aa): a balanced design
    chosen so calibration is measured per genotype rather than
    dominated by whichever genotype a variant file happens to contain
    mostly. The per-locus alt fraction is drawn from the scenario's
    beta distribution (or fixed, for ``binomial``), then reads are
    binomial draws at ``depth``.
    """
    if scenario not in SCENARIOS:
        raise ValueError(
            f"unknown scenario {scenario!r}; available: {sorted(SCENARIOS)}"
        )
    if depth <= 0 or reps <= 0:
        raise ValueError("depth and reps must be positive")
    means, kappa = SCENARIOS[scenario]
    rng = random.Random(seed)
    rows: list[tuple[int, int, int]] = []
    for _ in range(reps):
        truth = rng.randrange(3)
        mean = means[truth]
        if kappa is None:
            theta = mean
        else:
            theta = rng.betavariate(mean * kappa, (1.0 - mean) * kappa)
        alt = sum(1 for _ in range(depth) if rng.random() < theta)
        rows.append((truth, depth - alt, alt))
    return rows


# ---------------------------------------------------------------------------
# Proper scoring rules and reliability
# ---------------------------------------------------------------------------


def brier_score(
    posteriors: Sequence[tuple[float, float, float]], truths: Sequence[int]
) -> float:
    """Multiclass Brier score: mean squared error against the one-hot truth."""
    if len(posteriors) != len(truths) or not truths:
        raise ValueError("posteriors and truths must be non-empty and equal length")
    total = sum(
        sum((p[i] - (1.0 if i == truth else 0.0)) ** 2 for i in range(3))
        for p, truth in zip(posteriors, truths, strict=True)
    )
    return total / len(truths)


def log_loss(
    posteriors: Sequence[tuple[float, float, float]], truths: Sequence[int]
) -> float:
    """Mean -log P(truth genotype). Punishes confident errors heavily."""
    if len(posteriors) != len(truths) or not truths:
        raise ValueError("posteriors and truths must be non-empty and equal length")
    return -sum(
        math.log(max(p[truth], 1e-15))
        for p, truth in zip(posteriors, truths, strict=True)
    ) / len(truths)


def reliability_table(
    posteriors: Sequence[tuple[float, float, float]],
    truths: Sequence[int],
    bin_width: float = 0.05,
) -> list[dict[str, float | int]]:
    """MAP-confidence bins: mean confidence vs empirical accuracy per bin.

    A calibrated posterior has ``accuracy == mean_confidence`` in every
    bin. Bins span [0, 1] in steps of ``bin_width``; empty bins are
    omitted.
    """
    if len(posteriors) != len(truths):
        raise ValueError("posteriors and truths must have equal length")
    n_bins = round(1 / bin_width)
    bins: dict[int, list[float]] = {}
    correct: dict[int, int] = {}
    for posterior, truth in zip(posteriors, truths, strict=True):
        confidence = max(posterior)
        predicted = posterior.index(confidence)
        key = min(int(confidence / bin_width), n_bins - 1)
        bins.setdefault(key, []).append(confidence)
        correct[key] = correct.get(key, 0) + (1 if predicted == truth else 0)
    table: list[dict[str, float | int]] = []
    for key in sorted(bins):
        confidences = bins[key]
        table.append(
            {
                "bin_lo": round(key * bin_width, 4),
                "bin_hi": round((key + 1) * bin_width, 4),
                "n": len(confidences),
                "mean_confidence": sum(confidences) / len(confidences),
                "accuracy": correct[key] / len(confidences),
            }
        )
    return table


def expected_calibration_error(
    table: Sequence[dict[str, float | int]], min_n: int = 1
) -> float:
    """ECE: n-weighted |accuracy - confidence| over reliability bins."""
    total = sum(int(row["n"]) for row in table if int(row["n"]) >= min_n)
    if total == 0:
        return 0.0
    return sum(
        int(row["n"]) * abs(float(row["accuracy"]) - float(row["mean_confidence"]))
        for row in table
        if int(row["n"]) >= min_n
    ) / total


def _binomial_posterior(
    ref_depth: int,
    alt_depth: int,
    *,
    priors: tuple[float, float, float] = DEFAULT_PRIORS,
    error_rate: float = DEFAULT_ERROR_RATE,
) -> tuple[float, float, float]:
    """Plain-binomial competitor: same priors/means, no overdispersion."""
    n = ref_depth + alt_depth
    k = alt_depth
    if n == 0:
        # fsum: exactly rounded on every supported version, unlike the
        # builtin, whose float summation changed in CPython 3.12.
        total = math.fsum(priors)
        return tuple(p / total for p in priors)  # type: ignore[return-value]

    def logpmf(p: float) -> float:
        return (
            math.lgamma(n + 1)
            - math.lgamma(k + 1)
            - math.lgamma(n - k + 1)
            + k * math.log(p)
            + (n - k) * math.log(1.0 - p)
        )

    log_post = [
        logpmf(theta) + math.log(prior)
        for theta, prior in zip(
            (error_rate, 0.5, 1.0 - error_rate), priors, strict=True
        )
    ]
    top = max(log_post)
    scaled = [math.exp(v - top) for v in log_post]
    total = sum(scaled)
    return tuple(v / total for v in scaled)  # type: ignore[return-value]


def _score(
    posteriors: list[tuple[float, float, float]], truths: list[int]
) -> dict[str, float]:
    correct = sum(
        1
        for p, truth in zip(posteriors, truths, strict=True)
        if p.index(max(p)) == truth
    )
    table = reliability_table(posteriors, truths)
    return {
        "accuracy": correct / len(truths),
        "brier": brier_score(posteriors, truths),
        "log_loss": log_loss(posteriors, truths),
        "ece": expected_calibration_error(table),
    }


def run_synthetic_grid(
    *,
    depths: Sequence[int] = DEFAULT_DEPTHS,
    reps: int = 2000,
    scenarios: Sequence[str] = tuple(SCENARIOS),
    seed: int = 20261214,
) -> dict[str, Any]:
    """Score posterior vs binomial vs thresholds on the synthetic grid.

    Returns per-scenario/per-depth metrics plus the pooled reliability
    table per scenario (beta-binomial model). Deterministic for a
    given ``seed``.
    """
    results: dict[str, Any] = {}
    for scenario in scenarios:
        scenario_rows: dict[str, Any] = {}
        pooled_posteriors: list[tuple[float, float, float]] = []
        pooled_truths: list[int] = []
        for depth in depths:
            rows = simulate_counts(
                scenario, depth, reps, seed=seed + depth + len(scenario)
            )
            truths = [truth for truth, _ref, _alt in rows]
            beta_binomial = [
                posterior_from_counts(ref, alt).as_tuple()
                for _truth, ref, alt in rows
            ]
            binomial = [
                _binomial_posterior(ref, alt) for _truth, ref, alt in rows
            ]
            threshold_correct = 0
            threshold_unknown = 0
            for truth, ref, alt in rows:
                af = alt / (ref + alt) if ref + alt else None
                zygosity = DEFAULT_THRESHOLDS.classify(af)
                if zygosity is Zygosity.UNKNOWN:
                    threshold_unknown += 1
                elif GENOTYPE_INDEX[zygosity] == truth:
                    threshold_correct += 1
            pooled_posteriors.extend(beta_binomial)
            pooled_truths.extend(truths)
            scenario_rows[str(depth)] = {
                "n": len(rows),
                "beta_binomial": _score(beta_binomial, truths),
                "binomial": _score(binomial, truths),
                "thresholds": {
                    # UNKNOWN counts as not-correct here, and its rate is
                    # reported alongside so the comparison is not rigged.
                    "accuracy": threshold_correct / len(rows),
                    "unknown_rate": threshold_unknown / len(rows),
                },
            }
        table = reliability_table(pooled_posteriors, pooled_truths)
        scenario_rows["reliability_beta_binomial"] = table
        scenario_rows["ece_beta_binomial"] = expected_calibration_error(table)
        results[scenario] = scenario_rows
    return results


# ---------------------------------------------------------------------------
# Empirical fits from real allele fractions
# ---------------------------------------------------------------------------


def estimate_concentration(
    het_fractions: Sequence[float], het_depths: Sequence[int]
) -> dict[str, float]:
    """Method-of-moments beta concentration from heterozygous sites.

    Observed AF variance decomposes into per-locus theta variance plus
    binomial sampling variance ``af(1-af)/depth``. Subtracting the
    latter and inverting ``Var(theta) = mu(1-mu)/(kappa+1)`` gives the
    concentration the fitted model should use. ``kappa`` is ``inf``
    when no overdispersion beyond sampling is identified.
    """
    if len(het_fractions) != len(het_depths) or len(het_fractions) < 2:
        raise ValueError("need at least 2 heterozygous sites with depths")
    if any(d <= 0 for d in het_depths):
        raise ValueError("depths must be positive")
    mu = statistics.mean(het_fractions)
    var_observed = statistics.pvariance(het_fractions)
    var_sampling = statistics.mean(
        af * (1.0 - af) / depth
        for af, depth in zip(het_fractions, het_depths, strict=True)
    )
    var_theta = var_observed - var_sampling
    kappa = (
        mu * (1.0 - mu) / var_theta - 1.0 if var_theta > 0 else math.inf
    )
    return {
        "n": float(len(het_fractions)),
        "mean_af": mu,
        "var_observed": var_observed,
        "var_sampling": var_sampling,
        "kappa": kappa,
    }


def estimate_error_rate(
    hom_ref_fractions: Sequence[float], hom_alt_fractions: Sequence[float]
) -> dict[str, float | None]:
    """Error-rate tails from homozygous sites, reported separately.

    The two tails are *not* pooled. A caller that emits sites and then
    genotypes them (FreeBayes) reports many ``0/0`` sites precisely
    because some alt reads were seen, so its hom-ref alt tail (~0.09
    in batch4) measures ascertainment, not sequencing error. The
    hom-alt tail — reference reads at sites called hom-alt, which the
    variant file does not select on — is the cleaner error proxy.
    """
    return {
        "hom_ref_tail_mean": (
            statistics.mean(hom_ref_fractions) if hom_ref_fractions else None
        ),
        "hom_alt_tail_mean": (
            statistics.mean(1.0 - af for af in hom_alt_fractions)
            if hom_alt_fractions
            else None
        ),
        "n_hom_ref": float(len(hom_ref_fractions)),
        "n_hom_alt": float(len(hom_alt_fractions)),
    }


def fit_from_calls(
    rows: Iterable[tuple[str, int, int]], *, min_depth: int = 20
) -> dict[str, Any]:
    """Fit concentration/error/priors from ``(gt, ref_depth, alt_depth)`` rows.

    Only diploid genotypes (``0/0``, ``0/1``, ``1/1``) at depth
    >= ``min_depth`` inform the estimates; genotype fractions are over
    those scored sites and are *variant-file* fractions — a VCF
    contains almost no hom-ref sites, so they must not be read as
    genome-site priors.
    """
    het_af: list[float] = []
    het_depth: list[int] = []
    hom_ref_af: list[float] = []
    hom_alt_af: list[float] = []
    counts = {"0/0": 0, "0/1": 1, "1/1": 2}
    genotype_counts = [0, 0, 0]
    skipped = 0
    for gt, ref, alt in rows:
        if gt not in counts or ref + alt < min_depth:
            skipped += 1
            continue
        genotype_counts[counts[gt]] += 1
        af = alt / (ref + alt)
        if gt == "0/1":
            het_af.append(af)
            het_depth.append(ref + alt)
        elif gt == "0/0":
            hom_ref_af.append(af)
        else:
            hom_alt_af.append(af)
    total = sum(genotype_counts)
    result: dict[str, Any] = {
        "min_depth": min_depth,
        "skipped": skipped,
        "genotype_counts": {
            "hom_ref": genotype_counts[0],
            "het": genotype_counts[1],
            "hom_alt": genotype_counts[2],
        },
        "genotype_fractions": (
            {
                "hom_ref": genotype_counts[0] / total,
                "het": genotype_counts[1] / total,
                "hom_alt": genotype_counts[2] / total,
            }
            if total
            else None
        ),
    }
    if het_af:
        result["het"] = estimate_concentration(het_af, het_depth)
    result["error"] = estimate_error_rate(hom_ref_af, hom_alt_af)
    return result


# ---------------------------------------------------------------------------
# Orthogonal-caller concordance of the posterior itself
# ---------------------------------------------------------------------------


def posterior_concordance(
    first: dict[str, Any],
    second: dict[str, Any],
    *,
    posterior_fn: Callable[[int, int], tuple[float, float, float]] | None = None,
) -> dict[str, Any]:
    """Compare posteriors at sites two callers both scored.

    ``first``/``second`` map a site key to ``(gt, ref_depth, alt_depth)``
    with normalised diploid GTs. Metrics, per shared scored site:

    - ``gt_agreement``: callers' own genotypes agree (the baseline);
    - ``map_agreement``: posteriors' MAP genotypes agree;
    - ``map_vs_other_gt``: first posterior's MAP equals second's GT;
    - ``threshold_vs_other_gt``: threshold classification of first's AF
      equals second's GT (UNKNOWN reported separately, excluded from
      the rate's denominator);
    - ``mean_prob_on_other_gt``: mean probability first's posterior
      assigns to second's genotype — the soft-agreement score;
    - reliability of first's confidence against second's GT as proxy
      truth, with its ECE. Proxy truth is not truth: disagreement
      includes genuine caller differences in read counting.
    """
    base_fn = posterior_fn
    cache: dict[tuple[int, int], tuple[float, float, float]] = {}

    def _cached(ref: int, alt: int) -> tuple[float, float, float]:
        # AD pairs repeat heavily across a genome; cache within the call.
        key = (ref, alt)
        if key not in cache:
            cache[key] = (
                posterior_from_counts(ref, alt).as_tuple()
                if base_fn is None
                else base_fn(ref, alt)
            )
        return cache[key]

    posterior_fn = _cached
    shared = set(first) & set(second)
    # Sorted by repr: set order varies with hash randomisation, which
    # would make float summations (and any serialised result) differ
    # run to run. Deterministic order keeps reports reproducible.
    scored = sorted(
        (
            site
            for site in shared
            if first[site][0] in GT_INDEX and second[site][0] in GT_INDEX
        ),
        key=repr,
    )
    if not scored:
        return {"n_shared": len(shared), "n_scored": 0}
    gt_agree = map_agree = map_vs_gt = 0
    threshold_agree = threshold_classified = 0
    prob_sum = 0.0
    posteriors: list[tuple[float, float, float]] = []
    proxy_truths: list[int] = []
    for site in scored:
        gt_a, ref_a, alt_a = first[site]
        gt_b, ref_b, alt_b = second[site]
        post_a = posterior_fn(ref_a, alt_a)
        post_b = posterior_fn(ref_b, alt_b)
        idx_a = post_a.index(max(post_a))
        idx_b = post_b.index(max(post_b))
        gt_agree += gt_a == gt_b
        map_agree += idx_a == idx_b
        map_vs_gt += idx_a == GT_INDEX[gt_b]
        prob_sum += post_a[GT_INDEX[gt_b]]
        posteriors.append(post_a)
        proxy_truths.append(GT_INDEX[gt_b])
        af = alt_a / (ref_a + alt_a) if ref_a + alt_a else None
        zygosity = DEFAULT_THRESHOLDS.classify(af)
        if zygosity is not Zygosity.UNKNOWN:
            threshold_classified += 1
            threshold_agree += GENOTYPE_INDEX[zygosity] == GT_INDEX[gt_b]
    n = len(scored)
    table = reliability_table(posteriors, proxy_truths)
    return {
        "n_shared": len(shared),
        "n_scored": n,
        "gt_agreement": gt_agree / n,
        "map_agreement": map_agree / n,
        "map_vs_other_gt": map_vs_gt / n,
        "threshold_vs_other_gt": (
            threshold_agree / threshold_classified if threshold_classified else None
        ),
        "threshold_classified": threshold_classified,
        "threshold_unknown_rate": 1.0 - threshold_classified / n,
        "mean_prob_on_other_gt": prob_sum / n,
        "ece_vs_other_gt": expected_calibration_error(table),
        "reliability_vs_other_gt": table,
        "mean_confidence": sum(max(p) for p in posteriors) / n,
    }


__all__ = [
    "DEFAULT_DEPTHS",
    "GENOTYPE_INDEX",
    "GT_INDEX",
    "SCENARIOS",
    "brier_score",
    "estimate_concentration",
    "estimate_error_rate",
    "expected_calibration_error",
    "fit_from_calls",
    "log_loss",
    "posterior_concordance",
    "reliability_table",
    "run_synthetic_grid",
    "simulate_counts",
]

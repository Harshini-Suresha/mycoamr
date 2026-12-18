"""Calibrate the buffering priors: residual heterozygosity and unresolved phase.

Two numbers in :mod:`mycoamr.zygosity.buffering` were stated
assumptions when introduced:

- ``DEFAULT_LOH_RESIDUAL_HET = 0.02`` — P(heterozygous | LOH), used to
  re-weight genotype posteriors at tract loci;
- ``DEFAULT_P_TRANS_UNRESOLVED = 0.5`` — P(trans | both heterozygous,
  phase unresolved), used when a partner variant cannot be phased.

This module measures both instead of asserting them:

- **Residual het, empirically**, two ways on real isolates: the
  heterozygous-site *density ratio* (het sites per bp inside called
  tracts vs outside — the definition closest to the parameter's
  meaning: the fraction of originally-heterozygous sites that remain
  heterozygous under LOH) and the posterior-weighted het fraction
  among called sites (reported because it is the obvious estimator,
  with its upward bias stated: tracts are defined by het depletion,
  tract edges land inside 10 kb windows, and a variant-only file
  never shows the hom-ref sites LOH creates).
- **Trans fraction, empirically**, from read-backed phased VCFs:
  resolved cis/trans pair counts with a Wilson interval. The counts
  are small — that is a result, and it is reported as one.
- **Synthetics with known truth**, for both quantities, including
  generating processes the estimator does not assume (true residual
  rates above and below the default; true trans fractions away from
  0.5). Reliability/Brier of ``P(no wild-type copy)`` under the
  shipped defaults is the headline metric.
- **Sensitivity**: how far ``P(no wild-type copy)`` moves across the
  plausible parameter box on real variant sites. If the answer is
  "little", the priors are stated assumptions with bounded
  consequences; if "a lot", the bounds say where the caution belongs.

See ``data/validation/buffering_calibration.md`` for the current
numbers and ``examples/calibrate_buffering_priors.py`` to regenerate
them.
"""

from __future__ import annotations

import math
import random
from collections.abc import Callable, Iterable, Mapping, Sequence
from typing import Any

from mycoamr.zygosity.buffering import (
    DEFAULT_LOH_RESIDUAL_HET,
    DEFAULT_P_TRANS_UNRESOLVED,
    joint_genotype_posterior,
)
from mycoamr.zygosity.posterior import (
    DEFAULT_CONCENTRATION,
    DEFAULT_ERROR_RATE,
    DEFAULT_PRIORS,
    posterior_from_counts,
)

#: True residual-heterozygote rates used in the synthetic scenarios.
EPS_SCENARIOS = (0.0, 0.02, 0.08, 0.20)

#: True trans fractions used in the synthetic scenarios.
TRANS_SCENARIOS = (0.1, 0.3, 0.5, 0.7, 0.9)

_THETAS = (DEFAULT_ERROR_RATE, 0.5, 1.0 - DEFAULT_ERROR_RATE)


# ---------------------------------------------------------------------------
# Empirical estimators
# ---------------------------------------------------------------------------


def wilson_interval(successes: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion."""
    if n <= 0:
        return (0.0, 1.0)
    if not 0 <= successes <= n:
        raise ValueError(f"successes must be in [0, n], got {successes}/{n}")
    p = successes / n
    denom = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = (z / denom) * math.sqrt(p * (1.0 - p) / n + z * z / (4 * n * n))
    return (max(0.0, centre - half), min(1.0, centre + half))


def trans_fraction(cis: int, trans: int) -> dict[str, float | int]:
    """Trans fraction among resolved pairs, with a Wilson interval."""
    n = cis + trans
    lo, hi = wilson_interval(trans, n)
    return {
        "cis": cis,
        "trans": trans,
        "n": n,
        "fraction": trans / n if n else 0.0,
        "wilson_lo": lo,
        "wilson_hi": hi,
    }


def density_ratio_residual_het(
    het_in_tracts: int, bp_in_tracts: int, het_outside: int, bp_outside: int
) -> dict[str, float]:
    """Heterozygous-site density inside called tracts / outside them.

    Under LOH a heterozygous site stays heterozygous only at the
    residual rate (tract edges and short conversions aside), so this
    ratio estimates ``DEFAULT_LOH_RESIDUAL_HET``'s quantity. Tract
    edges inside 10 kb windows bias it upward; that bias is part of
    the reported range, not hidden.
    """
    if bp_in_tracts <= 0 or bp_outside <= 0:
        raise ValueError("tract and outside spans must be positive")
    density_in = het_in_tracts / bp_in_tracts
    density_out = het_outside / bp_outside
    return {
        "density_in_per_mb": density_in * 1e6,
        "density_out_per_mb": density_out * 1e6,
        "ratio": density_in / density_out if density_out > 0 else math.inf,
    }


def posterior_weighted_het_fraction(sites: Sequence[tuple[bool, float]]) -> float:
    """``sum(P(LOH) * I(het)) / sum(P(LOH))`` over measured sites.

    Reported for contrast with :func:`density_ratio_residual_het`:
    among *called* sites in tracts this runs far above the density
    ratio, because a variant file omits the hom-ref sites LOH
    creates and because tracts are defined by the same het depletion
    being measured. It is an upper-bound-flavoured diagnostic, not
    the estimator of record.
    """
    denom = sum(p_loh for _is_het, p_loh in sites)
    if denom <= 0:
        raise ValueError("no LOH probability mass in sites")
    return sum(p_loh for is_het, p_loh in sites if is_het) / denom


# ---------------------------------------------------------------------------
# Synthetic calibration with known truth
# ---------------------------------------------------------------------------


def _draw_counts(
    rng: random.Random, genotype: int, depth: int
) -> tuple[int, int]:
    theta_mean = _THETAS[genotype]
    theta = rng.betavariate(
        theta_mean * DEFAULT_CONCENTRATION,
        (1.0 - theta_mean) * DEFAULT_CONCENTRATION,
    )
    alt = sum(1 for _ in range(depth) if rng.random() < theta)
    return depth - alt, alt


def _given_loh_genotype(rng: random.Random, eps: float) -> int:
    """Draw a genotype under LOH with residual-het rate ``eps``.

    Mirrors ``joint_genotype_posterior``: with probability ``eps`` the
    site stays heterozygous; otherwise an originally heterozygous
    site's mass splits equally to AA/aa, on top of the prior AA/aa
    mass — all renormalised as in the estimator.
    """
    pi = DEFAULT_PRIORS
    given = (
        (1.0 - eps) * (pi[0] + pi[1] / 2.0),
        eps,
        (1.0 - eps) * (pi[2] + pi[1] / 2.0),
    )
    total = sum(given)
    draw = rng.random() * total
    cumulative = 0.0
    for index, weight in enumerate(given):
        cumulative += weight
        if draw <= cumulative:
            return index
    return 2


def synthetic_loh_calibration(
    *,
    reps: int = 4000,
    seed: int = 20261215,
    assumed_eps: float = DEFAULT_LOH_RESIDUAL_HET,
    depths: Sequence[int] = (10, 30, 100),
) -> dict[str, object]:
    """Reliability of P(hom-alt | LOH) when the true residual rate varies.

    Sites are simulated truly in LOH (``p_loh=1`` supplied to the
    estimator, as a confident HMM tract window would), genotypes drawn
    under each scenario's true residual rate, counts drawn
    beta-binomially. The estimator re-weights with ``assumed_eps``.
    Truth for "no wild-type copy" at a single variant is genotype aa.
    """
    results: dict[str, object] = {}
    for eps_true in EPS_SCENARIOS:
        rng = random.Random(seed + int(eps_true * 1000))
        predicted: list[float] = []
        truth: list[int] = []
        brier = 0.0
        for i in range(reps):
            depth = depths[i % len(depths)]
            genotype = _given_loh_genotype(rng, eps_true)
            ref, alt = _draw_counts(rng, genotype, depth)
            posterior = posterior_from_counts(ref, alt)
            joint = joint_genotype_posterior(
                posterior, 1.0, loh_residual_het=assumed_eps
            )
            assert joint is not None  # ploidy=2, posterior present
            p_no_wt = joint.hom_alt
            is_aa = 1 if genotype == 2 else 0
            predicted.append(p_no_wt)
            truth.append(is_aa)
            brier += (p_no_wt - is_aa) ** 2
        # Reliability in fixed predicted-probability bins.
        bins: list[dict[str, float | int]] = []
        edges = (0.0, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0001)
        for index in range(len(edges) - 1):
            lo, hi = edges[index], edges[index + 1]
            members = [
                (p, y) for p, y in zip(predicted, truth, strict=True) if lo <= p < hi
            ]
            if members:
                bins.append(
                    {
                        "bin_lo": lo,
                        "n": len(members),
                        "mean_predicted": sum(p for p, _y in members) / len(members),
                        "observed_frequency": sum(y for _p, y in members)
                        / len(members),
                    }
                )
        results[f"eps_true={eps_true}"] = {
            "reps": reps,
            "assumed_eps": assumed_eps,
            "mean_predicted": sum(predicted) / reps,
            "observed_frequency": sum(truth) / reps,
            "brier": brier / reps,
            "reliability": bins,
        }
    return results


def synthetic_trans_calibration(
    *,
    reps: int = 4000,
    seed: int = 20261215,
    assumed: float = DEFAULT_P_TRANS_UNRESOLVED,
) -> dict[str, object]:
    """Unresolved-phase pairs: predicted trans probability vs realised.

    With phase unresolved the estimator can only return its prior, so
    calibration here is exactly the prior's distance from the true
    generating fraction — which is the point: an unresolved pair
    carries no evidence, and the sensitivity across true fractions
    bounds what the assumption can cost. (Under independence of the
    two mutations' haplotype choice the true fraction is 0.5 by
    symmetry; the scenarios show the price when it is not.)
    """
    results: dict[str, object] = {}
    for pi_true in TRANS_SCENARIOS:
        rng = random.Random(seed + int(pi_true * 1000))
        brier = 0.0
        trans_count = 0
        for _ in range(reps):
            is_trans = 1 if rng.random() < pi_true else 0
            trans_count += is_trans
            brier += (assumed - is_trans) ** 2
        observed = trans_count / reps
        results[f"pi_true={pi_true}"] = {
            "reps": reps,
            "assumed": assumed,
            "observed_fraction": observed,
            "brier": brier / reps,
            # |assumed - realised|: the calibration gap an unresolved
            # pair actually carries. (Raw Brier against a coin-flip
            # prediction is 0.25 for every pi_true; the gap is not.)
            "calibration_gap": abs(assumed - observed),
            "excess_brier_vs_oracle": (assumed - pi_true) ** 2,
        }
    return results


def trans_probability_model(
    distance_bp: float,
    steps: int,
    *,
    q: float = 0.0,
    block_bp: float | None = None,
    asymptote: float = 0.5,
) -> float:
    """P(trans) under the reference-block switch model.

    A pair of heterozygous sites is trans when an odd number of
    reference-matching block switches falls between them. Switches are
    modelled two ways at once: per heterozygous-site step (probability
    ``q`` per step, survival factor ``1 - 2q`` per step) and per base
    pair (Poisson switches with mean block length ``block_bp``,
    survival ``exp(-2d / block_bp)``). Either can be switched off
    (``q = 0`` / ``block_bp=None``); with both off the probability is
    the flat asymptote's complement, 0. At large distance/steps the
    probability tends to ``asymptote`` (0.5: independence).
    """
    if steps < 0:
        raise ValueError(f"steps must be >= 0, got {steps!r}")
    if distance_bp < 0:
        raise ValueError(f"distance_bp must be >= 0, got {distance_bp!r}")
    if not 0.0 <= q <= 0.5:
        raise ValueError(f"q must be in [0, 0.5], got {q!r}")
    if block_bp is not None and block_bp <= 0:
        raise ValueError(f"block_bp must be positive, got {block_bp!r}")
    _validate = asymptote
    if not 0.0 <= _validate <= 1.0:
        raise ValueError(f"asymptote must be in [0, 1], got {asymptote!r}")
    survival = (1.0 - 2.0 * q) ** steps
    if block_bp is not None:
        survival *= math.exp(-2.0 * float(distance_bp) / block_bp)
    return asymptote * (1.0 - survival)


def _binomial_loglik(
    groups: list[tuple[float, int, int, int]],
    prob: Callable[[float, int], float],
) -> float:
    """Log-likelihood of trans counts under ``prob(distance, steps)``."""
    total = 0.0
    for dist, steps, cis, trans in groups:
        p = min(max(prob(dist, steps), 1e-9), 1.0 - 1e-9)
        total += trans * math.log(p) + cis * math.log(1.0 - p)
    return total


def _fit_1d(
    objective: Callable[[float], float], lo: float, hi: float, rounds: int = 6
) -> tuple[float, float]:
    """Grid-zoom maximisation of ``objective(x) -> loglik`` on [lo, hi]."""
    best_x, best_ll = lo, objective(lo)
    for _ in range(rounds):
        span = hi - lo
        for i in range(41):
            x = lo + span * i / 40.0
            ll = objective(x)
            if ll > best_ll:
                best_x, best_ll = x, ll
        step = span / 40.0
        lo, hi = max(lo, best_x - step), min(hi, best_x + step)
        if hi - lo < 1e-12:
            break
    return best_x, best_ll


def _record_counts(
    record: Mapping[str, Any] | Sequence[Any],
) -> tuple[float, int, int, int, int, int]:
    """Normalise one aggregated pair record to counts.

    Records are mappings with ``distance_bp``, ``steps``, ``cis`` and
    ``trans`` verdict counts (optionally ``ambiguous``/``insufficient``),
    as written by ``examples/measure_trans_prior.py``, or 4-tuples in
    that order. Returns ``(distance_bp, steps, cis, trans, ambiguous,
    insufficient)``.
    """
    if isinstance(record, dict):
        return (
            float(record["distance_bp"]),
            int(record["steps"]),
            int(record["cis"]),
            int(record["trans"]),
            int(record.get("ambiguous", 0)),
            int(record.get("insufficient", 0)),
        )
    dist, steps, cis, trans = record
    return float(dist), int(steps), int(cis), int(trans), 0, 0


def fit_trans_switch_models(
    records: Iterable[Mapping[str, Any] | Sequence[Any]],
) -> dict[str, object]:
    """Fit flat / per-step / per-bp / both switch models to measured pairs.

    ``records`` are aggregated pair counts as written by
    ``examples/measure_trans_prior.py``: mappings with ``distance_bp``,
    ``steps``, ``cis`` and ``trans`` verdict counts (or 4-tuples in that
    order). Only resolved pairs (cis/trans verdicts) enter the fit;
    ambiguous/insufficient pairs are counted in the report but excluded,
    as they carry no verdict. Models are compared by AIC on the same
    records. The per-step and per-bp models hold the asymptote at 0.5
    (independence), so their parameter counts are 1 and 2 respectively.
    """
    groups: list[tuple[float, int, int, int]] = []
    n_pairs = n_ambiguous = n_insufficient = 0
    for record in records:
        dist, steps, cis, trans, ambiguous, insufficient = _record_counts(record)
        n_ambiguous += ambiguous
        n_insufficient += insufficient
        if cis + trans:
            groups.append((dist, steps, cis, trans))
            n_pairs += cis + trans
    if n_pairs == 0:
        raise ValueError("no resolved cis/trans pairs to fit")

    total_trans = sum(g[3] for g in groups)
    flat_p = total_trans / n_pairs
    flat_ll = _binomial_loglik(groups, lambda _d, _k: flat_p)

    def step_ll(q: float) -> float:
        return _binomial_loglik(
            groups, lambda d, k: trans_probability_model(d, k, q=q)
        )

    def bp_ll(log_block: float) -> float:
        block = math.exp(log_block)
        return _binomial_loglik(
            groups, lambda d, k: trans_probability_model(d, k, block_bp=block)
        )

    q_only, step_ll_best = _fit_1d(step_ll, 0.0, 0.49)
    log_block_only, bp_ll_best = _fit_1d(bp_ll, math.log(5.0), math.log(1e6), rounds=5)
    block_only = math.exp(log_block_only)

    # Joint fit by coordinate refinement (each conditional fit is 1-D).
    def _ll_at(q_value: float, block_value: float) -> float:
        return _binomial_loglik(
            groups,
            lambda d, k: trans_probability_model(d, k, q=q_value, block_bp=block_value),
        )

    q_joint, block_joint = q_only, block_only
    joint_ll = -math.inf
    for _ in range(4):
        # Each conditional fit holds the other parameter at this round's
        # value. The default argument is what binds it: a bare closure over
        # ``block_joint``/``q_joint`` would read the rebound value from the
        # end of the loop instead (ruff B023).
        def _at_q(q: float, _block: float = block_joint) -> float:
            return _ll_at(q, _block)

        q_joint, joint_ll = _fit_1d(_at_q, 0.0, 0.49, rounds=4)

        def _at_log_block(log_block: float, _q: float = q_joint) -> float:
            return _ll_at(_q, math.exp(log_block))

        log_block_joint, joint_ll = _fit_1d(
            _at_log_block,
            math.log(5.0),
            math.log(1e6),
            rounds=4,
        )
        block_joint = math.exp(log_block_joint)

    def entry(
        params: dict[str, Any], ll: float, k_params: int
    ) -> dict[str, Any]:
        return {
            **params,
            "loglik": ll,
            "aic": 2.0 * k_params - 2.0 * ll,
            "n_params": k_params,
        }

    return {
        "n_resolved_pairs": n_pairs,
        "n_ambiguous_pairs": n_ambiguous,
        "n_insufficient_pairs": n_insufficient,
        "models": {
            "flat": entry({"p_trans": flat_p}, flat_ll, 1),
            "step": entry({"q_per_step": q_only}, step_ll_best, 1),
            "bp": entry({"block_bp": block_only}, bp_ll_best, 1),
            "both": entry(
                {"q_per_step": q_joint, "block_bp": block_joint}, joint_ll, 2
            ),
        },
    }


#: Distance bins for the long-read trans-prior assessment, as defined in
#: ``docs/LONGREAD_VALIDATION_PLAN.md`` step 5: the short-read reach, then
#: the ranges only long reads phase. Each entry is an inclusive upper
#: edge paired with its label; the last bin is open-ended.
TRANS_DISTANCE_BINS: tuple[tuple[float, str], ...] = (
    (600.0, "≤600 bp"),
    (2_000.0, "600 bp–2 kb"),
    (10_000.0, "2–10 kb"),
    (math.inf, ">10 kb"),
)


def _distance_bin(
    distance_bp: float, bins: Sequence[tuple[float, str]]
) -> int:
    for index, (upper, _label) in enumerate(bins):
        if distance_bp <= upper:
            return index
    return len(bins) - 1


def assess_trans_prior_longrange(
    records: Iterable[Mapping[str, Any] | Sequence[Any]],
    *,
    q_short: float,
    block_bp_short: float | None = None,
    asymptote: float = 0.5,
    bins: Sequence[tuple[float, str]] = TRANS_DISTANCE_BINS,
) -> dict[str, object]:
    """Assess long-range pairs against the short-read step model.

    This is the decision procedure in ``docs/LONGREAD_VALIDATION_PLAN.md``
    ("Decision criteria"): long-read resolved pairs are binned by
    distance, each bin's observed trans fraction (with a Wilson
    interval) is compared with the prediction the short-read fit makes
    for that bin's own (distance, steps) composition, and the records are
    refitted (flat/step/bp/both).

    Verdicts:

    - ``no_resolved_pairs`` — nothing resolved to assess;
    - ``consistent_with_short_read_step_model`` — every bin's interval
      includes the short-read prediction, so the shipped prior stands,
      now measured at long range;
    - ``systematically_below_step_model`` / ``..._above_...`` — every
      populated bin's interval excludes the prediction on the same side,
      so the short-read fit does not extrapolate and a refit (the
      ``refit`` entry, per-bp component included) should replace it;
    - ``inconsistent`` — anything else (mixed signs, or exclusion on
      opposite sides in different bins).
    """
    # Validate the model parameters up front via the model itself.
    trans_probability_model(0.0, 0, q=q_short, block_bp=block_bp_short, asymptote=asymptote)
    tally = [
        {"cis": 0, "trans": 0, "expected_trans": 0.0, "steps_weighted": 0.0}
        for _ in bins
    ]
    n_ambiguous = n_insufficient = 0
    for record in records:
        dist, steps, cis, trans, ambiguous, insufficient = _record_counts(record)
        n_ambiguous += ambiguous
        n_insufficient += insufficient
        n = cis + trans
        if not n:
            continue
        cell = tally[_distance_bin(dist, bins)]
        cell["cis"] += cis
        cell["trans"] += trans
        cell["expected_trans"] += n * trans_probability_model(
            dist, steps, q=q_short, block_bp=block_bp_short, asymptote=asymptote
        )
        cell["steps_weighted"] += n * steps
    bin_rows: list[dict[str, object]] = []
    for (_upper, label), cell in zip(bins, tally, strict=True):
        cis, trans = int(cell["cis"]), int(cell["trans"])
        n = cis + trans
        lo, hi = wilson_interval(trans, n)
        expected = float(cell["expected_trans"]) / n if n else None
        bin_rows.append(
            {
                "distance_bin": label,
                "cis": cis,
                "trans": trans,
                "n_resolved": n,
                "trans_fraction": trans / n if n else 0.0,
                "wilson_lo": lo,
                "wilson_hi": hi,
                "mean_steps": float(cell["steps_weighted"]) / n if n else 0.0,
                "predicted_trans_fraction": expected,
                "ci_includes_prediction": (
                    None if expected is None else lo <= expected <= hi
                ),
            }
        )
    def _count(row: dict[str, object], key: str) -> int:
        """Read an integer tally out of a heterogeneous bin row.

        ``bin_rows`` mixes counts, floats and None under one dict type, so
        every lookup is ``object``. An earlier version silenced this with
        ``# type: ignore[arg-type]``, but mypy reports ``call-overload``
        here, so the ignore never applied to anything and the lookups were
        unchecked. Narrowing explicitly keeps a non-count value from being
        summed into a tally as though it were one.
        """
        value = row[key]
        if not isinstance(value, (int, float)) or isinstance(value, bool):
            raise TypeError(f"{key} is {type(value).__name__}, not a count")
        return int(value)

    total_cis = sum(_count(r, "cis") for r in bin_rows)
    total_trans = sum(_count(r, "trans") for r in bin_rows)
    total_n = total_cis + total_trans
    populated = [r for r in bin_rows if _count(r, "n_resolved") > 0]
    if total_n == 0:
        verdict = "no_resolved_pairs"
    elif all(bool(r["ci_includes_prediction"]) for r in populated):
        verdict = "consistent_with_short_read_step_model"
    elif all(
        float(r["wilson_hi"]) < float(r["predicted_trans_fraction"])  # type: ignore[arg-type]
        for r in populated
    ):
        verdict = "systematically_below_step_model"
    elif all(
        float(r["wilson_lo"]) > float(r["predicted_trans_fraction"])  # type: ignore[arg-type]
        for r in populated
    ):
        verdict = "systematically_above_step_model"
    else:
        verdict = "inconsistent"
    try:
        refit: dict[str, object] | None = fit_trans_switch_models(records)
    except ValueError:
        refit = None
    return {
        "q_short_read": q_short,
        "block_bp_short_read": block_bp_short,
        "asymptote": asymptote,
        "n_resolved_pairs": total_n,
        "n_ambiguous_pairs": n_ambiguous,
        "n_insufficient_pairs": n_insufficient,
        "overall_trans_fraction": trans_fraction(total_cis, total_trans),
        "by_distance_bin": bin_rows,
        "verdict": verdict,
        "refit": refit,
    }


def sensitivity_range(
    values_at_default: Sequence[float], values_at_extreme: Sequence[float]
) -> dict[str, float]:
    """Summary of |value(extreme) - value(default)| over real sites."""
    if len(values_at_default) != len(values_at_extreme):
        raise ValueError("value sequences must have equal length")
    deltas = [
        abs(a - b)
        for a, b in zip(values_at_default, values_at_extreme, strict=True)
    ]
    if not deltas:
        return {"n": 0.0, "mean_abs_delta": 0.0, "max_abs_delta": 0.0}
    deltas_sorted = sorted(deltas)
    return {
        "n": float(len(deltas)),
        "mean_abs_delta": sum(deltas) / len(deltas),
        "median_abs_delta": deltas_sorted[len(deltas) // 2],
        "max_abs_delta": deltas_sorted[-1],
    }


__all__ = [
    "EPS_SCENARIOS",
    "TRANS_DISTANCE_BINS",
    "TRANS_SCENARIOS",
    "assess_trans_prior_longrange",
    "density_ratio_residual_het",
    "fit_trans_switch_models",
    "posterior_weighted_het_fraction",
    "sensitivity_range",
    "synthetic_loh_calibration",
    "synthetic_trans_calibration",
    "trans_fraction",
    "trans_probability_model",
    "wilson_interval",
]

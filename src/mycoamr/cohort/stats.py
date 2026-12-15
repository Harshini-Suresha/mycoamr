"""Small-sample statistics for the cohort analysis.

Spearman, bootstrap intervals, permutation tests and Benjamini-Hochberg are
implemented here rather than pulled from SciPy because the analysis has ten
paired series and no other use for a numerical stack. The implementations
are deliberately literal: average ranks for ties, a percentile interval, a
two-sided permutation p, and the step-up correction. The random seed is fixed
in the analysis plan, so the numbers are reproducible.
"""

from __future__ import annotations

import math
import random
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from statistics import NormalDist

#: Fixed by ANALYSIS_PLAN.md v1.0. Changing it would change the analysis.
SEED = 20261210

#: Seeds for the post hoc consecutive-pair sensitivity (2026-12-15). Kept
#: distinct from ``SEED`` so the sensitivity's resamples do not reuse the
#: primary test's stream.
CLUSTER_BOOTSTRAP_SEED = 20261216
WITHIN_CLUSTER_PERMUTATION_SEED = 20261217


def average_ranks(values: Sequence[float]) -> list[float]:
    """Ranks 1..n, with tied values sharing their average rank."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        shared = (i + j) / 2 + 1
        for k in range(i, j + 1):
            ranks[order[k]] = shared
        i = j + 1
    return ranks


def _pearson(x: Sequence[float], y: Sequence[float]) -> float:
    n = len(x)
    if n < 2:
        return math.nan
    mx, my = sum(x) / n, sum(y) / n
    dx = [v - mx for v in x]
    dy = [v - my for v in y]
    sx = sum(v * v for v in dx)
    sy = sum(v * v for v in dy)
    if sx == 0 or sy == 0:
        return math.nan
    return sum(a * b for a, b in zip(dx, dy, strict=False)) / math.sqrt(sx * sy)


def spearman(x: Sequence[float], y: Sequence[float]) -> float:
    """Spearman's rho, returning NaN when a variable has no variance."""
    if len(x) != len(y):
        raise ValueError(f"length mismatch: {len(x)} vs {len(y)}")
    return _pearson(average_ranks(x), average_ranks(y))


def _bootstrap_rhos(
    x: Sequence[float],
    y: Sequence[float],
    resamples: int,
    seed: int,
) -> list[float]:
    """Valid bootstrap Spearman rhos, in resample order.

    Paired observations are resampled with replacement; resamples in which
    either variable is constant (rho is NaN) are dropped and counted by
    callers from ``resamples - len(result)``. The RNG use here is exactly
    the loop ``bootstrap_ci`` has always run, so refactoring onto this
    helper does not move any pre-registered interval.
    """
    rng = random.Random(seed)
    n = len(x)
    rhos: list[float] = []
    for _ in range(resamples):
        idx = [rng.randrange(n) for _ in range(n)]
        rho = spearman([x[i] for i in idx], [y[i] for i in idx])
        if not math.isnan(rho):
            rhos.append(rho)
    return rhos


def bootstrap_ci(
    x: Sequence[float],
    y: Sequence[float],
    resamples: int = 10_000,
    seed: int = SEED,
    alpha: float = 0.05,
) -> tuple[float, float] | None:
    """Percentile bootstrap interval for Spearman's rho.

    Returns ``None`` when too few resamples have both variables varying to
    form an interval. That is a refusal, not an interval of (0, 0).
    """
    if len(x) != len(y) or len(x) < 3 or resamples < 1:
        return None
    rhos = _bootstrap_rhos(x, y, resamples, seed)
    if len(rhos) < resamples // 2:
        return None
    rhos.sort()
    lo = rhos[int((alpha / 2) * (len(rhos) - 1))]
    hi = rhos[int((1 - alpha / 2) * (len(rhos) - 1))]
    return (lo, hi)


def bootstrap_directional(
    x: Sequence[float],
    y: Sequence[float],
    resamples: int = 10_000,
    seed: int = SEED,
) -> dict[str, object] | None:
    """Bootstrap proportion of resamples with rho > 0 (supplementary only).

    This summarises the *same* bootstrap resamples ``bootstrap_ci`` draws
    (same seed, same paired resampling) as directional counts: how often
    the resampled rho landed above, below, or exactly on zero. It is a
    descriptive proportion, ``P*(rho* > 0)`` over valid resamples -- not a
    posterior probability that the true rho is positive, and not a
    one-sided p-value (which would count resamples at or beyond the
    *observed* rho under a null, a different distribution). It must never
    replace or re-sign the pre-registered two-sided permutation test;
    callers label it supplementary/post hoc.

    Returns ``None`` under the same refusals as ``bootstrap_ci`` (too few
    pairs, or fewer than half the resamples estimable). The zero count is
    exact: with tied ranks a resampled rho can land precisely on 0.0, and
    those resamples are reported separately rather than folded into
    either sign.
    """
    if len(x) != len(y) or len(x) < 3 or resamples < 1:
        return None
    rhos = _bootstrap_rhos(x, y, resamples, seed)
    if len(rhos) < resamples // 2:
        return None
    n_valid = len(rhos)
    n_positive = sum(1 for rho in rhos if rho > 0)
    n_negative = sum(1 for rho in rhos if rho < 0)
    n_zero = n_valid - n_positive - n_negative
    ordered = sorted(rhos)
    return {
        "p_rho_gt_0": n_positive / n_valid,
        "p_rho_lt_0": n_negative / n_valid,
        "p_rho_eq_0": n_zero / n_valid,
        "n_positive": n_positive,
        "n_negative": n_negative,
        "n_zero": n_zero,
        "n_valid": n_valid,
        "n_requested": resamples,
        "n_degenerate": resamples - n_valid,
        "seed": seed,
        "unit": "paired observations resampled with replacement",
        "bootstrap_median_rho": ordered[int(0.5 * (n_valid - 1))],
        "p_rho_gt_0_mc_ci95": wilson_interval(n_positive, n_valid),
    }


def bootstrap_bca_ci(
    x: Sequence[float],
    y: Sequence[float],
    resamples: int = 10_000,
    seed: int = SEED,
    alpha: float = 0.05,
) -> tuple[float, float] | None:
    """BCa (bias-corrected and accelerated) bootstrap interval for rho.

    Supplementary strengthening of the percentile interval: with ten
    series and heavy ties the resampled rho distribution is discrete
    and skewed, and the plain percentile interval ignores both its
    bias relative to the observed rho and its skewness. BCa corrects
    for both (Efron's ``z0`` bias term from the share of resamples
    below the observed rho, and the jackknife acceleration ``a`` from
    leave-one-out rhos), drawing the same resamples as
    ``bootstrap_ci`` when given the same seed and count.

    Returns ``None`` -- a refusal, not an interval -- when there are
    too few pairs, too few valid resamples, no jackknife estimate
    (dropping one pair leaves a constant), or a degenerate bootstrap
    distribution (no resample on one side of the observed rho, so
    ``z0`` is not finite).
    """
    if (
        len(x) != len(y)
        or len(x) < 3
        or resamples < 1
        or not 0.0 < alpha < 1.0
    ):
        return None
    observed = spearman(x, y)
    if math.isnan(observed):
        return None
    rhos = _bootstrap_rhos(x, y, resamples, seed)
    if len(rhos) < resamples // 2:
        return None
    n_valid = len(rhos)
    below = sum(1 for rho in rhos if rho < observed)
    if below == 0 or below == n_valid:
        return None
    x_list = list(x)
    y_list = list(y)
    jackknife: list[float] = []
    for i in range(len(x_list)):
        loo = spearman(x_list[:i] + x_list[i + 1 :], y_list[:i] + y_list[i + 1 :])
        if math.isnan(loo):
            return None
        jackknife.append(loo)
    jack_mean = sum(jackknife) / len(jackknife)
    diffs = [jack_mean - value for value in jackknife]
    denominator = 6.0 * (sum(d * d for d in diffs) ** 1.5)
    acceleration = (
        sum(d**3 for d in diffs) / denominator if denominator else 0.0
    )
    normal = NormalDist()
    z0 = normal.inv_cdf(below / n_valid)

    def _adjusted(level: float) -> float:
        z_level = normal.inv_cdf(level)
        return normal.cdf(
            z0 + (z0 + z_level) / (1.0 - acceleration * (z0 + z_level))
        )

    ordered = sorted(rhos)
    lo = ordered[int(min(1.0, max(0.0, _adjusted(alpha / 2))) * (n_valid - 1))]
    hi = ordered[
        int(min(1.0, max(0.0, _adjusted(1.0 - alpha / 2))) * (n_valid - 1))
    ]
    return (lo, hi)


def permutation_p(
    x: Sequence[float],
    y: Sequence[float],
    permutations: int = 10_000,
    seed: int = SEED,
) -> float | None:
    """Two-sided permutation p for Spearman's rho.

    ``p = (1 + #{|rho*| >= |rho|}) / (1 + B)``, so a p of zero is impossible
    and the resolution is stated by the formula.
    """
    if len(x) != len(y) or len(x) < 3:
        return None
    observed = spearman(x, y)
    if math.isnan(observed):
        return None
    rng = random.Random(seed)
    shuffled = list(y)
    hits = 0
    for _ in range(permutations):
        rng.shuffle(shuffled)
        rho = spearman(x, shuffled)
        if not math.isnan(rho) and abs(rho) >= abs(observed):
            hits += 1
    return (1 + hits) / (1 + permutations)


def _ols_residuals(y: Sequence[float], x: Sequence[float]) -> list[float] | None:
    """Residuals of ``y`` regressed on ``x``; ``None`` if ``x`` is constant."""
    n = len(x)
    mean_x = sum(x) / n
    mean_y = sum(y) / n
    sxx = sum((xi - mean_x) ** 2 for xi in x)
    if sxx <= 0.0:
        return None
    sxy = sum((xi - mean_x) * (yi - mean_y) for xi, yi in zip(x, y, strict=True))
    slope = sxy / sxx
    intercept = mean_y - slope * mean_x
    return [yi - (intercept + slope * xi) for xi, yi in zip(x, y, strict=True)]


def partial_spearman(
    x: Sequence[float],
    y: Sequence[float],
    z: Sequence[float],
) -> float | None:
    """Spearman's rho between ``x`` and ``y`` holding ``z`` fixed.

    Computed the standard way, as the first-order partial correlation of the
    three rank vectors::

        rho_xy.z = (r_xy - r_xz r_yz) / sqrt((1 - r_xz^2)(1 - r_yz^2))

    Returns ``None`` rather than a number when any pairwise rho is undefined
    (a variable with no variance) or when the denominator vanishes, which
    happens when ``z`` predicts ``x`` or ``y`` perfectly and the question
    "holding z fixed" has no answer left to give.

    The motivating case is a confounder that is itself a cause of the
    predictor. Unbuffered resistance mutations are a *subset* of the matched
    resistance mutations, so an isolate cannot have more unbuffered variants
    than it has matched variants at all, and the two necessarily correlate.
    Asking whether zygosity carries information about the MIC therefore means
    asking whether it does so beyond the count of resistance variants
    carried, which is what holding that count fixed tests.
    """
    if not (len(x) == len(y) == len(z)) or len(x) < 4:
        return None
    r_xy = spearman(x, y)
    r_xz = spearman(x, z)
    r_yz = spearman(y, z)
    if any(math.isnan(r) for r in (r_xy, r_xz, r_yz)):
        return None
    denominator = math.sqrt(max(0.0, (1.0 - r_xz**2) * (1.0 - r_yz**2)))
    if denominator <= 1e-12:
        return None
    value = (r_xy - r_xz * r_yz) / denominator
    return max(-1.0, min(1.0, value))


def partial_permutation_p(
    x: Sequence[float],
    y: Sequence[float],
    z: Sequence[float],
    permutations: int = 10_000,
    seed: int = SEED,
) -> float | None:
    """Two-sided permutation p for :func:`partial_spearman`, Freedman-Lane.

    Permuting ``y`` outright would test the wrong null. It destroys the
    relationship between ``y`` and the confounder ``z`` as well as the one
    under test, so the reference distribution would describe a world in
    which the confounding does not exist either, and the test would credit
    the predictor for association that is really ``z``'s.

    Freedman-Lane permutes only the part of ``y`` that ``z`` does not
    explain: regress rank ``y`` on rank ``z``, shuffle those residuals, add
    them back to the fitted values, and recompute. The confounder's
    relationship with ``y`` is preserved in every permutation; only the
    residual association with ``x`` is randomised.

    Same convention as :func:`permutation_p`:
    ``p = (1 + #{|rho*| >= |rho|}) / (1 + B)``.
    """
    observed = partial_spearman(x, y, z)
    if observed is None:
        return None
    rank_y = average_ranks(y)
    rank_z = average_ranks(z)
    residuals = _ols_residuals(rank_y, rank_z)
    if residuals is None:
        return None
    fitted = [yi - ei for yi, ei in zip(rank_y, residuals, strict=True)]
    rng = random.Random(seed)
    shuffled = list(residuals)
    hits = 0
    valid = 0
    for _ in range(permutations):
        rng.shuffle(shuffled)
        y_star = [f + e for f, e in zip(fitted, shuffled, strict=True)]
        rho = partial_spearman(x, y_star, z)
        if rho is None:
            continue
        valid += 1
        if abs(rho) >= abs(observed):
            hits += 1
    if valid == 0:
        return None
    return (1 + hits) / (1 + valid)


def _flatten(grouped_pairs: Sequence[Sequence[tuple[float, float]]]) -> list[tuple[float, float]]:
    return [pair for group in grouped_pairs for pair in group]


def cluster_bootstrap(
    grouped_pairs: Sequence[Sequence[tuple[float, float]]],
    *,
    resamples: int = 10_000,
    seed: int = CLUSTER_BOOTSTRAP_SEED,
    alpha: float = 0.05,
) -> dict[str, object]:
    """Percentile bootstrap interval resampling clusters (patients).

    ``grouped_pairs`` holds one sequence of ``(x, y)`` pairs per patient,
    e.g. that patient's consecutive-interval changes. Resampling whole
    patients — all their pairs carried together — keeps the within-patient
    correlation the primary test's series-level resampling does not face:
    consecutive pairs from one patient are not independent observations,
    so the plain :func:`bootstrap_ci` over pairs would overstate precision.

    Returns ``ci: None`` (with the counts that explain why) when there are
    fewer than three clusters, fewer than three pairs, or too few valid
    resamples — a refusal, not an interval of (0, 0).
    """
    groups = [list(group) for group in grouped_pairs if group]
    n_pairs = sum(len(group) for group in groups)
    result: dict[str, object] = {
        "ci": None,
        "n_resamples": resamples,
        "n_valid": 0,
        "seed": seed,
        "unit": "patient (cluster bootstrap)",
        "alpha": alpha,
    }
    if len(groups) < 3 or n_pairs < 3 or resamples < 1:
        return result
    rng = random.Random(seed)
    rhos: list[float] = []
    for _ in range(resamples):
        sampled = [rng.choice(groups) for _ in groups]
        pairs = _flatten(sampled)
        rho = spearman([p[0] for p in pairs], [p[1] for p in pairs])
        if not math.isnan(rho):
            rhos.append(rho)
    result["n_valid"] = len(rhos)
    if len(rhos) < resamples // 2:
        return result
    rhos.sort()
    lo = rhos[int((alpha / 2) * (len(rhos) - 1))]
    hi = rhos[int((1 - alpha / 2) * (len(rhos) - 1))]
    result["ci"] = [lo, hi]
    return result


def within_cluster_permutation(
    grouped_pairs: Sequence[Sequence[tuple[float, float]]],
    *,
    permutations: int = 10_000,
    seed: int = WITHIN_CLUSTER_PERMUTATION_SEED,
) -> dict[str, object]:
    """Two-sided permutation p shuffling ``y`` within each cluster only.

    Consecutive pairs within one patient share isolates and a trajectory,
    so shuffling pairs across patients (the primary test's permutation)
    would break the patient structure the sensitivity exists to keep.
    Here each patient's ``y`` values are permuted across that patient's
    own intervals, leaving every patient's marginal values — and the
    between-patient differences in totals — intact; what is destroyed is
    only the within-patient timing alignment between the MIC change and
    the outcome change in the same interval, which is the quantity the
    consecutive-pair sensitivity adds over the baseline→endpoint primary.

    A patient with a single pair is unchanged by every permutation and
    contributes no timing information to this test (the report says how
    many patients do). Two-sided: ``p = (1 + #{|rho*| >= |rho|}) / (1 + B)``,
    matching the primary test's convention.
    """
    groups = [list(group) for group in grouped_pairs if group]
    result: dict[str, object] = {
        "p": None,
        "n_permutations": permutations,
        "seed": seed,
        "method": "y permuted within patient across that patient's intervals",
    }
    pairs = _flatten(groups)
    if len(pairs) < 3 or permutations < 1:
        return result
    x = [p[0] for p in pairs]
    y = [p[1] for p in pairs]
    observed = spearman(x, y)
    if math.isnan(observed):
        return result
    rng = random.Random(seed)
    hits = 0
    for _ in range(permutations):
        permuted_y: list[float] = []
        for group in groups:
            shuffled = [p[1] for p in group]
            rng.shuffle(shuffled)
            permuted_y.extend(shuffled)
        rho = spearman(x, permuted_y)
        if not math.isnan(rho) and abs(rho) >= abs(observed):
            hits += 1
    result["p"] = (1 + hits) / (1 + permutations)
    return result


def benjamini_hochberg(pvalues: Sequence[float | None]) -> list[float | None]:
    """Benjamini-Hochberg adjusted p-values, preserving input order.

    ``None`` entries are passed through and do not count toward the number of
    tests. The correction is monotone by construction.
    """
    indexed = [(p, i) for i, p in enumerate(pvalues) if p is not None]
    if not indexed:
        return [None] * len(pvalues)
    m = len(indexed)
    indexed.sort()
    adjusted: list[float | None] = [None] * len(pvalues)
    running = 1.0
    for rank_from_end, (p, original) in reversed(list(enumerate(indexed, 1))):
        running = min(running, p * m / rank_from_end)  # type: ignore[operator]
        adjusted[original] = min(1.0, running)
    return adjusted


def wilson_interval(
    successes: int, total: int, z: float = 1.959963984540054
) -> tuple[float, float] | None:
    """Wilson score interval for a proportion; ``None`` when total is zero."""
    if total == 0:
        return None
    p = successes / total
    denominator = 1 + z * z / total
    centre = (p + z * z / (2 * total)) / denominator
    margin = (
        z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total))
    ) / denominator
    return (max(0.0, centre - margin), min(1.0, centre + margin))


def mixed_effects(
    rows: Sequence[dict[str, object]],
    *,
    random_slope: bool = False,
    n_bootstrap: int = 0,
    bootstrap_seed: int = 20261215,
) -> dict[str, object]:
    """Fit ``outcome ~ log2(MIC) + timepoint + (1 | patient)``.

    statsmodels is optional. When it is absent the result says so rather than
    silently substituting a different model; the pre-registration names the
    model, not an intention to fit whatever is installed.

    With ``random_slope=True`` a second model adding a per-patient random
    slope on timepoint (``(1 + timepoint | patient)``) is fit alongside and
    reported under ``random_slope``; the intercept-only fit remains the
    primary result, and a failed slope fit is reported as such rather than
    replacing it. With ``n_bootstrap > 0``, a cluster bootstrap (patients
    resampled with replacement, all their isolates carried together) gives
    a percentile interval for the log2(MIC) coefficient under ``bootstrap``.
    """
    try:
        import statsmodels.formula.api as smf  # type: ignore[import-not-found]
    except ImportError:
        return {
            "available": False,
            "reason": "statsmodels is not installed (pip install mycoamr[stats])",
        }

    import pandas as pd  # type: ignore[import-untyped]

    frame = pd.DataFrame(rows)
    required = {"patient", "unbuffered", "log2_mic", "timepoint"}
    if not required.issubset(frame.columns):
        return {"available": False, "reason": "missing model columns"}
    frame = frame.dropna(subset=list(required))
    if len(frame) < 4 or frame["patient"].nunique() < 2:
        return {
            "available": False,
            "reason": (
                f"too little data: {len(frame)} isolate(s), "
                f"{frame['patient'].nunique()} patient(s); at least 4 and 2 needed"
            ),
        }
    def _fit(slope: bool, data):
        model = smf.mixedlm(
            "unbuffered ~ log2_mic + timepoint",
            data,
            groups=data["patient"],
            re_formula="~timepoint" if slope else None,
        )
        return model.fit(reml=False)

    def _summarise(fit) -> dict[str, object]:
        conf = fit.conf_int()
        coefficients = {}
        for name in fit.params.index:
            coefficients[str(name)] = {
                "estimate": float(fit.params[name]),
                "se": float(fit.bse[name]),
                "p": float(fit.pvalues[name]),
                "ci_low": float(conf.loc[name, 0]),
                "ci_high": float(conf.loc[name, 1]),
            }
        cov_re = fit.cov_re
        slope_variance = None
        if "timepoint" in cov_re.index:
            slope_variance = float(cov_re.loc["timepoint", "timepoint"])
        return {
            "available": True,
            "converged": bool(getattr(fit, "converged", False)),
            "loglik": float(fit.llf),
            "random_intercept_variance": float(cov_re.iloc[0, 0]),
            "random_slope_variance": slope_variance,
            "coefficients": coefficients,
        }

    try:
        fit = _fit(False, frame)
    except Exception as exc:
        return {"available": False, "reason": f"fit failed: {type(exc).__name__}: {exc}"}

    result: dict[str, object] = {
        "available": True,
        "n_isolates": len(frame),
        "n_patients": int(frame["patient"].nunique()),
        "converged": bool(getattr(fit, "converged", False)),
        "loglik": float(fit.llf),
        "random_intercept_variance": float(fit.cov_re.iloc[0, 0]),
        "coefficients": _summarise(fit)["coefficients"],
        "note": (
            "timepoint is MIC order within patient; no collection dates are "
            "in the manifest, so it is not an independent time axis"
        ),
    }

    if random_slope:
        try:
            result["random_slope"] = _summarise(_fit(True, frame))
        except Exception as exc:
            result["random_slope"] = {
                "available": False,
                "reason": f"fit failed: {type(exc).__name__}: {exc}",
            }

    if n_bootstrap > 0:
        rng = random.Random(bootstrap_seed)
        patients = sorted(frame["patient"].unique())
        by_patient = {
            patient: frame[frame["patient"] == patient] for patient in patients
        }
        estimates: list[float] = []
        failures = 0
        for _ in range(n_bootstrap):
            sampled = [rng.choice(patients) for _ in patients]
            parts = []
            for new_id, patient in enumerate(sampled):
                part = by_patient[patient].copy()
                part["patient"] = new_id
                parts.append(part)
            resampled = pd.concat(parts, ignore_index=True)
            try:
                boot_fit = _fit(False, resampled)
                estimates.append(float(boot_fit.params["log2_mic"]))
            except Exception:
                failures += 1
        estimates.sort()
        if estimates:
            def _pct(q: float) -> float:
                index = min(len(estimates) - 1, max(0, int(q * len(estimates))))
                return estimates[index]

            result["bootstrap"] = {
                "n_requested": n_bootstrap,
                "n_successful": len(estimates),
                "n_failed": failures,
                "seed": bootstrap_seed,
                "unit": "patient (cluster bootstrap)",
                "log2_mic_ci_low": _pct(0.025),
                "log2_mic_ci_high": _pct(0.975),
                "log2_mic_median": _pct(0.5),
            }
        else:
            result["bootstrap"] = {
                "n_requested": n_bootstrap,
                "n_successful": 0,
                "n_failed": failures,
                "seed": bootstrap_seed,
                "unit": "patient (cluster bootstrap)",
            }
    return result


@dataclass(frozen=True)
class StratumAudit:
    """Why a stratified design is or is not testable.

    A stratified test (van Elteren, stratified Wilcoxon) treats strata as
    independent. When strata are built from variants observed across a small
    set of genomes, they are not: the same isolates recur in every stratum,
    and the test will return an arbitrarily small p-value that means
    nothing. This audit is what stands between that mistake and a reported
    result.

    See ANALYSIS_PLAN.md v1.8, where the Coste cohort produced 7,818
    genome-wide strata from 9 isolates and the replication was declared not
    runnable on exactly this basis.
    """

    n_strata: int
    n_isolates: int
    confounded: tuple[str, ...]
    reasons: tuple[str, ...]

    @property
    def testable(self) -> bool:
        return not self.reasons


def audit_strata(
    strata: Mapping[str, Mapping[str, str]],
    groups: Mapping[str, str] | None = None,
    *,
    max_strata_per_isolate: float = 1.0,
    min_isolates: int = 10,
) -> StratumAudit:
    """Decide whether a set of strata can carry a stratified test.

    ``strata`` maps a stratum key to {isolate: zygosity}. ``groups`` maps an
    isolate to the study, patient or clinical series it came from; when it
    is given, a stratum whose zygosity split coincides exactly with a group
    split is flagged, because there the test cannot separate zygosity from
    whatever else differs between those groups.

    Returns the audit rather than raising: a caller that wants to report
    "untestable" needs the reasons, not an exception.
    """
    isolates = {iso for members in strata.values() for iso in members}
    n_iso = len(isolates)
    n_str = len(strata)
    reasons: list[str] = []

    if n_iso < min_isolates:
        reasons.append(
            f"{n_iso} isolates is below the minimum of {min_isolates}; "
            "strata would be re-counts of the same few genomes"
        )
    if n_iso and n_str > max_strata_per_isolate * n_iso:
        reasons.append(
            f"{n_str} strata from {n_iso} isolates exceeds "
            f"{max_strata_per_isolate} per isolate; the strata are not "
            "independent units and a stratified p-value would be spurious"
        )

    confounded: list[str] = []
    if groups:
        for key, members in strata.items():
            het = frozenset(i for i, z in members.items() if z == "het")
            hom = frozenset(i for i, z in members.items() if z == "hom")
            if not het or not hom:
                continue
            het_g = {groups.get(i) for i in het}
            hom_g = {groups.get(i) for i in hom}
            if het_g and hom_g and not (het_g & hom_g):
                confounded.append(key)
    if confounded and n_str and len(confounded) == n_str:
        reasons.append(
            "zygosity is perfectly confounded with group in every stratum; "
            "any association recovered would be the group effect"
        )

    return StratumAudit(
        n_strata=n_str,
        n_isolates=n_iso,
        confounded=tuple(sorted(confounded)),
        reasons=tuple(reasons),
    )


def van_elteren(
    strata: Sequence[Sequence[tuple[float, bool]]],
) -> float:
    """Van Elteren stratified Wilcoxon rank-sum statistic.

    Each stratum is a sequence of ``(value, is_hom)``. Ranks are computed
    *within* a stratum, so isolates carrying different substitutions are
    never compared, and each stratum's rank sum is weighted by
    ``1 / (n + 1)`` -- van Elteren's design-free weighting, which gives
    small strata proportionally more influence than a plain pooled test and
    is the standard choice when strata sizes vary for reasons unrelated to
    the effect.

    Returns the standardised statistic: positive means homozygous carriers
    rank higher, which is the direction the buffering thesis predicts.
    Returns NaN when no stratum carries both zygosities.
    """
    num = 0.0
    var = 0.0
    for stratum in strata:
        n = len(stratum)
        n_hom = sum(1 for _, hom in stratum if hom)
        n_het = n - n_hom
        if n < 2 or n_hom == 0 or n_het == 0:
            continue
        values = [v for v, _ in stratum]
        ranks = _average_ranks(values)
        w = 1.0 / (n + 1)
        rank_sum = sum(r for r, (_, hom) in zip(ranks, stratum, strict=True) if hom)
        expected = n_hom * (n + 1) / 2.0
        # Tie-corrected variance of the rank sum.
        tie_term = sum(t**3 - t for t in _tie_counts(values))
        variance = (
            n_hom * n_het / (12.0 * n * (n - 1)) * ((n**3 - n) - tie_term)
            if n > 1
            else 0.0
        )
        num += w * (rank_sum - expected)
        var += w * w * variance
    if var <= 0:
        return float("nan")
    return num / math.sqrt(var)


def _average_ranks(values: Sequence[float]) -> list[float]:
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        shared = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = shared
        i = j + 1
    return ranks


def _tie_counts(values: Sequence[float]) -> list[int]:
    counts: dict[float, int] = {}
    for v in values:
        counts[v] = counts.get(v, 0) + 1
    return [c for c in counts.values() if c > 1]


def van_elteren_permutation_p(
    strata: Sequence[Sequence[tuple[float, bool]]],
    *,
    iterations: int = 10_000,
    seed: int = 20261215,
) -> float:
    """Two-sided p by permuting the zygosity label WITHIN each stratum.

    The within-stratum restriction is what makes the null "zygosity is
    unrelated to the outcome given the substitution" rather than the much
    stronger, and wrong, "all isolates are exchangeable".
    """
    observed = van_elteren(strata)
    if observed != observed:
        return float("nan")
    rng = random.Random(seed)
    hits = 0
    pools = [[v for v, _ in s] for s in strata]
    labels = [[hom for _, hom in s] for s in strata]
    for _ in range(iterations):
        shuffled = []
        for vals, labs in zip(pools, labels, strict=True):
            perm = list(labs)
            rng.shuffle(perm)
            shuffled.append(list(zip(vals, perm, strict=True)))
        s_star = van_elteren(shuffled)
        if s_star == s_star and abs(s_star) >= abs(observed):
            hits += 1
    return (1 + hits) / (1 + iterations)

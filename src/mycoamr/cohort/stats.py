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
from collections.abc import Sequence

#: Fixed by ANALYSIS_PLAN.md v1.0. Changing it would change the analysis.
SEED = 20261210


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
    if len(x) != len(y) or len(x) < 3:
        return None
    rng = random.Random(seed)
    n = len(x)
    rhos: list[float] = []
    for _ in range(resamples):
        idx = [rng.randrange(n) for _ in range(n)]
        rho = spearman([x[i] for i in idx], [y[i] for i in idx])
        if not math.isnan(rho):
            rhos.append(rho)
    if len(rhos) < resamples // 2:
        return None
    rhos.sort()
    lo = rhos[int((alpha / 2) * (len(rhos) - 1))]
    hi = rhos[int((1 - alpha / 2) * (len(rhos) - 1))]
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

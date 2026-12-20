"""Estimate design sensitivity for the cohort's small-sample primary test.

This is a post hoc Gaussian-copula sensitivity analysis, not observed power.
It preserves the empirical endpoint margins and their ties.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from mycoamr.cohort.stats import average_ranks, spearman

ALPHA = 0.05
TARGET_POWER = 0.8
NULL_SEED = 20261213
SIMULATION_SEED = 20261214


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _wilson(successes: int, total: int) -> tuple[float, float]:
    z = 1.959963984540054
    proportion = successes / total
    denominator = 1 + z * z / total
    centre = (proportion + z * z / (2 * total)) / denominator
    margin = (
        z
        * math.sqrt(proportion * (1 - proportion) / total + z * z / (4 * total * total))
        / denominator
    )
    return (max(0.0, centre - margin), min(1.0, centre + margin))


def _permutation_cutoff(
    x_ranks: np.ndarray,
    y_ranks: np.ndarray,
    *,
    permutations: int,
    alpha: float,
) -> float:
    x_centered = x_ranks - x_ranks.mean()
    y_centered = y_ranks - y_ranks.mean()
    denominator = math.sqrt(
        float(x_centered @ x_centered) * float(y_centered @ y_centered)
    )
    rng = np.random.default_rng(NULL_SEED)
    absolute_rhos = []
    for start in range(0, permutations, 50_000):
        size = min(50_000, permutations - start)
        indices = np.argsort(rng.random((size, len(x_ranks))), axis=1)
        permuted_y = y_ranks[indices]
        rhos = (permuted_y - y_ranks.mean()) @ x_centered / denominator
        absolute_rhos.append(np.abs(rhos))

    values, counts = np.unique(np.concatenate(absolute_rhos), return_counts=True)
    tail_counts = np.cumsum(counts[::-1])[::-1]
    estimated_p = (tail_counts + 1) / (permutations + 1)
    allowed = np.flatnonzero(estimated_p <= alpha)
    if not len(allowed):
        raise ValueError(
            "The simulated permutation distribution has no rejection cutoff"
        )
    return float(values[allowed[0]])


def _simulate_point(
    x_sorted_ranks: np.ndarray,
    y_sorted_ranks: np.ndarray,
    critical_rho: float,
    latent_correlation: float,
    *,
    simulations: int,
    rng: np.random.Generator,
) -> dict[str, float]:
    n = len(x_sorted_ranks)
    x_mean = float(x_sorted_ranks.mean())
    y_mean = float(y_sorted_ranks.mean())
    denominator = math.sqrt(
        float(((x_sorted_ranks - x_mean) ** 2).sum())
        * float(((y_sorted_ranks - y_mean) ** 2).sum())
    )
    successes = 0
    rho_sum = 0.0
    for start in range(0, simulations, 10_000):
        size = min(10_000, simulations - start)
        latent_x = rng.standard_normal((size, n))
        latent_y = latent_correlation * latent_x + math.sqrt(
            1 - latent_correlation**2
        ) * rng.standard_normal((size, n))
        rank_x = np.argsort(np.argsort(latent_x, axis=1), axis=1)
        rank_y = np.argsort(np.argsort(latent_y, axis=1), axis=1)
        sample_x = x_sorted_ranks[rank_x]
        sample_y = y_sorted_ranks[rank_y]
        rhos = ((sample_x - x_mean) * (sample_y - y_mean)).sum(axis=1) / denominator
        successes += int(np.count_nonzero(np.abs(rhos) >= critical_rho))
        rho_sum += float(rhos.sum())

    return {
        "latent_gaussian_correlation": latent_correlation,
        "mean_sample_spearman": rho_sum / simulations,
        "power": successes / simulations,
        "power_ci_95": list(_wilson(successes, simulations)),
        "simulations": simulations,
    }


def analyze(
    report_path: Path,
    *,
    simulations: int = 50_000,
    refinement_simulations: int = 100_000,
    null_permutations: int = 200_000,
) -> dict[str, object]:
    if min(simulations, refinement_simulations, null_permutations) <= 0:
        raise ValueError("Simulation and permutation counts must be positive")

    source = json.loads(report_path.read_text(encoding="utf-8"))
    complete = [row for row in source["series"] if row.get("complete")]
    primary_n = source["primary"]["n"]
    if len(complete) != primary_n:
        raise ValueError(
            f"Primary n={primary_n} does not match {len(complete)} complete series"
        )
    if len(complete) < 3:
        raise ValueError("At least three complete series are required")

    x = [float(row["unbuffered_delta"]) for row in complete]
    y = [float(row["mic_fold_change"]) for row in complete]
    observed_rho = spearman(x, y)
    x_ranks = np.asarray(average_ranks(x), dtype=float)
    y_ranks = np.asarray(average_ranks(y), dtype=float)
    if not np.isfinite(observed_rho):
        raise ValueError("The primary endpoint has no estimable Spearman correlation")

    critical_rho = _permutation_cutoff(
        x_ranks,
        y_ranks,
        permutations=null_permutations,
        alpha=ALPHA,
    )
    rng = np.random.default_rng(SIMULATION_SEED)
    x_sorted_ranks = np.sort(x_ranks)
    y_sorted_ranks = np.sort(y_ranks)
    coarse = [
        _simulate_point(
            x_sorted_ranks,
            y_sorted_ranks,
            critical_rho,
            float(latent),
            simulations=simulations,
            rng=rng,
        )
        for latent in np.linspace(0, 0.99, 51)
    ]

    lower = None
    upper = None
    for point in coarse:
        if point["power"] >= TARGET_POWER:
            upper = point
            break
        lower = point

    curve = {point["latent_gaussian_correlation"]: point for point in coarse}
    if lower is not None and upper is not None:
        for latent in np.linspace(
            lower["latent_gaussian_correlation"],
            upper["latent_gaussian_correlation"],
            11,
        )[1:-1]:
            refined = _simulate_point(
                x_sorted_ranks,
                y_sorted_ranks,
                critical_rho,
                float(latent),
                simulations=refinement_simulations,
                rng=rng,
            )
            curve[refined["latent_gaussian_correlation"]] = refined

    power_curve = [curve[key] for key in sorted(curve)]
    mde = next(
        (point for point in power_curve if point["power"] >= TARGET_POWER),
        None,
    )
    primary = source["primary"]
    return {
        "input_report": report_path.as_posix(),
        "input_sha256": _sha256(report_path),
        "analysis_plan_sha256": source["plan_sha256"],
        "n": primary_n,
        "observed_spearman": observed_rho,
        "observed_permutation_p": primary["p"],
        "observed_bootstrap_ci_95": primary["ci"],
        "alpha_two_sided": ALPHA,
        "target_power": TARGET_POWER,
        "critical_absolute_spearman": critical_rho,
        "null_permutations": null_permutations,
        "null_seed": NULL_SEED,
        "simulation_seed": SIMULATION_SEED,
        "alternative_model": (
            "Gaussian copula with the empirical unbuffered-delta and MIC-fold "
            "margins fixed; empirical ties are preserved."
        ),
        "mde": mde,
        "power_curve": power_curve,
        "limitations": [
            "Post hoc design sensitivity, not observed power or a preregistered analysis.",
            "The Gaussian-copula dependence model is an assumption.",
            "The empirical margins are conditioned on the observed ten series.",
            "Permutation and power probabilities are Monte Carlo estimates.",
        ],
    }


def render_markdown(report: dict[str, object]) -> str:
    mde = report["mde"]
    mde_simulations = "not applicable" if mde is None else f"{mde['simulations']:,}"
    if mde is None:
        mde_text = "80% power was not reached over the simulated effect grid."
    else:
        mde_text = (
            f"At the first simulated point reaching 80% power, the latent "
            f"Gaussian correlation was {mde['latent_gaussian_correlation']:.3f}, "
            f"the mean sample Spearman rho was {mde['mean_sample_spearman']:.3f}, "
            f"and estimated power was {mde['power']:.3f} "
            f"(Monte Carlo 95% CI "
            f"{mde['power_ci_95'][0]:.3f}-{mde['power_ci_95'][1]:.3f})."
        )

    selected = []
    for target in (0.0, 0.3, 0.5, 0.7, 0.8):
        point = min(
            report["power_curve"],
            key=lambda row: abs(row["mean_sample_spearman"] - target),
        )
        if point not in selected:
            selected.append(point)
    table = "\n".join(
        f"| {point['latent_gaussian_correlation']:.3f} | "
        f"{point['mean_sample_spearman']:.3f} | "
        f"{point['power']:.3f} |"
        for point in selected
    )
    return f"""# Cohort primary-endpoint design sensitivity

- Series: {report["n"]}
- Observed Spearman rho: {report["observed_spearman"]:.3f}
- Observed permutation p: {report["observed_permutation_p"]:.4f}
- Observed 95% bootstrap CI: {report["observed_bootstrap_ci_95"]}
- Two-sided alpha: {report["alpha_two_sided"]}
- Estimated critical |rho|: {report["critical_absolute_spearman"]:.3f}
- Null permutations: {report["null_permutations"]:,}
- Simulations per coarse point: {report["power_curve"][0]["simulations"]:,}
- Simulations at the MDE refinement point: {mde_simulations}

## Detectable effect

{mde_text}

The simulation uses a Gaussian copula and fixes the empirical endpoint
margins, preserving the ties in the {report["n"]} observed series. The table shows
selected points from the model-based power curve:

| Latent Gaussian correlation | Mean sample Spearman rho | Estimated power |
|---:|---:|---:|
{table}

This is a post hoc design-sensitivity analysis, not observed power. Its result
depends on the Gaussian-copula assumption and the observed marginal
distributions. The observed effect estimate is below the estimated 80% MDE;
the null primary test therefore does not rule out moderate associations.
Permutation and power estimates are Monte Carlo approximations. The
pre-registered endpoint and test are unchanged.

Input report SHA-256: `{report["input_sha256"]}`
"""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--report",
        type=Path,
        default=Path("data/validation/cohort_recovered_batches_1_to_3.json"),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/validation/cohort_power_sensitivity.md"),
    )
    parser.add_argument(
        "--json",
        type=Path,
        default=Path("data/validation/cohort_power_sensitivity.json"),
    )
    parser.add_argument("--simulations", type=int, default=50_000)
    parser.add_argument("--refinement-simulations", type=int, default=100_000)
    parser.add_argument("--null-permutations", type=int, default=200_000)
    args = parser.parse_args()

    report = analyze(
        args.report,
        simulations=args.simulations,
        refinement_simulations=args.refinement_simulations,
        null_permutations=args.null_permutations,
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(render_markdown(report), encoding="utf-8")
    args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(render_markdown(report))
    print(f"wrote {args.out} and {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

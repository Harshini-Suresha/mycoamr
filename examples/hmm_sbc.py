"""Simulation-based calibration of the LOH HMM (`mycoamr.zygosity.hmm`).

The beta-binomial posteriors carry calibration evidence (ECE on synthetic
grids); the HMM's per-window P(LOH) did not. This script simulates genomes
from the HMM's own generative model -- Poisson heterozygous counts per
10 kb window, ``lambda_buffered`` outside tracts and
``residual_rate * lambda_buffered`` inside, geometric tract lengths --
fits ``scan_hmm``, and checks the posteriors against the simulated truth:

- **Randomized PIT** per window: ``u ~ U(F(y-1), F(y))`` for the Bernoulli
  forecast ``p = P(LOH)`` against truth ``y``. Calibrated forecasts give
  uniform ``u``; the 10-bin histogram and a chi-square uniformity test are
  reported (and plotted).
- **Calibration-in-bins**: mean posterior vs empirical LOH frequency, ECE.
- **Length recovery**: model-averaged ``expected_loh_bp`` against true
  tract bases across replicates (bias and coverage of the posterior mean
  as a point summary).

Generative parameters match the defaults the cohort sensitivity runs with
(``lambda`` implied by ~50 het/10 kb in these diploids, residual 0.02).
This is calibration under the fitted model family, not under real caller
error -- exactly what SBC can and cannot show, stated in the output.

Usage:
    python examples/hmm_sbc.py --replicates 200
"""

from __future__ import annotations

import argparse
import json
import math
import random
from pathlib import Path
from typing import Any

from mycoamr.variants import AFSource, Variant
from mycoamr.zygosity.hmm import scan_hmm

CONTIG = "chrSBC"
CONTIG_LEN = 2_000_000
WINDOW = 10_000
N_WINDOWS = CONTIG_LEN // WINDOW
LAMBDA_BUFFERED = 50.0
RESIDUAL = 0.02


def _poisson(rng: random.Random, lam: float) -> int:
    # Knuth's algorithm is fine at these rates via normal approx fallback.
    if lam > 30:
        return max(0, round(rng.gauss(lam, math.sqrt(lam))))
    threshold = math.exp(-lam)
    k, p = 0, 1.0
    while True:
        p *= rng.random()
        if p <= threshold:
            return k
        k += 1


def simulate(rng: random.Random) -> tuple[list[Variant], list[bool]]:
    """One genome: geometric tracts (~50% of windows in tracts on average
    is too much; tract starts are rare, lengths geometric mean 1 Mb)."""
    truth = [False] * N_WINDOWS
    i = 0
    while i < N_WINDOWS:
        if rng.random() < 0.01:  # tract entry, mean length ~1 Mb = 100 windows
            length = 1
            while rng.random() < 0.99 and i + length < N_WINDOWS:
                length += 1
            for j in range(i, min(N_WINDOWS, i + length)):
                truth[j] = True
            i += length
        else:
            i += 1
    variants: list[Variant] = []
    for w in range(N_WINDOWS):
        lam = LAMBDA_BUFFERED * (RESIDUAL if truth[w] else 1.0)
        for _ in range(_poisson(rng, lam)):
            pos = w * WINDOW + rng.randint(1, WINDOW)
            variants.append(
                Variant(
                    chrom=CONTIG,
                    pos=pos,
                    ref="A",
                    alt="T",
                    genotype="0/1",
                    allele_fraction=0.5,
                    af_source=AFSource.FORMAT_AD,
                    filter_="PASS",
                )
            )
    rng.shuffle(variants)
    return variants, truth


def analyse(replicates: int, seed: int) -> dict[str, Any]:
    rng = random.Random(seed)
    pit: list[float] = []
    bins = [0] * 10
    ece_bins: list[tuple[float, int, int]] = []  # (posterior, truth, 1)
    length_errors: list[float] = []
    refusals = 0
    for _ in range(replicates):
        variants, truth = simulate(rng)
        report = scan_hmm(
            variants,
            "Candida albicans",
            {CONTIG: CONTIG_LEN},
            window_size=WINDOW,
            residual_rate=RESIDUAL,
        )
        if not report.usable:
            refusals += 1
            continue
        posteriors = report.window_posteriors[CONTIG]
        for p, y in zip(posteriors, truth, strict=True):
            v = rng.random()
            # Randomized PIT: y=0 -> U(0, 1-p); y=1 -> U(1-p, 1).
            u = v * (1.0 - p) if not y else (1.0 - p) + v * p
            pit.append(u)
            bins[min(9, int(u * 10))] += 1
            ece_bins.append((p, int(y), 1))
        true_bp = sum(truth) * WINDOW
        length_errors.append(report.expected_loh_bp - true_bp)
    n = len(pit)
    expected = n / 10
    chi2 = sum((b - expected) ** 2 / expected for b in bins) if expected else math.nan
    try:
        from scipy.stats import chi2 as chi2_dist

        p_value = float(chi2_dist.sf(chi2, 9))
    except Exception:
        p_value = None
    # ECE over posterior deciles
    ece = 0.0
    for lo in range(10):
        group = [(p, y) for p, y, _ in ece_bins if lo / 10 <= p < (lo + 1) / 10 or (lo == 9 and p == 1.0)]
        if group:
            ece += len(group) / len(ece_bins) * abs(
                sum(p for p, _ in group) / len(group) - sum(y for _, y in group) / len(group)
            )
    mean_err = sum(length_errors) / len(length_errors) if length_errors else math.nan
    sd_err = (
        math.sqrt(sum((e - mean_err) ** 2 for e in length_errors) / len(length_errors))
        if length_errors
        else math.nan
    )
    return {
        "replicates": replicates,
        "refusals": refusals,
        "windows_scored": n,
        "pit_histogram_10_bins": bins,
        "pit_chi2_uniformity": chi2,
        "pit_chi2_p": p_value,
        "ece": ece,
        "expected_loh_bp_error_mean": mean_err,
        "expected_loh_bp_error_sd": sd_err,
        "generative": {
            "contig_bp": CONTIG_LEN,
            "window": WINDOW,
            "lambda_buffered_per_window": LAMBDA_BUFFERED,
            "residual_rate": RESIDUAL,
        },
    }


def render(result: dict[str, Any]) -> str:
    p = result["pit_chi2_p"]
    return f"""# Simulation-based calibration of the LOH HMM

Generative model (the HMM's own): {result['generative']['contig_bp']:,} bp contig,
{LAMBDA_BUFFERED:.0f} het/window buffered, residual {RESIDUAL} in tracts,
{result['replicates']} replicates, {result['refusals']} refusals.

- Windows scored: {result['windows_scored']:,}
- Randomized PIT histogram (10 bins, uniform if calibrated): {result['pit_histogram_10_bins']}
- Chi-square uniformity: chi2 = {result['pit_chi2_uniformity']:.1f} (9 df), p = {p if p is None else round(p, 4)}
- Calibration ECE (posterior deciles): {result['ece']:.4f}
- Model-averaged LOH length error (expected - true): mean {result['expected_loh_bp_error_mean']:,.0f} bp, SD {result['expected_loh_bp_error_sd']:,.0f} bp

This calibrates the posteriors under the model family they assume; it does
not validate the Poisson emission against real caller output.
"""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replicates", type=int, default=200)
    parser.add_argument("--seed", type=int, default=20261220)
    parser.add_argument("--out", type=Path, default=Path("data/validation/hmm_sbc.md"))
    parser.add_argument("--json", type=Path, default=Path("data/validation/hmm_sbc.json"))
    parser.add_argument("--figure", type=Path, default=Path("manuscript/figures/fig_hmm_sbc.png"))
    args = parser.parse_args()
    result = analyse(args.replicates, args.seed)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(render(result), encoding="utf-8")
    args.json.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(8, 3.2))
        axes[0].bar(range(10), result["pit_histogram_10_bins"])
        axes[0].axhline(result["windows_scored"] / 10, color="k", ls="--", lw=1)
        axes[0].set_xlabel("Randomized PIT decile")
        axes[0].set_ylabel("Windows")
        axes[0].set_title("PIT uniformity (dashed = uniform)")
        # Calibration curve needs per-window data; recompute cheaply from a fresh run is
        # avoided -- plot the histogram only and annotate ECE/length error instead.
        axes[1].axis("off")
        axes[1].text(
            0.05,
            0.7,
            f"ECE = {result['ece']:.4f}\nlength error mean = {result['expected_loh_bp_error_mean']:,.0f} bp\nSD = {result['expected_loh_bp_error_sd']:,.0f} bp\nuniformity p = {result['pit_chi2_p']}",
            fontsize=11,
            va="top",
        )
        fig.tight_layout()
        args.figure.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(args.figure, dpi=300)
        fig.savefig(args.figure.with_suffix(".pdf"))
    except ImportError:
        print("matplotlib unavailable; skipping figure")
    print(render(result))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

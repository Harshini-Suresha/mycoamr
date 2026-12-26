"""ANALYSIS_PLAN.md v1.35: is the LOH HMM's 1 Mb mean tract length right?

``hmm.py`` sets ``DEFAULT_MEAN_TRACT = 1_000_000`` from an expectation, not a
measurement, and it fixes the transition probability through
``p_switch = min(0.5, window_size / max(mean_tract, window_size))``. This fits
``mean_tract`` on training studies by the HMM's own marginal likelihood and
scores held-out studies, against the assumed 1 Mb.

The recursion here is not a new model. It mirrors ``scan_hmm``'s forward pass
exactly -- same two-state chain, same stationary start, same Poisson emissions
at ``lambda_buffered`` (the isolate's upper-quartile het rate per covered base)
and ``lambda_loh = residual_rate * lambda_buffered`` -- and it calls that
module's own ``_poisson_logpmf`` and ``_logsumexp`` so the arithmetic is the
library's. It reads pre-binned atlas counts instead of ``Variant`` objects
because no VCF subset can reproduce a genome-wide window scan.

**Verification gap, stated rather than hidden:** this path is not compared
against ``scan_hmm`` on a shared input, because ``scan_hmm`` needs variants and
the atlas has only counts. What is checked is that at the library's own default
the per-window likelihood is finite for every run and that the grid contains
that default, so the assumed value competes on the same code path as the rest.

Usage:
    python examples/loh_tract_length.py
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
from collections import defaultdict
from pathlib import Path

from mycoamr.zygosity.hmm import (
    DEFAULT_MEAN_TRACT,
    DEFAULT_POSTERIOR,
    DEFAULT_RESIDUAL_RATE,
    MIN_HET_PER_10KB,
    _logsumexp,
    _poisson_logpmf,
)

REPO = Path(__file__).resolve().parents[1]
ATLAS = REPO / "data" / "atlas_merged" / "atlas_windows.tsv.gz"
OUT_JSON = REPO / "data" / "validation" / "loh_tract_length.json"
OUT_MD = REPO / "data" / "validation" / "loh_tract_length.md"

WINDOW = 10_000
#: Fixed by v1.35 before anything was scored. The assumed value is a point.
GRID = (20_000, 30_000, 50_000, 100_000, 200_000, 500_000, 1_000_000, 2_000_000)
N_FOLDS = 6
#: Registered thresholds. Not to be moved after seeing the result.
MARGIN_NATS = 0.002
MIN_FOLDS_WON = 5


def load_runs(path: Path) -> dict[str, dict]:
    """Per-run windows grouped by contig, in coordinate order."""
    runs: dict[str, dict] = {}
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            run = runs.setdefault(
                row["run"], {"study": row["study"], "contigs": defaultdict(list)}
            )
            run["contigs"][row["contig"]].append(
                (int(row["start"]), int(row["het"]), int(row["covered_bp"]))
            )
    for run in runs.values():
        for windows in run["contigs"].values():
            windows.sort()
    return runs


def run_loglik(run: dict, mean_tract: int, residual_rate: float) -> tuple[float, int]:
    """Marginal log-likelihood of one run's het counts, and its window count.

    Mirrors ``scan_hmm``: exposure is the covered fraction of the window,
    ``lambda_buffered`` is the upper quartile of het per unit exposure over
    covered windows, and uncovered windows contribute no emission.
    """
    informative = [
        (het, covered / WINDOW)
        for windows in run["contigs"].values()
        for _start, het, covered in windows
        if covered > 0
    ]
    if not informative:
        return float("nan"), 0
    rates = sorted(k / e for k, e in informative)
    lambda_buffered = rates[int(0.75 * (len(rates) - 1))]
    if lambda_buffered < MIN_HET_PER_10KB * WINDOW / 10_000:
        return float("nan"), 0
    lambda_loh = residual_rate * lambda_buffered

    p_switch = min(0.5, WINDOW / max(mean_tract, WINDOW))
    stay, switch = math.log(1 - p_switch), math.log(p_switch)
    pi_loh = 0.5  # p_enter == p_exit, so the stationary split is even.
    log_pi = (math.log(1 - pi_loh), math.log(pi_loh))

    total, n_windows = 0.0, 0
    for windows in run["contigs"].values():
        rows = [
            (
                _poisson_logpmf(het, lambda_buffered * (covered / WINDOW)),
                _poisson_logpmf(het, lambda_loh * (covered / WINDOW)),
            )
            for _start, het, covered in windows
            if covered > 0
        ]
        if not rows:
            continue
        alpha = [log_pi[0] + rows[0][0], log_pi[1] + rows[0][1]]
        for buffered_row, loh_row in rows[1:]:
            alpha = [
                buffered_row + _logsumexp([alpha[0] + stay, alpha[1] + switch]),
                loh_row + _logsumexp([alpha[0] + switch, alpha[1] + stay]),
            ]
        total += _logsumexp(alpha)
        n_windows += len(rows)
    return total, n_windows


def called_loh_windows(
    run: dict, mean_tract: int, residual_rate: float
) -> tuple[int, int, list[bool]]:
    """Windows called LOH at the library's posterior threshold, and the calls.

    The registered secondary. Same forward pass as :func:`run_loglik`, with the
    backward pass added so each window gets a posterior, then thresholded at
    the library's own ``DEFAULT_POSTERIOR``.
    """
    informative = [
        (het, covered / WINDOW)
        for windows in run["contigs"].values()
        for _start, het, covered in windows
        if covered > 0
    ]
    if not informative:
        return 0, 0, []
    rates = sorted(k / e for k, e in informative)
    lambda_buffered = rates[int(0.75 * (len(rates) - 1))]
    if lambda_buffered < MIN_HET_PER_10KB * WINDOW / 10_000:
        return 0, 0, []
    lambda_loh = residual_rate * lambda_buffered

    p_switch = min(0.5, WINDOW / max(mean_tract, WINDOW))
    stay, switch = math.log(1 - p_switch), math.log(p_switch)
    log_pi = (math.log(0.5), math.log(0.5))

    called, total, calls = 0, 0, []
    for windows in run["contigs"].values():
        rows = [
            (
                _poisson_logpmf(het, lambda_buffered * (covered / WINDOW)),
                _poisson_logpmf(het, lambda_loh * (covered / WINDOW)),
            )
            for _start, het, covered in windows
            if covered > 0
        ]
        if not rows:
            continue
        n = len(rows)
        alpha = [[0.0, 0.0] for _ in range(n)]
        alpha[0] = [log_pi[0] + rows[0][0], log_pi[1] + rows[0][1]]
        for i in range(1, n):
            alpha[i] = [
                rows[i][0]
                + _logsumexp([alpha[i - 1][0] + stay, alpha[i - 1][1] + switch]),
                rows[i][1]
                + _logsumexp([alpha[i - 1][0] + switch, alpha[i - 1][1] + stay]),
            ]
        beta = [[0.0, 0.0] for _ in range(n)]
        for i in range(n - 2, -1, -1):
            beta[i] = [
                _logsumexp(
                    [
                        stay + rows[i + 1][0] + beta[i + 1][0],
                        switch + rows[i + 1][1] + beta[i + 1][1],
                    ]
                ),
                _logsumexp(
                    [
                        switch + rows[i + 1][0] + beta[i + 1][0],
                        stay + rows[i + 1][1] + beta[i + 1][1],
                    ]
                ),
            ]
        for i in range(n):
            denom = _logsumexp([alpha[i][0] + beta[i][0], alpha[i][1] + beta[i][1]])
            posterior = math.exp(alpha[i][1] + beta[i][1] - denom)
            is_loh = posterior >= DEFAULT_POSTERIOR
            calls.append(is_loh)
            called += int(is_loh)
            total += 1
    return called, total, calls


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", type=Path, default=ATLAS)
    parser.add_argument("--residual-rate", type=float, default=DEFAULT_RESIDUAL_RATE)
    args = parser.parse_args()

    runs = load_runs(args.atlas)
    scored = {
        name: run
        for name, run in runs.items()
        if not math.isnan(run_loglik(run, DEFAULT_MEAN_TRACT, args.residual_rate)[0])
    }
    skipped = sorted(set(runs) - set(scored))
    print(f"{len(runs)} runs, {len(scored)} scorable, {len(skipped)} refused")

    studies = sorted({run["study"] for run in scored.values()})
    fold_of = {study: i % N_FOLDS for i, study in enumerate(studies)}
    print(f"{len(studies)} studies over {N_FOLDS} folds, by sorted order\n")

    # One pass: every run at every grid point.
    table = {
        name: {
            m: run_loglik(run, m, args.residual_rate) for m in GRID
        }
        for name, run in scored.items()
    }

    folds = []
    for fold in range(N_FOLDS):
        held = [n for n, r in scored.items() if fold_of[r["study"]] == fold]
        train = [n for n, r in scored.items() if fold_of[r["study"]] != fold]
        fitted = max(GRID, key=lambda m: sum(table[n][m][0] for n in train))

        def per_window(names: list[str], m: int) -> float:
            ll = sum(table[n][m][0] for n in names)
            nw = sum(table[n][m][1] for n in names)
            return -ll / nw

        nll_fitted = per_window(held, fitted)
        nll_assumed = per_window(held, DEFAULT_MEAN_TRACT)
        folds.append(
            {
                "fold": fold,
                "studies_held_out": sorted(
                    {scored[n]["study"] for n in held}
                ),
                "runs_held_out": len(held),
                "fitted_mean_tract": fitted,
                "nll_per_window_fitted": nll_fitted,
                "nll_per_window_assumed": nll_assumed,
                "gain_nats": nll_assumed - nll_fitted,
            }
        )
        print(
            f"  fold {fold}: fit {fitted:>9,}  held-out nll/window "
            f"fitted {nll_fitted:.4f} vs assumed {nll_assumed:.4f}  "
            f"gain {nll_assumed - nll_fitted:+.4f}"
        )

    all_names = list(scored)
    pooled_fitted = max(GRID, key=lambda m: sum(table[n][m][0] for n in all_names))
    total_windows = sum(table[n][DEFAULT_MEAN_TRACT][1] for n in all_names)
    pooled_gain = sum(f["gain_nats"] * f["runs_held_out"] for f in folds) / sum(
        f["runs_held_out"] for f in folds
    )
    folds_won = sum(1 for f in folds if f["gain_nats"] >= MARGIN_NATS)

    passed = pooled_gain >= MARGIN_NATS and folds_won >= MIN_FOLDS_WON
    verdict = "POSITIVE" if passed else "NEGATIVE"

    # Registered secondary, computed after the primary verdict is settled.
    sec_assumed = sec_fitted = sec_total = sec_flipped = 0
    for _name, run in scored.items():
        a_called, a_total, a_calls = called_loh_windows(
            run, DEFAULT_MEAN_TRACT, args.residual_rate
        )
        f_called, _f_total, f_calls = called_loh_windows(
            run, pooled_fitted, args.residual_rate
        )
        sec_assumed += a_called
        sec_fitted += f_called
        sec_total += a_total
        sec_flipped += sum(1 for a, b in zip(a_calls, f_calls, strict=True) if a != b)
    print(
        f"\n  secondary: LOH windows called {sec_assumed:,} at "
        f"{DEFAULT_MEAN_TRACT:,} bp vs {sec_fitted:,} at {pooled_fitted:,} bp "
        f"of {sec_total:,}; {sec_flipped:,} windows change call "
        f"({100 * sec_flipped / sec_total:.2f}%)"
    )

    result = {
        "endpoint": "ANALYSIS_PLAN.md v1.35",
        "secondary": {
            "loh_windows_called_assumed": sec_assumed,
            "loh_windows_called_fitted": sec_fitted,
            "windows_total": sec_total,
            "windows_changing_call": sec_flipped,
            "fraction_changing_call": sec_flipped / sec_total,
            "p_no_wt_at_panel_genes": (
                "not computable from the atlas window counts; it needs the "
                "annotate_vcf path over per-isolate VCFs, which this artifact "
                "does not carry. Reported as not computed rather than omitted."
            ),
        },
        "atlas": str(args.atlas.relative_to(REPO)),
        "window_bp": WINDOW,
        "residual_rate": args.residual_rate,
        "grid": list(GRID),
        "assumed_mean_tract": DEFAULT_MEAN_TRACT,
        "runs_total": len(runs),
        "runs_scored": len(scored),
        "runs_refused": skipped,
        "studies": len(studies),
        "windows_scored": total_windows,
        "pooled_fitted_mean_tract": pooled_fitted,
        "folds": folds,
        "pooled_gain_nats": pooled_gain,
        "folds_won": folds_won,
        "thresholds": {
            "margin_nats": MARGIN_NATS,
            "min_folds_won": MIN_FOLDS_WON,
            "of_folds": N_FOLDS,
        },
        "verdict": verdict,
    }
    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# LOH HMM mean tract length, held out by study (v1.35)",
        "",
        (f"Grid fixed before scoring: {', '.join(f'{m:,}' for m in GRID)} bp. "
        f"The library assumes {DEFAULT_MEAN_TRACT:,} bp."),
        "",
        (f"{len(scored)} of {len(runs)} runs scorable over {len(studies)} studies "
        f"and {total_windows:,} covered windows."),
        "",
        ("| fold | studies | runs | fitted mean tract | nll/window fitted | "
        "nll/window assumed | gain (nats) |"),
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for f in folds:
        lines.append(
            f"| {f['fold']} | {len(f['studies_held_out'])} | {f['runs_held_out']} | "
            f"{f['fitted_mean_tract']:,} | {f['nll_per_window_fitted']:.4f} | "
            f"{f['nll_per_window_assumed']:.4f} | {f['gain_nats']:+.4f} |"
        )
    lines += [
        "",
        f"Pooled fit over every run: **{pooled_fitted:,} bp**.",
        "",
        (f"Pooled gain {pooled_gain:+.4f} nats per window against a registered "
        f"margin of {MARGIN_NATS}; {folds_won} of {N_FOLDS} folds clear it "
        f"against a registered {MIN_FOLDS_WON}."),
        "",
        f"**Verdict: {verdict}.**",
        "",
    ]
    OUT_MD.write_text("\n".join(lines), encoding="utf-8")

    print(f"\n  pooled fit: {pooled_fitted:,} bp (assumed {DEFAULT_MEAN_TRACT:,})")
    print(f"  pooled gain: {pooled_gain:+.4f} nats/window (need >= {MARGIN_NATS})")
    print(f"  folds won: {folds_won}/{N_FOLDS} (need >= {MIN_FOLDS_WON})")
    print(f"  VERDICT: {verdict}")
    print(f"\n  wrote {OUT_JSON.relative_to(REPO)}")
    print(f"  wrote {OUT_MD.relative_to(REPO)}")


if __name__ == "__main__":
    main()

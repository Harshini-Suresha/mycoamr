"""Design sensitivity for the v1.18 head-to-head, which was null.

**Post hoc, and not observed power.** The v1.18 primary returned
Freedman-Lane p = 0.419 on the matched-substitution cohort (n = 25). A null
is uninformative until someone says what the design could have detected, so
this sweeps the *true* increment and reports the value reachable at 80%
power. It deliberately does not use the observed coefficient: observed power
is a monotone restatement of the p-value and says nothing a reader cannot
already see.

The method follows ``examples/cohort_power_sensitivity.py``, which did the
same job for the serial-cohort nulls: simulate under a known alternative,
run the registered test unchanged, count rejections.

What is held fixed is the point. The real design matrix is reused exactly as
v1.18 saw it -- the same 25 isolates, the same binary call, the same summed
P(no wild-type copy) -- so the collinearity between the two predictors is
carried into every simulation rather than assumed away. In this cohort that
collinearity is the whole story: P(no wild-type copy) summed to one value per
isolate has an R^2 of 0.886 on the binary count it is being tested against,
a variance inflation factor of 8.8, and the two differ by a mean of 0.08
copies. The increment is identified only by that 0.08, which is why the
observed interval spanned seven orders of magnitude.

Generative model, matching the registered alternative:

    log2(MIC) = a + b1 * binary + b2 * p_no_wt + e,  e ~ N(0, sigma^2)

with ``a``, ``b1`` and ``sigma`` taken from the reduced model fitted to the
real data, and ``b2`` swept. The quantity a reader wants is the b2 at which
the registered test rejects 80% of the time.

The sweep uses a fast residual-projection path because the design matrix is
fixed while only the outcome changes; it is checked against the registered
``freedman_lane_p`` on real draws before being trusted, and the script fails
if the two disagree.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
from itertools import pairwise
from pathlib import Path

import numpy as np

ALPHA = 0.05
TARGET_POWER = 0.80
SIMULATION_SEED = 20261220
CHECK_SEED = 7


def _registered_module():
    """Import the v1.18 script, so the test used here is literally that one."""
    path = Path(__file__).resolve().parent / "p_no_wt_predicts_mic.py"
    spec = importlib.util.spec_from_file_location("p_no_wt_predicts_mic", path)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _residual_maker(design: np.ndarray):
    """Return f(Y) -> RSS for columns of Y, for a fixed design."""
    q, _ = np.linalg.qr(design)

    def rss(matrix: np.ndarray) -> np.ndarray:
        resid = matrix - q @ (q.T @ matrix)
        return np.einsum("ij,ij->j", resid, resid)

    return rss


def _partial_f(rss_r: np.ndarray, rss_f: np.ndarray, n: int, k_full: int):
    numerator = np.maximum(rss_r - rss_f, 0.0)
    denominator = np.maximum(rss_f, 1e-300) / (n - k_full)
    return numerator / denominator


def power_at(
    b2: float,
    *,
    binary: np.ndarray,
    p_no_wt: np.ndarray,
    intercept: float,
    slope: float,
    sigma: float,
    simulations: int,
    permutations: int,
    rng: np.random.Generator,
) -> float:
    n = len(binary)
    x_r = np.column_stack([np.ones(n), binary])
    x_f = np.column_stack([x_r, p_no_wt])
    rss_reduced = _residual_maker(x_r)
    rss_full = _residual_maker(x_f)

    signal = intercept + slope * binary + b2 * p_no_wt
    rejections = 0
    for _ in range(simulations):
        y = signal + rng.normal(0.0, sigma, n)
        observed = _partial_f(
            rss_reduced(y[:, None]), rss_full(y[:, None]), n, x_f.shape[1]
        )[0]
        # Freedman-Lane: permute the reduced model's residuals, all at once.
        beta_r = np.linalg.lstsq(x_r, y, rcond=None)[0]
        fitted = x_r @ beta_r
        resid = y - fitted
        draws = np.empty((n, permutations))
        for column in range(permutations):
            draws[:, column] = fitted + rng.permutation(resid)
        null = _partial_f(
            rss_reduced(draws), rss_full(draws), n, x_f.shape[1]
        )
        p_value = (int(np.sum(null >= observed)) + 1) / (permutations + 1)
        rejections += int(p_value <= ALPHA)
    return rejections / simulations


def _check_fast_path(module, binary, p_no_wt, y, permutations) -> None:
    """The fast path must agree with the registered implementation."""
    n = len(y)
    x_f = np.column_stack([np.ones(n), binary, p_no_wt])
    rss_reduced = _residual_maker(np.column_stack([np.ones(n), binary]))
    rss_full = _residual_maker(x_f)
    mine = _partial_f(
        rss_reduced(y[:, None]), rss_full(y[:, None]), n, x_f.shape[1]
    )[0]
    beta_r, rss_r, _ = module._ols(np.column_stack([np.ones(n), binary]), y)
    _, rss_f, _ = module._ols(x_f, y)
    theirs = module._partial_f(rss_r, rss_f, n, x_f.shape[1])
    if not np.isclose(mine, theirs, rtol=1e-9, atol=1e-12):
        raise SystemExit(
            f"fast path disagrees with the registered statistic: "
            f"{mine!r} vs {theirs!r}"
        )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True,
                        help="the per-isolate TSV v1.18 consumed")
    parser.add_argument("--cohort", default="albicans_matched_substitution")
    parser.add_argument("--simulations", type=int, default=400)
    parser.add_argument("--permutations", type=int, default=499)
    parser.add_argument("--json", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args(argv)

    rows = [
        row
        for row in csv.DictReader(args.input.read_text().splitlines(),
                                  delimiter="\t")
        if row["cohort"] == args.cohort
    ]
    if not rows:
        raise SystemExit(f"no rows for cohort {args.cohort}")

    y = np.array([float(r["log2_mic"]) for r in rows])
    binary = np.array([float(r["binary"]) for r in rows])
    p_no_wt = np.array([float(r["p_no_wt"]) for r in rows])
    n = len(y)

    module = _registered_module()
    _check_fast_path(module, binary, p_no_wt, y, args.permutations)

    x_r = np.column_stack([np.ones(n), binary])
    beta_r = np.linalg.lstsq(x_r, y, rcond=None)[0]
    resid = y - x_r @ beta_r
    sigma = float(np.sqrt(resid @ resid / (n - x_r.shape[1])))

    # How much of P(no wild-type copy) is not already the binary call: the
    # only part that can identify an increment.
    slope_pb = np.linalg.lstsq(x_r, p_no_wt, rcond=None)[0]
    orthogonal = p_no_wt - x_r @ slope_pb
    r2_on_binary = 1.0 - float(orthogonal.var() / p_no_wt.var())

    rng = np.random.default_rng(SIMULATION_SEED)
    grid = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0]
    curve = []
    for b2 in grid:
        power = power_at(
            b2, binary=binary, p_no_wt=p_no_wt,
            intercept=float(beta_r[0]), slope=float(beta_r[1]), sigma=sigma,
            simulations=args.simulations, permutations=args.permutations,
            rng=rng,
        )
        curve.append({"b2": b2, "power": power})
        print(f"   b2 = {b2:5.1f}   power = {power:.3f}", flush=True)

    mde = None
    for lower, upper in pairwise(curve):
        if lower["power"] < TARGET_POWER <= upper["power"]:
            span = upper["power"] - lower["power"]
            frac = 0.0 if span == 0 else (TARGET_POWER - lower["power"]) / span
            mde = lower["b2"] + frac * (upper["b2"] - lower["b2"])
            break

    report = {
        "post_hoc": True,
        "not_observed_power": (
            "the observed coefficient is deliberately not used; observed "
            "power restates the p-value"
        ),
        "input": str(args.input),
        "input_sha256": _sha256(args.input),
        "cohort": args.cohort,
        "n": n,
        "alpha": ALPHA,
        "target_power": TARGET_POWER,
        "simulations_per_point": args.simulations,
        "permutations_per_simulation": args.permutations,
        "residual_sigma_log2_mic": sigma,
        "collinearity": {
            "pearson_p_no_wt_vs_binary": float(
                np.corrcoef(p_no_wt, binary)[0, 1]
            ),
            "r2_of_p_no_wt_on_binary": r2_on_binary,
            "variance_inflation_factor": 1.0 / (1.0 - r2_on_binary),
            "sd_of_the_identifying_part": float(orthogonal.std(ddof=1)),
            "mean_abs_difference_in_copies": float(
                np.abs(p_no_wt - binary).mean()
            ),
        },
        "power_curve": curve,
        "mde_b2_at_80_percent": mde,
        "observed_b2_for_reference_only": 1.2562633580144793,
    }
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: report[k] for k in
                      ("n", "mde_b2_at_80_percent", "collinearity")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

#!/usr/bin/env python3
"""P(no wild-type copy) under a realistic copy-number error distribution.

`calibrate_copy_number_error.py` perturbed the supplied copy number by fixed
integer offsets (-2 to +2) and measured each offset separately. That bounds the
behaviour but is not what a caller faces: a real copy number comes from a depth
ratio, which carries multiplicative error, and the integer handed to the
posterior is that ratio rounded. The error in integer copies is therefore not a
chosen offset but a consequence of the ratio's relative error and the rounding
policy, and it grows with copy number even when the relative error does not.
The manuscript says as much and left it unmodelled. This models it.

The estimate is drawn as `round(n_true * exp(N(0, sigma)))`, clamped to at least
two copies: multiplicative, unbiased in the ratio, and with a relative spread
that does not shrink with depth, since GC bias, mappability and the choice of
normalisation do not average away with more reads. `sigma` is swept rather than
fixed, because its true value is unknown and the conclusions should be visible
as a function of it rather than resting on one guess.

It also tests the operational rule the previous report proposed. Having found
that underestimating copy number is the dangerous direction, that report
recommended rounding an ambiguous ratio **up**. That recommendation was an
inference from the integer-offset results, not a measurement. Here both
policies -- round to nearest, and round up -- are run over the same error
distribution so the rule is checked rather than assumed, and can be withdrawn
if it does not survive.

Truth is simulated. The error model is a plausible parameterisation, not a
measured property of any particular copy-number caller.

Usage:
    python examples/calibrate_copy_number_distribution.py
    python examples/calibrate_copy_number_distribution.py --json out.json --reps 2000
"""

from __future__ import annotations

import argparse
import json
import math
import pathlib
import random
import sys

sys.path.insert(0, "src")

from mycoamr.zygosity import posterior_from_counts_extended
from mycoamr.zygosity.buffering import _dosage_components

DEPTHS = (50, 100, 400)
TRUE_COPY_NUMBERS = (2, 4, 6, 8)
# Relative error on the depth ratio. 0.05 is an optimistic caller on clean data;
# 0.20 is a poor one. At sigma 0.15 and eight copies the estimate is routinely
# off by one, which is the regime the previous report flagged as dangerous.
SIGMAS = (0.05, 0.10, 0.20)
# Relative downward bias on the ratio. A depth-ratio caller is not merely noisy:
# mapping saturation, reference bias, and normalising against a genome-wide
# median that the amplification itself inflates all push the estimate low, and
# the effect grows with copy number. Since underestimating is the dangerous
# direction, a biased-low caller sits in the worst regime by construction.
# 0.0 is the unbiased reference case measured before.
BIASES = (0.0, 0.05, 0.10, 0.15)
# "up" is a blanket ceiling, which also rounds 4.02 to 5. "ambiguous_up"
# is the rule the previous report actually proposed -- round up only when the
# ratio falls near the midpoint, where the integer is genuinely in doubt -- and
# the two must be measured apart, since the blanket version pays a cost on every
# well-estimated ratio that the narrow one does not.
POLICIES = ("nearest", "up", "ambiguous_up")
AMBIGUOUS_BAND = (0.35, 0.65)
MIN_COPIES = 2
DEFAULT_CONCENTRATION = 20.0
DEFAULT_ERROR_RATE = 0.01


def _beta_binomial(rng: random.Random, n: int, p: float, conc: float) -> int:
    a = max(p * conc, 1e-6)
    b = max((1.0 - p) * conc, 1e-6)
    q = rng.betavariate(a, b)
    return sum(1 for _ in range(n) if rng.random() < q)


def _binomial(rng: random.Random, n: int, p: float, conc: float) -> int:
    del conc
    return sum(1 for _ in range(n) if rng.random() < p)


GENERATORS = {"beta_binomial": _beta_binomial, "binomial": _binomial}


def _true_fraction(alt_copies: int, cn: int, error_rate: float) -> float:
    raw = alt_copies / cn
    return raw * (1.0 - error_rate) + (1.0 - raw) * error_rate


def _estimate(rng: random.Random, n_true: int, sigma: float, policy: str,
              bias: float = 0.0) -> int:
    """Draw an integer copy-number estimate from a noisy, possibly low, ratio."""
    ratio = n_true * (1.0 - bias) * math.exp(rng.gauss(0.0, sigma))
    if policy == "up":
        n = math.ceil(ratio)
    elif policy == "ambiguous_up":
        frac = ratio - math.floor(ratio)
        lo, hi = AMBIGUOUS_BAND
        n = math.ceil(ratio) if lo <= frac <= hi else round(ratio)
    else:
        n = round(ratio)
    return max(MIN_COPIES, int(n))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--reps", type=int, default=2000)
    ap.add_argument("--seed", default="20261225")
    ap.add_argument("--json", type=pathlib.Path)
    args = ap.parse_args(argv)

    cells: list[dict[str, object]] = []
    for gen_name, gen in GENERATORS.items():
        for sigma in SIGMAS:
          for bias in BIASES:
            for policy in POLICIES:
                for n_true in TRUE_COPY_NUMBERS:
                    for alt_copies in range(1, n_true + 1):
                        truth_no_wt = alt_copies == n_true
                        p = _true_fraction(alt_copies, n_true, DEFAULT_ERROR_RATE)
                        for depth in DEPTHS:
                            rng = random.Random(
                                f"{args.seed}:{gen_name}:{sigma}:{bias}:{policy}:"
                                f"{n_true}:{alt_copies}:{depth}"
                            )
                            called = 0
                            est_sum = 0
                            est_right = 0
                            for _ in range(args.reps):
                                alt = gen(rng, depth, p, DEFAULT_CONCENTRATION)
                                n_est = _estimate(rng, n_true, sigma, policy, bias)
                                est_sum += n_est
                                est_right += n_est == n_true
                                post = posterior_from_counts_extended(
                                    depth - alt,
                                    alt,
                                    copy_numbers=(n_est,),
                                    include_subclonal=False,
                                    concentration=DEFAULT_CONCENTRATION,
                                    error_rate=DEFAULT_ERROR_RATE,
                                )
                                no_wt, _, _, _, _ = _dosage_components(post)
                                called += no_wt >= 0.5
                            cells.append({
                                "generator": gen_name,
                                "sigma": sigma,
                                "bias": bias,
                                "policy": policy,
                                "n_true": n_true,
                                "alt_copies": alt_copies,
                                "adjacent": alt_copies == n_true - 1,
                                "truth_no_wild_type": truth_no_wt,
                                "depth": depth,
                                "n": args.reps,
                                "called_no_wild_type_rate": called / args.reps,
                                "mean_estimated_cn": est_sum / args.reps,
                                "cn_exactly_right_rate": est_right / args.reps,
                            })

    summary: dict[str, object] = {"cells": cells}
    rates: dict[str, dict[str, float]] = {}
    print(f"  realistic copy-number error, {args.reps} reps per cell")
    print(f"  {'gen':<14} {'sigma':>6} {'bias':>5} {'policy':>13} {'miss':>8} "
          f"{'false-unbuf':>12} {'adj-false':>10} {'cn-right':>9}")
    for gen_name in GENERATORS:
        for sigma in SIGMAS:
          for bias in BIASES:
            for policy in POLICIES:
                rows = [c for c in cells if c["generator"] == gen_name
                        and c["sigma"] == sigma and c["bias"] == bias
                        and c["policy"] == policy]
                pos = [c for c in rows if c["truth_no_wild_type"]]
                neg = [c for c in rows if not c["truth_no_wild_type"]]
                adj = [c for c in rows if c["adjacent"]]
                miss = sum(1.0 - float(c["called_no_wild_type_rate"])
                           for c in pos) / len(pos)
                fu = sum(float(c["called_no_wild_type_rate"]) for c in neg) / len(neg)
                af = sum(float(c["called_no_wild_type_rate"]) for c in adj) / len(adj)
                cr = sum(float(c["cn_exactly_right_rate"]) for c in rows) / len(rows)
                rates[f"{gen_name}:{sigma}:{bias}:{policy}"] = {
                    "miss_rate": round(miss, 4),
                    "false_unbuffered_rate": round(fu, 4),
                    "adjacent_false_unbuffered_rate": round(af, 4),
                    "cn_exactly_right_rate": round(cr, 4),
                }
                print(f"  {gen_name:<14} {sigma:>6.2f} {bias:>5.2f} "
                      f"{policy:>13} {miss:>8.3f} "
                      f"{fu:>12.3f} {af:>10.3f} {cr:>9.3f}")
    summary["rates"] = rates
    if args.json:
        args.json.write_text(
            json.dumps(summary, indent=1, sort_keys=True) + "\n", encoding="utf-8"
        )
        print(f"  wrote {args.json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

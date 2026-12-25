#!/usr/bin/env python3
"""What a wrong copy-number estimate does to P(no wild-type copy).

`calibrate_supplied_copy_number.py` measures the dosage path when the copy
number handed to it is exactly right. Real copy number is never exactly right:
it is an estimate from relative depth, reported as a ratio, and a locus called
at 4.0x may be three copies or five. That sensitivity bounded every claim in
`supplied_copy_number_calibration.md` and was left unmeasured there. This
measures it.

Reads are generated from a true copy number and a true number of mutant copies;
the posterior is then handed a *different* copy number and asked the binary the
library reports. Truth for that binary comes from the genome that produced the
reads -- no wild-type copy means every one of the true copies is mutant -- so a
misspecified posterior can be wrong in two distinguishable ways:

  - it can miss a genuinely all-mutant locus (a cautious error: the variant is
    reported as buffered when it is not), or
  - it can assert that no wild-type copy remains when one does (the dangerous
    error: resistance manufactured out of a bad ratio).

The two are reported separately, because `supplied_copy_number_calibration.md`
found the correctly-specified path errs almost entirely in the cautious
direction, and whether misspecification preserves that is the question.

Truth is simulated. This bounds what the posterior does when its own
assumptions hold and the copy number alone is wrong; it does not model a
copy-number caller's actual error distribution, which is unmeasured here.

Usage:
    python examples/calibrate_copy_number_error.py
    python examples/calibrate_copy_number_error.py --json out.json --reps 2000
"""

from __future__ import annotations

import argparse
import json
import pathlib
import random
import sys

sys.path.insert(0, "src")

from mycoamr.zygosity import posterior_from_counts_extended
from mycoamr.zygosity.buffering import _dosage_components

DEPTHS = (50, 100, 400)
TRUE_COPY_NUMBERS = (2, 4, 6, 8)
# How wrong the estimate is. A ratio-based caller confusing 7x for 8x is the
# common case; -2/+2 bounds a badly wrong one.
OFFSETS = (-2, -1, 0, 1, 2)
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
        for n_true in TRUE_COPY_NUMBERS:
            for offset in OFFSETS:
                n_assumed = n_true + offset
                if n_assumed < 2:
                    continue
                for alt_copies in range(1, n_true + 1):
                    truth_no_wt = alt_copies == n_true
                    p = _true_fraction(alt_copies, n_true, DEFAULT_ERROR_RATE)
                    for depth in DEPTHS:
                        rng = random.Random(
                            f"{args.seed}:{gen_name}:{n_true}:{offset}:"
                            f"{alt_copies}:{depth}"
                        )
                        called = 0
                        mass = 0.0
                        for _ in range(args.reps):
                            alt = gen(rng, depth, p, DEFAULT_CONCENTRATION)
                            post = posterior_from_counts_extended(
                                depth - alt,
                                alt,
                                copy_numbers=(n_assumed,),
                                include_subclonal=False,
                                concentration=DEFAULT_CONCENTRATION,
                                error_rate=DEFAULT_ERROR_RATE,
                            )
                            no_wt, _, _, _, _ = _dosage_components(post)
                            called += no_wt >= 0.5
                            mass += no_wt
                        cells.append({
                            "generator": gen_name,
                            "n_true": n_true,
                            "n_assumed": n_assumed,
                            "offset": offset,
                            "alt_copies": alt_copies,
                            "truth_no_wild_type": truth_no_wt,
                            "depth": depth,
                            "n": args.reps,
                            "called_no_wild_type_rate": called / args.reps,
                            "mean_no_wild_type_mass": mass / args.reps,
                        })

    # Split by which error is possible in the cell: where truth is all-mutant a
    # wrong call is a miss, where truth retains a copy it is a false assertion.
    print(f"  copy-number misspecification, {args.reps} reps per cell")
    print(f"  {'gen':<14} {'off':>4} {'miss-rate':>10} {'false-unbuffered':>18}")
    summary: dict[str, object] = {"cells": cells}
    rates: dict[str, dict[str, float]] = {}
    for gen_name in GENERATORS:
        for offset in OFFSETS:
            rows = [c for c in cells
                    if c["generator"] == gen_name and c["offset"] == offset]
            if not rows:
                continue
            pos = [c for c in rows if c["truth_no_wild_type"]]
            neg = [c for c in rows if not c["truth_no_wild_type"]]
            miss = (sum(1.0 - float(c["called_no_wild_type_rate"]) for c in pos)
                    / len(pos)) if pos else float("nan")
            false_unbuf = (sum(float(c["called_no_wild_type_rate"]) for c in neg)
                           / len(neg)) if neg else float("nan")
            rates[f"{gen_name}:{offset:+d}"] = {
                "miss_rate": round(miss, 4),
                "false_unbuffered_rate": round(false_unbuf, 4),
            }
            print(f"  {gen_name:<14} {offset:>+4} {miss:>10.3f} {false_unbuf:>18.3f}")
    summary["rates_by_offset"] = rates
    if args.json:
        args.json.write_text(
            json.dumps(summary, indent=1, sort_keys=True) + "\n", encoding="utf-8"
        )
        print(f"  wrote {args.json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Dosage accuracy when copy number is supplied rather than inferred.

`examples/calibrate_extended_dosage.py` measures the posterior when it must
choose among copy numbers: it is handed ``copy_numbers=(2, 3, 4)`` and asked
which dosage state produced the reads. Under that question the label is not
identifiable above two copies -- 0.505 state accuracy at three copies and 0.434
at four, 0.309 and 0.009 restricted to states pinning a single copy number --
because labels are reduced fractions shared across copy numbers and the prior
over the sharing states overturns the likelihood.

The conclusion drawn there was that copy number belongs to depth-based
inference and should be supplied. **This script measures that case**, which the
original did not: the posterior is given one copy number and has only to place
the dosage within it, so 1/4 and 1/3 are no longer competing hypotheses. It is
the regime a caller is in when a copy-number ratio has already been estimated
from coverage, which is how published surveillance data reports amplified loci.

Truth is simulated, so this bounds what the posterior can do when its own
assumptions hold. It says nothing about real isolates, whose true copy number
is unobserved and is itself an estimate.

Usage:
    python examples/calibrate_supplied_copy_number.py
    python examples/calibrate_supplied_copy_number.py --json out.json --reps 2000
"""

from __future__ import annotations

import argparse
import json
import pathlib
import random
import sys

sys.path.insert(0, "src")

from mycoamr.benchmark.calibration import expected_calibration_error
from mycoamr.zygosity import posterior_from_counts_extended
from mycoamr.zygosity.buffering import _dosage_components

# Depths run higher than the inferred-case script: an amplified locus carries
# proportionally more reads, and the isolate that motivated this work sat at
# depth 818. A method that only works at depth 100 would not be worth the wiring.
DEPTHS = (10, 20, 50, 100, 200, 400)
COPY_NUMBERS = (2, 3, 4, 6, 8)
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


def _label_for(post: object, alt_copies: int, cn: int) -> str | None:
    """The state label that represents exactly ``alt_copies`` of ``cn``."""
    for state in post.states:  # type: ignore[attr-defined]
        if state.kind != "dosage":
            continue
        if any(total == cn and alt == alt_copies for total, alt in state.representations):
            return str(state.label)
    return None


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reps", type=int, default=2000)
    ap.add_argument("--seed", default="20261225")
    ap.add_argument("--json", type=pathlib.Path)
    args = ap.parse_args(argv)

    cells: list[dict[str, object]] = []
    for gen_name, gen in GENERATORS.items():
        for cn in COPY_NUMBERS:
            for alt_copies in range(1, cn + 1):
                for depth in DEPTHS:
                    rng = random.Random(
                        f"{args.seed}:{gen_name}:{cn}:{alt_copies}:{depth}"
                    )
                    p = _true_fraction(alt_copies, cn, DEFAULT_ERROR_RATE)
                    correct = 0
                    binary_correct = 0
                    true_probs: list[float] = []
                    want: str | None = None
                    for _ in range(args.reps):
                        alt = gen(rng, depth, p, DEFAULT_CONCENTRATION)
                        post = posterior_from_counts_extended(
                            depth - alt,
                            alt,
                            copy_numbers=(cn,),          # <- supplied, not inferred
                            include_subclonal=False,
                            concentration=DEFAULT_CONCENTRATION,
                            error_rate=DEFAULT_ERROR_RATE,
                        )
                        if want is None:
                            want = _label_for(post, alt_copies, cn)
                            if want is None:
                                break
                        if post.most_likely_label == want:
                            correct += 1
                        true_probs.append(post.probability(want))
                        # The quantity the paper reports is not the dosage
                        # label but a binary: is any wild-type copy left? That
                        # asks only whether the all-mutant state holds, so it
                        # survives a posterior that cannot pick between 5/8
                        # and 6/8, and it is measured separately here.
                        no_wt, _, _, _, _ = _dosage_components(post)
                        if (no_wt >= 0.5) == (alt_copies == cn):
                            binary_correct += 1
                    if want is None:
                        continue
                    cells.append({
                        "generator": gen_name,
                        "copy_number": cn,
                        "alt_copies": alt_copies,
                        "label": want,
                        "depth": depth,
                        "n": args.reps,
                        "accuracy": correct / args.reps,
                        "binary_accuracy": binary_correct / args.reps,
                        "mean_p_true": sum(true_probs) / len(true_probs),
                    })

    # Reliability, binned exactly as the inferred-case script does it, so the
    # two ECE figures are comparable rather than merely both called ECE.
    summary: dict[str, object] = {"cells": cells}
    ece: dict[str, float] = {}
    for gen_name in GENERATORS:
        table = [
            {
                "mean_confidence": float(c["mean_p_true"]),
                "accuracy": float(c["accuracy"]),
                "n": int(c["n"]),
            }
            for c in cells
            if c["generator"] == gen_name
        ]
        ece[gen_name] = round(expected_calibration_error(table), 4)
    summary["ece_by_generator"] = ece

    print(f"  supplied copy number, {args.reps} reps per cell")
    print(f"  ECE by generator: {ece}")
    print(f"  {'gen':<14} {'CN':>3} {'depth':>6} {'label-acc':>9} {'any-WT-left':>11}")
    for gen_name in GENERATORS:
        for cn in COPY_NUMBERS:
            for depth in DEPTHS:
                rows = [c for c in cells if c["generator"] == gen_name
                        and c["copy_number"] == cn and c["depth"] == depth]
                if not rows:
                    continue
                acc = sum(float(r["accuracy"]) for r in rows) / len(rows)
                binacc = sum(float(r["binary_accuracy"]) for r in rows) / len(rows)
                print(f"  {gen_name:<14} {cn:>3} {depth:>6} {acc:>9.3f} {binacc:>11.3f}")
    if args.json:
        args.json.write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n",
                             encoding="utf-8")
        print(f"  wrote {args.json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""Is the extended dosage posterior calibrated above diploid?

Table 1 claims extended dosage states as a capability, and
``posterior_from_counts_extended`` ships with ``copy_numbers=(2, 3)`` plus
subclonal states. Nothing calibrated them: every calibration artifact in
``data/validation`` fixes ploidy at two
(`zygosity_posterior_calibration.*`, `buffering_calibration.*`). This
matters beyond tidiness -- Jay et al. (2026) report 8 triploid, 11
tetraploid and 7 hexaploid C. albicans isolates in 1,153, all called at
ploidy two, so the non-diploid regime is the one an extended model exists
for.

This is a synthetic calibration, not a biological claim: truth is known
because it is simulated. Two generators, as in
``calibrate_zygosity_posterior.py`` -- beta-binomial (well specified, the
model's own assumption) and binomial (misspecified, no overdispersion) --
so a good score under the first and a worse one under the second is
informative rather than circular.

Usage:
    python examples/calibrate_extended_dosage.py
    python examples/calibrate_extended_dosage.py --json out.json --reps 2000
"""

from __future__ import annotations

import argparse
import json
import math
import pathlib
import random
import sys

sys.path.insert(0, "src")

from mycoamr.benchmark.calibration import expected_calibration_error
from mycoamr.zygosity import posterior_from_counts_extended

DEPTHS = (10, 20, 50, 100)
COPY_NUMBERS = (2, 3, 4)
DEFAULT_CONCENTRATION = 20.0
DEFAULT_ERROR_RATE = 0.01


def _beta_binomial(rng: random.Random, n: int, p: float, conc: float) -> int:
    """Draw alt depth with the model's own overdispersion."""
    a = max(p * conc, 1e-6)
    b = max((1.0 - p) * conc, 1e-6)
    q = rng.betavariate(a, b)
    return sum(1 for _ in range(n) if rng.random() < q)


def _binomial(rng: random.Random, n: int, p: float, _conc: float) -> int:
    return sum(1 for _ in range(n) if rng.random() < p)


GENERATORS = {"beta_binomial": _beta_binomial, "binomial": _binomial}


def _true_fraction(alt_copies: int, cn: int, error_rate: float) -> float:
    """Expected alt fraction for k of n copies, with symmetric error."""
    f = alt_copies / cn
    return f * (1 - error_rate) + (1 - f) * error_rate


def _true_label(post: object, alt_copies: int, cn: int) -> str | None:
    """The state whose representations contain this (copies, alt) pair.

    States are labelled by reduced fraction, and several copy numbers share
    one label: 1/2 represents both (2,1) and (4,2), and hom_ref/hom_alt
    represent every copy number. Scoring against a literal f"{k}/{n}" would
    therefore mark a correct 2-of-4 call wrong for having said 1/2.
    """
    for state in post.states:  # type: ignore[attr-defined]
        if (cn, alt_copies) in tuple(state.representations):
            return str(state.label)
    return None


def _is_identifiable(post: object, label: str) -> bool:
    """Whether this label pins a single copy number."""
    for state in post.states:  # type: ignore[attr-defined]
        if str(state.label) == label:
            return len({cn for cn, _ in tuple(state.representations)}) == 1
    return False


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reps", type=int, default=2000, help="reps per cell")
    ap.add_argument("--seed", type=int, default=20261223)
    ap.add_argument("--json", type=pathlib.Path)
    args = ap.parse_args(argv)

    report: dict[str, object] = {
        "analysis": "extended dosage posterior calibration over ploidy",
        "post_hoc": True,
        "synthetic": True,
        "seed": args.seed,
        "reps_per_cell": args.reps,
        "copy_numbers": list(COPY_NUMBERS),
        "depths": list(DEPTHS),
        "defaults": {
            "concentration": DEFAULT_CONCENTRATION,
            "error_rate": DEFAULT_ERROR_RATE,
        },
        "note": (
            "truth is simulated, so accuracy here bounds what the posterior "
            "can do when its own assumptions hold; it says nothing about real "
            "isolates, whose true copy number is unobserved"
        ),
    }

    cells: list[dict[str, object]] = []
    for gen_name, gen in GENERATORS.items():
        for cn in COPY_NUMBERS:
            # Dosage states that exist at this copy number, excluding the
            # reference-only state: 1..cn alt copies.
            for alt_copies in range(1, cn + 1):
                for depth in DEPTHS:
                    rng = random.Random(
                        f"{args.seed}:{gen_name}:{cn}:{alt_copies}:{depth}"
                    )
                    p = _true_fraction(alt_copies, cn, DEFAULT_ERROR_RATE)
                    correct = 0
                    true_probs: list[float] = []
                    identifiable: bool | None = None
                    want: str | None = None
                    for _ in range(args.reps):
                        alt = gen(rng, depth, p, DEFAULT_CONCENTRATION)
                        post = posterior_from_counts_extended(
                            depth - alt,
                            alt,
                            copy_numbers=COPY_NUMBERS,
                            concentration=DEFAULT_CONCENTRATION,
                            error_rate=DEFAULT_ERROR_RATE,
                        )
                        if want is None:
                            want = _true_label(post, alt_copies, cn)
                            identifiable = (
                                _is_identifiable(post, want) if want else False
                            )
                        if want is None:  # state not representable; recorded
                            break
                        if post.most_likely_label == want:
                            correct += 1
                        true_probs.append(float(post.prob(want) or 0.0))
                    if want is None or not true_probs:
                        continue
                    acc = correct / len(true_probs)
                    cells.append(
                        {
                            "generator": gen_name,
                            "copy_number": cn,
                            "true_copies": f"{alt_copies} of {cn}",
                            "true_state": want,
                            "copy_number_identifiable": identifiable,
                            "depth": depth,
                            "accuracy": round(acc, 4),
                            "mean_p_true": round(
                                sum(true_probs) / len(true_probs), 4
                            ),
                            "log_loss_true_state": round(
                                -sum(math.log(max(x, 1e-12)) for x in true_probs)
                                / len(true_probs),
                                4,
                            ),
                            "n": len(true_probs),
                        }
                    )

    # Reliability: bin mean_p_true against realised accuracy, per generator.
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

    report["cells"] = cells
    report["ece_by_generator"] = ece
    text = json.dumps(report, indent=1, sort_keys=True)
    if args.json:
        args.json.write_text(text + "\n", encoding="utf-8")

    for gen_name in GENERATORS:
        sub = [c for c in cells if c["generator"] == gen_name]
        print(f"{gen_name}: ECE={ece[gen_name]}")
        for cn in COPY_NUMBERS:
            at_cn = [c for c in sub if c["copy_number"] == cn]
            if not at_cn:
                continue
            acc = sum(float(c["accuracy"]) for c in at_cn) / len(at_cn)
            ident = [c for c in at_cn if c["copy_number_identifiable"]]
            iacc = (
                sum(float(c["accuracy"]) for c in ident) / len(ident)
                if ident
                else float("nan")
            )
            print(
                f"  CN={cn}: mean state accuracy {acc:.3f}; "
                f"copy-number-identifiable states {len(ident)}/{len(at_cn)}, "
                f"accuracy {iacc:.3f}"
            )
    return 0


if __name__ == "__main__":
    sys.exit(main())

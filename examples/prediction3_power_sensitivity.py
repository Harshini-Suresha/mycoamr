"""What could Prediction 3's one-per-patient reduction have detected?

**Post hoc, and not observed power.** Prediction 3 holds on the full serial
cohort -- 19 resistance loci found in LOH against 10.36 expected, ratio 1.84,
p = 0.0007 -- and does not survive reduction to one isolate per patient: the
earliest-isolate reduction gives ratio 0.52 at p = 0.96, and over 200 seeded
random draws only 46.5% reach p < 0.05. That fragility is reported in the
manuscript, but until now without saying what the reduced design could
detect, which is the difference between "the result is an artefact of
clustering" and "eleven isolates cannot see it either way".

Same method as ``examples/cohort_power_sensitivity.py`` and
``examples/p_no_wt_power_sensitivity.py``: simulate under a known
alternative, run the registered test unchanged, count rejections.

The registered test is a clean Bernoulli design, which makes this exact
rather than approximate. Each covered resistance locus is in LOH under the
null with probability equal to the LOH fraction of its chromosome's covered
region, and the statistic is the summed count. The alternative is the same
design with each probability multiplied by a true enrichment ratio and capped
at 1 -- that ratio being exactly the quantity the test reports. So the
per-locus probabilities are taken from the real reductions, not assumed, and
the only thing swept is the true ratio.

The private coverage helpers are imported deliberately: they are the filter
the registered Prediction 3 applies, and probabilities computed any other way
would describe a different test.
"""

from __future__ import annotations

import argparse
import json
import random
from pathlib import Path
from typing import Any

import numpy as np

ALPHA = 0.05
TARGET_POWER = 0.80
SIMULATION_SEED = 20261220
GRID = [1.0, 1.25, 1.5, 1.84, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0]


def locus_probabilities(analyses: dict[str, Any], runs: list[str]) -> list[float]:
    """The registered test's per-locus null probabilities, for one design."""
    from mycoamr.cohort.enrichment import (
        _covered,
        _intervals,
        _loh_fraction,
        resistance_loci,
    )

    probabilities: list[float] = []
    for run in sorted(runs):
        analysis = analyses.get(run)
        if analysis is None:
            continue
        if not analysis.metrics.loh_usable or not analysis.loh_map.assessed:
            continue
        tracts = analysis.loh_map.tracts()
        for chrom, pos in resistance_loci(analysis.calls):
            intervals = _intervals(
                analysis.covered_regions, chrom, analysis.contig_lengths
            )
            if not intervals or not _covered(intervals, pos):
                continue
            probabilities.append(_loh_fraction(tracts, chrom, intervals))
    return probabilities


def power_at(
    ratio: float,
    probabilities: np.ndarray,
    *,
    simulations: int,
    permutations: int,
    rng: np.random.Generator,
) -> float:
    """Rejection rate of the registered one-sided test at a true ratio."""
    if probabilities.size == 0:
        return float("nan")
    truth = np.minimum(1.0, probabilities * ratio)
    rejections = 0
    for _ in range(simulations):
        observed = int(np.sum(rng.random(probabilities.size) < truth))
        # The registered null: each locus Bernoulli at its own probability.
        draws = rng.random((probabilities.size, permutations))
        null_totals = (draws < probabilities[:, None]).sum(axis=0)
        hits = int(np.sum(null_totals >= observed))
        p_value = (1 + hits) / (1 + permutations)
        rejections += int(p_value <= ALPHA)
    return rejections / simulations


def interpolate_mde(curve: list[dict[str, float]]) -> float | None:
    from itertools import pairwise

    for lower, upper in pairwise(curve):
        if lower["power"] < TARGET_POWER <= upper["power"]:
            span = upper["power"] - lower["power"]
            frac = 0.0 if span == 0 else (TARGET_POWER - lower["power"]) / span
            return lower["ratio"] + frac * (upper["ratio"] - lower["ratio"])
    return None


def main(argv: list[str] | None = None) -> int:
    from mycoamr.annotate import ResistanceIndex
    from mycoamr.cohort.manifest import load_manifest
    from mycoamr.cohort.report import SPECIES, collect
    from mycoamr.databases import fungamr

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--results", type=Path, action="append", required=True)
    parser.add_argument("--depths", type=Path, action="append", default=None)
    parser.add_argument("--simulations", type=int, default=400)
    parser.add_argument("--permutations", type=int, default=2000)
    parser.add_argument("--json", type=Path, default=None)
    args = parser.parse_args(argv)

    records, _ = fungamr.load()
    index = ResistanceIndex(records, SPECIES)
    isolates = load_manifest(args.manifest)
    depths: dict[str, float] = {}
    if args.depths:
        from mycoamr.cohort.report import read_depths

        depths = read_depths(args.depths)
    analyses, _missing = collect(args.results, isolates, index, depths)

    by_patient: dict[str, list[Any]] = {}
    for isolate in isolates:
        by_patient.setdefault(isolate.patient, []).append(isolate)

    def order(isolate: Any) -> tuple[int, str]:
        label = getattr(isolate, "isolate", "")
        try:
            return (int(str(label)), str(getattr(isolate, "run", "")))
        except ValueError:
            return (10**6, str(getattr(isolate, "run", "")))

    designs: dict[str, list[str]] = {
        "full_cohort": [i.run for i in isolates],
        "baseline_one_per_patient": [
            sorted(group, key=order)[0].run for group in by_patient.values()
        ],
    }
    # A median random draw, so the reported sensitivity is not specific to the
    # earliest-isolate rule, which is one arbitrary reduction among many.
    rng_pick = random.Random(20261211)
    designs["a_random_one_per_patient_draw"] = [
        rng_pick.choice(group).run for group in by_patient.values()
    ]

    rng = np.random.default_rng(SIMULATION_SEED)
    report: dict[str, Any] = {
        "post_hoc": True,
        "not_observed_power": (
            "the observed ratio is not used to set the alternative; observed "
            "power restates the p-value"
        ),
        "alpha": ALPHA,
        "target_power": TARGET_POWER,
        "simulations_per_point": args.simulations,
        "permutations_per_simulation": args.permutations,
        "full_cohort_observed_ratio_for_reference": 1.8406037180195105,
        "designs": {},
    }

    for name, runs in designs.items():
        probabilities = np.array(locus_probabilities(analyses, runs))
        curve = []
        for ratio in GRID:
            power = power_at(
                ratio, probabilities, simulations=args.simulations,
                permutations=args.permutations, rng=rng,
            )
            curve.append({"ratio": ratio, "power": power})
        mde = interpolate_mde(curve)
        report["designs"][name] = {
            "isolates": len(runs),
            "loci": int(probabilities.size),
            "mean_null_probability": float(probabilities.mean())
            if probabilities.size else None,
            "expected_under_null": float(probabilities.sum())
            if probabilities.size else None,
            "power_curve": curve,
            "mde_ratio_at_80_percent": mde,
        }
        print(
            f"   {name}: {len(runs)} isolates, {probabilities.size} loci, "
            f"MDE ratio = {mde if mde is None else round(mde, 3)}",
            flush=True,
        )
        for point in curve:
            print(f"      ratio {point['ratio']:5.2f}  power {point['power']:.3f}")

    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

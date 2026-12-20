"""Prediction 3 under one isolate per patient.

Prediction 3 reports resistance loci falling inside LOH tracts 1.84-fold
above expectation (19 observed against 10.36 expected, isolate-cluster 95%
CI 1.06 to 2.85). The interval only just excludes 1, and the observations
are not evenly spread: one patient supplies 5 of the 19 across 16 serial
isolates of itself, and 4 of the 11 contributing patients supply none. The
isolate-cluster bootstrap is the registered correction for exactly this,
but it corrects the interval rather than the point estimate, and a reviewer
is entitled to ask what survives when each patient can contribute once.

Two reductions, both fixed before running and neither chosen by its result.

``baseline``
    The lowest-numbered isolate of each patient. Deterministic, blind to
    the outcome, and the closest thing a serial cohort has to a
    cross-sectional sample. It is also the least favourable reduction for
    the hypothesis: if LOH accumulates under treatment, the baseline
    isolate is where there is least of it to find.
``draws``
    Seeded draws taking one isolate per patient uniformly at random, which
    answers the question the baseline cannot -- whether the result depends
    on which isolate is kept. Reported as the distribution of the
    observed-to-expected ratio across draws, not as a single number.

Neither reduction can raise the rating of this finding, and that is not
what they are for. They establish whether it survives.
"""

from __future__ import annotations

import argparse
import json
import random
import statistics
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    from mycoamr.annotate import ResistanceIndex
    from mycoamr.cohort.enrichment import PERMUTATIONS, SEED, enrichment
    from mycoamr.cohort.manifest import load_manifest
    from mycoamr.cohort.report import SPECIES, collect
    from mycoamr.databases import fungamr

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--results", type=Path, action="append", required=True)
    parser.add_argument("--depths", type=Path, action="append", default=None)
    parser.add_argument("--draws", type=int, default=200)
    parser.add_argument(
        "--draw-permutations", type=int, default=2000,
        help="Permutations per draw. Lower than the registered 10,000 "
             "because the draw distribution is about spread across draws, "
             "not about the tail of any single one.",
    )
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

    def run(subset: list[str], permutations: int) -> dict[str, object]:
        keep = {r: a for r, a in analyses.items() if r in subset}
        chosen = [i for i in isolates if i.run in subset]
        return enrichment(keep, chosen, permutations=permutations, seed=SEED)

    all_runs = [i.run for i in isolates]
    full = run(all_runs, PERMUTATIONS)

    by_patient: dict[str, list] = {}
    for isolate in isolates:
        by_patient.setdefault(isolate.patient, []).append(isolate)

    def order(isolate: object) -> tuple[int, str]:
        label = getattr(isolate, "isolate", "")
        try:
            return (int(str(label)), str(getattr(isolate, "run", "")))
        except ValueError:
            return (10**6, str(getattr(isolate, "run", "")))

    baseline_runs = [
        sorted(group, key=order)[0].run for group in by_patient.values()
    ]
    baseline = run(baseline_runs, PERMUTATIONS)

    ratios: list[float] = []
    observed: list[int] = []
    pvals: list[float] = []
    for d in range(args.draws):
        rng = random.Random(SEED + d)
        picked = [rng.choice(group).run for group in by_patient.values()]
        res = run(picked, args.draw_permutations)
        if res.get("available") and res.get("expected"):
            ratios.append(float(res["ratio"]))
            observed.append(int(res["observed"]))
            pvals.append(float(res["p"]) if res.get("p") is not None else 1.0)

    out = {
        "full_cohort": {k: full.get(k) for k in
                        ("observed", "expected", "ratio", "p", "loci", "isolates_with_loci")},
        "baseline_one_per_patient": {
            "n_isolates": len(baseline_runs),
            **{k: baseline.get(k) for k in
               ("observed", "expected", "ratio", "p", "loci", "isolates_with_loci")},
        },
        "random_one_per_patient": {
            "draws": len(ratios),
            "permutations_per_draw": args.draw_permutations,
            "ratio_median": statistics.median(ratios) if ratios else None,
            "ratio_min": min(ratios) if ratios else None,
            "ratio_max": max(ratios) if ratios else None,
            "fraction_above_1": (
                sum(1 for r in ratios if r > 1.0) / len(ratios)
                if ratios else None
            ),
            "observed_median": statistics.median(observed) if observed else None,
            "fraction_p_below_0_05": (
                sum(1 for v in pvals if v < 0.05) / len(pvals)
                if pvals else None
            ),
            "p_median": statistics.median(pvals) if pvals else None,
        },
    }
    text = json.dumps(out, indent=2, sort_keys=True)
    if args.json:
        args.json.write_text(text + "\n")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

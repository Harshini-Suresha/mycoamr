"""v1.45: does the LOH HMM recover tracts whose position it was not given?

Simulates genomes carrying one injected loss-of-heterozygosity tract each and
asks whether ``scan_hmm`` finds it. The design, the seed and the three
thresholds are fixed in ANALYSIS_PLAN.md under v1.45, registered before this
file existed.

What this establishes is bounded, and the bound is the point: the tracts come
from a generative process we control, so a pass shows the inference is sound,
not that the model recovers real biological LOH. That would need a cohort with
orthogonally established boundaries, which this work does not have.
"""

from __future__ import annotations

import argparse
import json
import random
from pathlib import Path

from mycoamr.variants import AFSource, Variant
from mycoamr.zygosity import DEFAULT_MEAN_TRACT, MEASURED_MEAN_TRACT, scan_hmm

REPO = Path(__file__).resolve().parents[1]

SPECIES = "Candida albicans"
CONTIGS = {"chr1": 2_000_000, "chr2": 2_000_000, "chr3": 2_000_000}
WINDOW = 10_000
HET_PER_WINDOW = 50
HET_PER_WINDOW_IN_LOH = 1       # the model's own residual rate, 0.02
N_GENOMES = 200
SEED = 20261230
MIN_TRACT = 500_000             # scan_hmm needs 50 windows at 10 kb
MAX_TRACT = 1_500_000

MIN_USABLE = 180
RECALL_FLOOR = 0.80
BOUNDARY_CEILING = 20_000
FALSE_CALL_CEILING = 0.10
RECIPROCAL_OVERLAP = 0.50


def _variant(chrom: str, pos: int) -> Variant:
    return Variant(
        chrom=chrom, pos=pos, ref="A", alt="T", genotype="0/1",
        allele_fraction=0.5, af_source=AFSource.FORMAT_AD, filter_="PASS",
    )


def simulate(rng: random.Random) -> tuple[list[Variant], str, int, int]:
    """One genome with exactly one injected tract. Returns the truth with it."""
    chrom = rng.choice(sorted(CONTIGS))
    length = CONTIGS[chrom]
    # Deliberately NOT snapped to window edges. The registration says start
    # and length are uniform, and snapping them to multiples of WINDOW would
    # place every boundary exactly where the scan can see it, which gave a
    # boundary error of 0 bp on all 400 boundaries -- a property of the
    # fixture, not of the model.
    tract = rng.randint(MIN_TRACT, MAX_TRACT)
    start = rng.randint(0, length - tract)
    end = start + tract

    variants: list[Variant] = []
    for c, clen in sorted(CONTIGS.items()):
        for w in range(0, clen, WINDOW):
            for i in range(HET_PER_WINDOW):
                pos = w + 1 + i * (WINDOW // (HET_PER_WINDOW + 1))
                # Whether a site is suppressed depends on the site's own
                # position against the true boundary, not on its window, so a
                # boundary falling mid-window leaves that window partly het.
                suppressed = (
                    c == chrom
                    and start <= pos < end
                    and i >= HET_PER_WINDOW_IN_LOH
                )
                if suppressed:
                    continue
                variants.append(_variant(c, pos))
    return variants, chrom, start, end


def _overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def run(mean_tract: int) -> dict:
    rng = random.Random(SEED)
    usable = 0
    recovered = 0
    boundary_errors: list[int] = []
    called = 0
    false_calls = 0

    for _ in range(N_GENOMES):
        variants, chrom, start, end = simulate(rng)
        report = scan_hmm(
            variants, SPECIES, contig_lengths=CONTIGS, window_size=WINDOW,
            mean_tract=mean_tract,
        )
        if not report.usable:
            continue
        usable += 1
        truth_bp = end - start
        best: tuple[int, int] | None = None
        best_ov = 0
        for cand in report.candidates:
            called += 1
            if cand.chrom != chrom:
                false_calls += 1
                continue
            ov = _overlap(start, end, cand.start, cand.end)
            if ov == 0:
                false_calls += 1
                continue
            cand_bp = cand.end - cand.start
            reciprocal = min(ov / truth_bp, ov / max(cand_bp, 1))
            if reciprocal >= RECIPROCAL_OVERLAP and ov > best_ov:
                best, best_ov = (cand.start, cand.end), ov
        if best is not None:
            recovered += 1
            boundary_errors.append(abs(best[0] - start))
            boundary_errors.append(abs(best[1] - end))

    errs = sorted(boundary_errors)
    median = (
        0 if not errs
        else errs[len(errs) // 2] if len(errs) % 2
        else (errs[len(errs) // 2 - 1] + errs[len(errs) // 2]) // 2
    )
    recall = recovered / usable if usable else 0.0
    false_rate = false_calls / called if called else 0.0
    return {
        "mean_tract": mean_tract,
        "genomes": N_GENOMES,
        "usable": usable,
        "recovered": recovered,
        "recall": recall,
        "median_boundary_error_bp": median,
        "boundary_errors_scored": len(errs),
        "candidates_called": called,
        "candidates_not_overlapping_truth": false_calls,
        "false_call_rate": false_rate,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path,
                    default=REPO / "data" / "validation" / "v145_loh_recovery.json")
    args = ap.parse_args()

    scored = run(DEFAULT_MEAN_TRACT)
    descriptive = run(MEASURED_MEAN_TRACT)

    evaluable = scored["usable"] >= MIN_USABLE
    primary = evaluable and scored["recall"] >= RECALL_FLOOR
    secondary = evaluable and scored["median_boundary_error_bp"] <= BOUNDARY_CEILING
    tertiary = evaluable and scored["false_call_rate"] <= FALSE_CALL_CEILING

    result = {
        "endpoint": "v1.45",
        "seed": SEED,
        "criteria": {
            "min_usable": MIN_USABLE,
            "recall_floor": RECALL_FLOOR,
            "boundary_ceiling_bp": BOUNDARY_CEILING,
            "false_call_ceiling": FALSE_CALL_CEILING,
            "reciprocal_overlap": RECIPROCAL_OVERLAP,
        },
        "scored_arm": scored,
        "descriptive_arm_measured_tract": descriptive,
        "evaluable": evaluable,
        "primary_met": primary,
        "secondary_met": secondary,
        "tertiary_met": tertiary,
        "limit": (
            "Tracts are simulated from a generative process we control. This "
            "tests the inference, not the biology; it does not show the model "
            "recovers real LOH events."
        ),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")

    print(f"usable        {scored['usable']}/{N_GENOMES} (floor {MIN_USABLE})")
    print(f"recall        {scored['recall']:.4f} (floor {RECALL_FLOOR})")
    print(f"boundary err  {scored['median_boundary_error_bp']} bp "
          f"(ceiling {BOUNDARY_CEILING})")
    print(f"false calls   {scored['false_call_rate']:.4f} "
          f"(ceiling {FALSE_CALL_CEILING})")
    print(f"evaluable={evaluable} primary={primary} secondary={secondary} "
          f"tertiary={tertiary}")
    print(f"descriptive, 100 kb prior: recall {descriptive['recall']:.4f}, "
          f"boundary {descriptive['median_boundary_error_bp']} bp")
    shown = (args.out.relative_to(REPO)
             if args.out.is_relative_to(REPO) else args.out)
    print(f"wrote {shown}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Does where a resistance locus sits predict whether it loses heterozygosity?

The LOH concentration result says heterozygosity is lost in preferred
places rather than uniformly. On its own that is a statement about genome
architecture, not about resistance, and the manuscript says so. This is the
test that would connect the two.

The claim under test, fixed before the result was seen and stated in the
Discussion: a window's cross-run LOH frequency, measured in the atlas,
should predict how often a resistance locus lying in that window is found
homozygous in a cohort the atlas did not see.

The two sides are disjoint, which is what makes this worth running. The
frozen partition-A atlas is 42 runs; the Ford serial cohort is 42 runs; the
intersection is empty. No window's frequency is informed by the isolate it
is later used to predict.

Primary. Every resistance locus observation in the cohort whose position is
covered contributes one point: the atlas LOH frequency of the window it
falls in, and whether that locus was inside an LOH tract in that isolate.
The statistic is the difference in mean atlas frequency between loci found
in LOH and loci not, with a patient-cluster bootstrap interval, because the
same locus recurs across the serial isolates of one patient and those
observations are not independent.

Secondary, pre-specified. One locus observation per patient, drawn at
random over seeded repeats, which removes the clustering rather than
correcting for it.

A null result is reportable and is the expected outcome if LOH recurrence
is driven by features that do not coincide with the panel: the registered
panel-enrichment control was already unsupported at Holm-adjusted 1.0,
which is evidence that panel genes are not preferentially sited in
recurrent windows. That control asked where the genes are. This asks
whether where they are changes what happens at them.
"""

from __future__ import annotations

import argparse
import json
import random
import statistics
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    # Imported after the path insert above, which is why the import
    # block is left unsorted: isort would hoist this above the line
    # that makes it importable.
    from atlas_negative_controls import read_per_run  # noqa: I001

    from mycoamr.annotate import ResistanceIndex
    # The private helpers are imported on purpose: they are the coverage
    # filter the published Prediction 3 applies, and a locus set that
    # differed from it would make the two results incomparable.
    from mycoamr.cohort.enrichment import (
        _covered,
        _intervals,
        resistance_loci,
    )
    from mycoamr.cohort.manifest import load_manifest
    from mycoamr.cohort.report import SPECIES, collect
    from mycoamr.databases import fungamr

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--results", type=Path, action="append", required=True)
    parser.add_argument("--draws", type=int, default=500)
    parser.add_argument("--bootstrap", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=20261220)
    parser.add_argument("--json", type=Path, default=None)
    args = parser.parse_args(argv)

    per_run, _ = read_per_run(args.atlas)
    atlas_runs = set(per_run)

    loh_count: dict[tuple[str, int, int], int] = {}
    seen: dict[tuple[str, int, int], int] = {}
    for observations in per_run.values():
        for window, is_loh in observations.items():
            key = (str(window[0]), int(window[1]), int(window[2]))
            seen[key] = seen.get(key, 0) + 1
            loh_count[key] = loh_count.get(key, 0) + (1 if is_loh else 0)
    frequency = {k: loh_count[k] / seen[k] for k in seen if seen[k]}

    by_contig: dict[str, list[tuple[int, int, float]]] = {}
    for (contig, start, end), freq in frequency.items():
        by_contig.setdefault(contig, []).append((start, end, freq))
    for values in by_contig.values():
        values.sort()

    def window_frequency(contig: str, pos: int) -> float | None:
        for start, end, freq in by_contig.get(contig, ()):
            if start <= pos < end:
                return freq
        return None

    records, _ = fungamr.load()
    index = ResistanceIndex(records, SPECIES)
    isolates = load_manifest(args.manifest)
    cohort_runs = {i.run for i in isolates}
    analyses, _missing = collect(args.results, isolates, index, {})
    patients = {i.run: i.patient for i in isolates}

    points: list[dict[str, object]] = []
    unmapped = 0
    skipped = 0
    for run, analysis in sorted(analyses.items()):
        if not analysis.metrics.loh_usable or not analysis.loh_map.assessed:
            continue
        for chrom, pos in resistance_loci(analysis.calls):
            intervals = _intervals(
                analysis.covered_regions, chrom, analysis.contig_lengths
            )
            if not intervals or not _covered(intervals, pos):
                skipped += 1
                continue
            freq = window_frequency(str(chrom), int(pos))
            if freq is None:
                unmapped += 1
                continue
            in_loh = bool(analysis.loh_map.contains(chrom, pos))
            points.append({
                "run": run,
                "patient": patients.get(run, ""),
                "contig": str(chrom),
                "pos": int(pos),
                "atlas_loh_frequency": freq,
                "in_loh": bool(in_loh),
            })

    # The atlas and the cohort must be the same assembly. They are not
    # interchangeable across species: the C. albicans atlas is on NC_0320xx
    # contigs and the C. tropicalis panel is on NW_0030200xx, so pairing
    # them would map every locus to nothing while still producing a
    # plausible-looking report of zero observations. Refusing is the only
    # safe behaviour, because the failure is otherwise indistinguishable
    # from a cohort that genuinely has no covered resistance loci.
    cohort_contigs = {
        str(chrom)
        for analysis in analyses.values()
        for chrom, _pos in resistance_loci(analysis.calls)
    }
    shared = cohort_contigs & set(by_contig)
    if cohort_contigs and not shared:
        raise SystemExit(
            "atlas and cohort are different assemblies: no contig is shared. "
            f"atlas has e.g. {sorted(by_contig)[:2]}, "
            f"the cohort has e.g. {sorted(cohort_contigs)[:2]}. "
            "This test needs an LOH atlas built on the same reference as "
            "the cohort; there is no cross-species correspondence between "
            "window coordinates."
        )

    hit = [p["atlas_loh_frequency"] for p in points if p["in_loh"]]
    miss = [p["atlas_loh_frequency"] for p in points if not p["in_loh"]]

    def difference(sample: list[dict[str, object]]) -> float | None:
        a = [p["atlas_loh_frequency"] for p in sample if p["in_loh"]]
        b = [p["atlas_loh_frequency"] for p in sample if not p["in_loh"]]
        if not a or not b:
            return None
        return statistics.fmean(a) - statistics.fmean(b)

    observed_difference = difference(points)

    by_patient: dict[str, list[dict[str, object]]] = {}
    for point in points:
        by_patient.setdefault(str(point["patient"]), []).append(point)

    rng = random.Random(args.seed)
    boots: list[float] = []
    keys = sorted(by_patient)
    for _ in range(args.bootstrap):
        sample: list[dict[str, object]] = []
        for _ in keys:
            sample.extend(by_patient[rng.choice(keys)])
        value = difference(sample)
        if value is not None:
            boots.append(value)
    boots.sort()

    def pct(values: list[float], q: float) -> float | None:
        if not values:
            return None
        idx = min(len(values) - 1, max(0, round(q * (len(values) - 1))))
        return values[idx]

    draw_diffs: list[float] = []
    for d in range(args.draws):
        draw_rng = random.Random(args.seed + 1 + d)
        sample = [draw_rng.choice(v) for v in by_patient.values()]
        value = difference(sample)
        if value is not None:
            draw_diffs.append(value)

    out = {
        "design": {
            "atlas_runs": len(atlas_runs),
            "cohort_runs": len(cohort_runs),
            "overlap": sorted(atlas_runs & cohort_runs),
            "windows_with_frequency": len(frequency),
            "seed": args.seed,
        },
        "testable": {
            "distinct_windows_the_loci_fall_in": len({
                (p["contig"], p["atlas_loh_frequency"]) for p in points
            }),
            "distinct_positions": len({
                (p["contig"], p["pos"]) for p in points
            }),
            "note": (
                "The predictor is the atlas frequency of the window a locus "
                "falls in. If every locus falls in one window the predictor "
                "has no variance and the comparison is empty: a difference of "
                "zero then means the test could not be run, not that the "
                "prediction failed. Read this field before the primary."
            ),
        },
        "observations": {
            "locus_observations": len(points),
            "unmapped_to_a_window": unmapped,
            "skipped_not_covered": skipped,
            "in_loh": len(hit),
            "not_in_loh": len(miss),
            "patients": len(by_patient),
        },
        "primary": {
            "mean_atlas_frequency_in_loh":
                statistics.fmean(hit) if hit else None,
            "mean_atlas_frequency_not_in_loh":
                statistics.fmean(miss) if miss else None,
            "difference": observed_difference,
            "patient_cluster_ci95": [pct(boots, 0.025), pct(boots, 0.975)],
            "bootstrap_resamples": len(boots),
        },
        "one_per_patient": {
            "draws": len(draw_diffs),
            "difference_median":
                statistics.median(draw_diffs) if draw_diffs else None,
            "fraction_above_zero": (
                sum(1 for v in draw_diffs if v > 0) / len(draw_diffs)
                if draw_diffs else None
            ),
        },
    }
    text = json.dumps(out, indent=2, sort_keys=True)
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(text + "\n")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

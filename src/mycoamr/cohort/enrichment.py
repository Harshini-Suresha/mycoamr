"""Within-genome enrichment of LOH at resistance loci.

Prediction 3 of the project is stronger than "LOH increases with MIC": LOH
tracts should contain resistance loci more often than matched loci elsewhere
in the same genome. Without that internal control, a rise in total LOH could
simply mean a less stable genome, not selection on the resistance allele.

The test here is deliberately small and literal. For every isolate whose LOH
was assessed, take the unique resistance-matching variant positions and ask
how many fall inside an LOH tract. The null draws a matched random position
for each locus from the same chromosome's covered bases. On a chromosome the
probability that such a position is in LOH is just the covered LOH fraction,
so the null is a stratified Bernoulli draw, not a genome-wide average.

The result is one one-sided permutation p for the cohort. A ratio above one
means resistance loci sit in LOH more often than their chromosomes' LOH
burden predicts. It does not prove selection: local gene density, GC and
heterozygosity are not matched, and the counting scan is used rather than the
coverage-aware HMM. Those limits are stated with the result, not hidden.
"""

from __future__ import annotations

import random
from dataclasses import dataclass
from typing import Any

from mycoamr.annotate import AnnotatedCall
from mycoamr.cohort.manifest import Isolate
from mycoamr.cohort.metrics import SampleAnalysis, resistance_calls

#: Fixed by the v1.1 extension in ANALYSIS_PLAN.md.
SEED = 20261211
PERMUTATIONS = 10_000


@dataclass(frozen=True)
class LocusRow:
    """One isolate's observed and expected resistance loci in LOH."""

    run: str
    patient: str
    loci: int
    in_loh: int
    expected: float
    skipped: int

    @property
    def ratio(self) -> float | None:
        if self.expected <= 0:
            return None
        return self.in_loh / self.expected


def resistance_loci(
    calls: list[AnnotatedCall],
) -> list[tuple[str, int]]:
    """Unique positions of resistance-direction calls.

    A variant matched by several resistance records is one locus. Sensitivity
    records are not resistance mutations and are excluded by
    :func:`~mycoamr.cohort.metrics.resistance_calls`.
    """
    seen: set[tuple[str, int]] = set()
    out: list[tuple[str, int]] = []
    for call in resistance_calls(calls):
        key = (call.variant.chrom, call.variant.pos)
        if key in seen:
            continue
        seen.add(key)
        out.append(key)
    return sorted(out)


def _intervals(
    regions: dict[str, list[tuple[int, int]]] | None,
    chrom: str,
    contig_lengths: dict[str, int],
) -> list[tuple[int, int]]:
    if regions is None:
        length = contig_lengths.get(chrom, 0)
        return [(0, length)] if length > 0 else []
    return [
        (start, end) for start, end in regions.get(chrom, ()) if end > start
    ]


def _overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def _covered(intervals: list[tuple[int, int]], pos: int) -> bool:
    return any(start <= pos < end for start, end in intervals)


def _loh_fraction(
    tracts: list[tuple[str, int, int]],
    chrom: str,
    intervals: list[tuple[int, int]],
) -> float:
    covered_bp = sum(end - start for start, end in intervals)
    if covered_bp <= 0:
        return 0.0
    loh_bp = sum(
        _overlap(start, end, c_start, c_end)
        for c_chrom, start, end in tracts
        if c_chrom == chrom
        for c_start, c_end in intervals
    )
    return min(1.0, loh_bp / covered_bp)


def _row_dict(row: LocusRow) -> dict[str, Any]:
    return {
        "run": row.run,
        "patient": row.patient,
        "loci": row.loci,
        "in_loh": row.in_loh,
        "expected": row.expected,
        "ratio": row.ratio,
        "skipped": row.skipped,
    }



def _ratio_cluster_ci(
    rows: list[LocusRow],
    *,
    resamples: int = 10000,
    seed: int = 20261218,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Confidence interval for the enrichment ratio, clustered by isolate.

    Loci are not independent: several sit in one isolate and share its LOH
    landscape, so resampling loci would understate the interval. Whole
    isolates are resampled instead, as the patient-cluster bootstrap does
    for the serial endpoints.

    The point estimate here divides by the *analytic* expectation summed
    over the resampled isolates, not by the permutation null mean used for
    the headline ratio, because the null mean is not defined per isolate.
    The two differ in the third decimal; ``ratio_analytic`` is reported so
    the interval can be read against a matching point estimate rather than
    against a slightly different one.
    """
    usable = [r for r in rows if r.expected is not None and r.loci]
    if len(usable) < 3:
        return {
            "ci": None,
            "note": "fewer than 3 assayable isolates; no interval",
        }
    observed = sum(r.in_loh for r in usable)
    expected = sum(float(r.expected or 0.0) for r in usable)
    if expected <= 0:
        return {"ci": None, "note": "zero expectation; no interval"}

    rng = random.Random(seed)
    ratios: list[float] = []
    for _ in range(resamples):
        picked = [usable[rng.randrange(len(usable))] for _ in range(len(usable))]
        exp = sum(float(r.expected or 0.0) for r in picked)
        if exp > 0:
            ratios.append(sum(r.in_loh for r in picked) / exp)
    if not ratios:
        return {"ci": None, "note": "no usable resamples"}
    ratios.sort()
    lo = ratios[int((alpha / 2) * len(ratios))]
    hi = ratios[min(len(ratios) - 1, int((1 - alpha / 2) * len(ratios)))]
    return {
        "ci": [lo, hi],
        "ratio_analytic": observed / expected,
        "resamples": len(ratios),
        "seed": seed,
        "clustered_by": "isolate",
        "note": (
            "isolate-cluster bootstrap; loci within an isolate are not "
            "independent, and a locus-level interval would be too narrow"
        ),
    }


def enrichment(
    analyses: dict[str, SampleAnalysis],
    isolates: list[Isolate],
    permutations: int = PERMUTATIONS,
    seed: int = SEED,
) -> dict[str, Any]:
    """One-sided cohort test of LOH enrichment at resistance loci.

    Only isolates with an assessed LOH map and covered bases enter. Loci on a
    chromosome with no covered bases are counted as skipped: neither the
    observed count nor the null can test them.
    """
    if permutations < 1:
        raise ValueError(f"permutations must be positive, got {permutations}")
    by_run = {isolate.run: isolate for isolate in isolates}
    rows: list[LocusRow] = []
    probabilities: list[list[float]] = []
    observed_total = 0
    expected_total = 0.0

    for run in sorted(analyses):
        analysis = analyses[run]
        if not analysis.metrics.loh_usable or not analysis.loh_map.assessed:
            continue
        isolate = by_run.get(run)
        if isolate is None:
            continue
        tracts = analysis.loh_map.tracts()
        per_locus: list[float] = []
        observed = 0
        skipped = 0
        for chrom, pos in resistance_loci(analysis.calls):
            intervals = _intervals(
                analysis.covered_regions, chrom, analysis.contig_lengths
            )
            if not intervals or not _covered(intervals, pos):
                skipped += 1
                continue
            if analysis.loh_map.contains(chrom, pos):
                observed += 1
            per_locus.append(_loh_fraction(tracts, chrom, intervals))
        rows.append(
            LocusRow(
                run=run,
                patient=isolate.patient,
                loci=len(per_locus),
                in_loh=observed,
                expected=sum(per_locus),
                skipped=skipped,
            )
        )
        probabilities.append(per_locus)
        observed_total += observed
        expected_total += sum(per_locus)

    tested_isolates = sum(1 for row in rows if row.loci > 0)
    tested_loci = sum(row.loci for row in rows)
    skipped_loci = sum(row.skipped for row in rows)
    if tested_loci == 0:
        return {
            "available": False,
            "reason": (
                "no assayable resistance loci in isolates with assessed LOH"
                if rows
                else "no isolate had both assessed LOH and a manifest entry"
            ),
            "seed": seed,
            "permutations": permutations,
            "isolates_with_loci": tested_isolates,
            "loci": 0,
            "observed": 0,
            "expected": 0.0,
            "ratio": None,
            "p": None,
            "skipped": skipped_loci,
            "rows": [_row_dict(row) for row in rows],
            "note": "",
        }

    rng = random.Random(seed)
    null_totals: list[int] = []
    for _ in range(permutations):
        null_totals.append(
            sum(
                1
                for per_locus in probabilities
                for probability in per_locus
                if rng.random() < probability
            )
        )
    hits = sum(1 for total in null_totals if total >= observed_total)
    p_value = (1 + hits) / (1 + permutations)
    mean_null = sum(null_totals) / len(null_totals)
    ratio = observed_total / mean_null if mean_null > 0 else None
    note = (
        "no LOH on the assayed chromosomes; the test has no signal"
        if mean_null == 0
        else ""
    )
    return {
        "available": True,
        "reason": "",
        "seed": seed,
        "permutations": permutations,
        "isolates_with_loci": tested_isolates,
        "loci": tested_loci,
        "observed": observed_total,
        "expected": expected_total,
        "ratio": ratio,
        "ratio_ci": _ratio_cluster_ci(rows),
        "p": p_value,
        "skipped": skipped_loci,
        "rows": [_row_dict(row) for row in rows],
        "note": note,
        "null": (
            "one matched random position per locus, same chromosome, uniform "
            "over covered bases; identical loci per isolate preserved"
        ),
        "limitation": (
            "not matched for local gene density, GC or heterozygosity; "
            "variant-level, counting scan LOH"
        ),
    }


__all__ = ["LocusRow", "enrichment", "resistance_loci"]

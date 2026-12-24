"""Per-isolate metrics for the cohort analysis.

The headline is ``unbuffered``: resistance mutations in this isolate with no
wild-type copy left. It is computed by the same transition code the package
documents as the figure to correlate with MIC, with an empty "before"
sample, so a single isolate is measured on exactly the scale a pair would be.

The coverage rule is enforced here, once. Below the threshold, LOH-derived
figures are ``None`` (missing), never zero; the locus-level unbuffered count
is unaffected.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from mycoamr.annotate import AnnotatedCall, ResistanceIndex, annotate
from mycoamr.model import Zygosity
from mycoamr.panels import canonical_gene
from mycoamr.variants import load_coverage, read_vcf, total_covered
from mycoamr.zygosity import LOHMap, compare, merge_adjacent, scan
from mycoamr.zygosity import analyse as phase_analyse
from mycoamr.zygosity.buffering import (
    BufferingEstimate,
    buffering_estimates,
    summarise_buffering,
)
from mycoamr.zygosity.hmm import HMMReport, scan_hmm
from mycoamr.zygosity.phase import PhaseReport

SPECIES = "Candida albicans"
#: GCF_000182965.3 is 14,282,666 bp over 8 chromosomes.
GENOME_BP = 14_282_666
#: Fixed in ANALYSIS_PLAN.md: below this, genome-wide LOH is not measured.
MIN_COVERED = 0.95


@dataclass(frozen=True)
class IsolateMetrics:
    """One isolate's calls, coverage and buffering, with exclusions stated."""

    run: str
    variants: int
    heterozygous: int
    resistance_matches: int
    unbuffered: int
    coverage_fraction: float | None = None
    mean_depth: float | None = None
    loh_bp: int | None = None
    loh_tracts: int | None = None
    loh_usable: bool = False
    loh_note: str = ""
    #: Model-averaged LOH bp from the HMM sensitivity analysis.
    loh_bp_hmm: float | None = None
    loh_hmm_usable: bool = False
    loh_hmm_note: str = ""
    loh_hmm_expected_false_bp: float | None = None
    phase_available: bool = False
    #: Expected unbuffered count: sum of per-variant P(no wild-type copy)
    #: over resistance calls. None unless every resistance call was
    #: assessed; see :mod:`mycoamr.zygosity.buffering`. This is a
    #: sensitivity quantity beside the pre-registered hard ``unbuffered``
    #: count, not a replacement for it (ANALYSIS_PLAN.md v1.2).
    expected_unbuffered: float | None = None
    buffering_n_assessed: int = 0
    note: str = ""


@dataclass(frozen=True)
class SampleAnalysis:
    """Everything one isolate contributed, kept for pair comparisons."""

    metrics: IsolateMetrics
    calls: list[AnnotatedCall]
    loh_map: LOHMap
    phase: PhaseReport
    covered_regions: dict[str, list[tuple[int, int]]] | None = None
    contig_lengths: dict[str, int] = field(default_factory=dict)
    #: The coverage-aware HMM report, when it ran. ``None`` when the
    #: coverage rule kept LOH (and therefore the HMM) from being assessed.
    loh_hmm: HMMReport | None = None
    #: Per-resistance-call P(no wild-type copy), parallel to
    #: ``resistance_calls(calls)`` in the same order.
    buffering: tuple[BufferingEstimate, ...] = ()


@dataclass(frozen=True)
class Coverage:
    fraction: float | None
    regions: dict[str, list[tuple[int, int]]] | None


def read_coverage(path: Path | str | None, genome_bp: int = GENOME_BP) -> Coverage:
    """Coverage fraction and regions from the pipeline's BED.

    The notebook emits whole covered windows, so summing BED intervals is the
    covered fraction. The final short window of each contig is omitted by the
    producer, which makes the fraction a slight under-estimate — conservative
    for an exclusion rule.
    """
    if path is None:
        return Coverage(None, None)
    with Path(path).open(encoding="utf-8") as fh:
        regions, _ = load_coverage(fh.read().splitlines(), fmt="bed")
    if not regions:
        return Coverage(0.0, regions)
    return Coverage(min(1.0, total_covered(regions) / genome_bp), regions)


def resistance_calls(calls: list[AnnotatedCall]) -> list[AnnotatedCall]:
    """Calls carrying at least one resistance-directed record.

    Matched sensitivity records are not resistance mutations. Counting them
    as such is the bait failure the truth set exists to catch, so the filter
    is explicit rather than inherited from "matched".
    """
    return [
        c
        for c in calls
        if any(r.confidence.direction == "resistance" for r in c.call.matched)
    ]


def analyse(
    run: str,
    vcf_path: Path | str,
    index: ResistanceIndex,
    coverage_path: Path | str | None = None,
    genome_bp: int = GENOME_BP,
    min_coverage: float = MIN_COVERED,
    species: str = SPECIES,
    mean_depth: float | None = None,
) -> SampleAnalysis:
    """Read one VCF and compute its cohort metrics.

    A VCF is required; coverage is not. Without coverage the LOH figures are
    missing and the note says why, because absence of a BED is not absence of
    LOH.
    """
    variants, read_report = read_vcf(vcf_path)
    covered = read_coverage(coverage_path, genome_bp)
    coverage_ok = (
        covered.fraction is not None and covered.fraction >= min_coverage
    )

    loh_map = LOHMap.unassessed()
    loh_bp: int | None = None
    loh_tracts: int | None = None
    loh_usable = False
    loh_note = "coverage unavailable: genome-wide LOH not assessed"
    loh_bp_hmm: float | None = None
    loh_hmm_usable = False
    loh_hmm_note = loh_note
    loh_hmm_false: float | None = None
    hmm_report: HMMReport | None = None
    if covered.fraction is None:
        pass
    elif not coverage_ok:
        loh_note = (
            f"{covered.fraction:.1%} of the genome covered, below the "
            f"pre-registered {min_coverage:.0%}; LOH not assessed"
        )
        loh_hmm_note = loh_note
    else:
        report = scan(
            variants,
            species,
            contig_lengths=read_report.contig_lengths or None,
            covered_regions=covered.regions,
        )
        loh_map = LOHMap.from_report(report)
        loh_usable = report.usable
        if report.usable:
            tracts = merge_adjacent(report.candidates, report.window_size)
            loh_bp = sum(end - start for _, start, end in tracts)
            loh_tracts = len(tracts)
            loh_note = report.summary
        else:
            loh_note = f"LOH not assessed: {report.refusal}"

        hmm = scan_hmm(
            variants,
            species,
            contig_lengths=read_report.contig_lengths or None,
            covered_regions=covered.regions,
        )
        hmm_report = hmm
        loh_hmm_usable = hmm.usable
        loh_hmm_note = hmm.summary
        if hmm.usable:
            loh_bp_hmm = hmm.expected_loh_bp
            loh_hmm_false = hmm.expected_false_bp

    # Resolve gene names to their canonical panel form before grouping, so a
    # gene the consequence annotator names differently from the panel still
    # matches. Without this, CompoundHet.gene holds the raw consequence name
    # while transitions.phase_for matches on AnnotatedCall.canonical_gene, so
    # the phase is silently dropped for any gene whose two names differ. In
    # the Ford/McTaggart VCFs that is FCA1 -> FCY1 (flucytosine) and
    # GSC1 -> FKS1 (echinocandins); ERG11 and the other azole panel genes are
    # spelled identically, which is why this was invisible.
    phase = phase_analyse(
        variants, None, lambda n: canonical_gene(n, species)
    )
    calls, _ = annotate(variants, index, loh=loh_map)
    resistant = resistance_calls(calls)
    transitions = compare([], resistant, loh_after=loh_map, phase_after=phase)
    # Joint P(no wild-type copy) per resistance call. The HMM posterior is
    # the LOH prior where the HMM ran and was usable; elsewhere (coverage
    # rule, refusal) the estimate is genotype-only and says so. Partners
    # are drawn from every annotated call in the gene, matched or novel.
    # Unresolved partners use the measured het-step trans model
    # (ANALYSIS_PLAN.md v1.3), counted from this isolate's own het sites:
    # the hard ``unbuffered`` count above is untouched by it.
    het_positions: dict[str, list[int]] = {}
    for variant in variants:
        if variant.zygosity is Zygosity.HETEROZYGOUS:
            het_positions.setdefault(variant.chrom, []).append(variant.pos)
    for positions in het_positions.values():
        positions.sort()
    buffering = buffering_estimates(
        resistant, hmm_report, partner_calls=calls, het_positions=het_positions
    )
    buffering_summary = summarise_buffering(buffering)

    metrics = IsolateMetrics(
        run=run,
        variants=len(variants),
        heterozygous=sum(
            1 for v in variants if v.zygosity is Zygosity.HETEROZYGOUS
        ),
        resistance_matches=len(resistant),
        unbuffered=transitions.unbuffered_after,
        coverage_fraction=covered.fraction,
        mean_depth=mean_depth,
        loh_bp=loh_bp,
        loh_tracts=loh_tracts,
        loh_usable=loh_usable,
        loh_note=loh_note,
        loh_bp_hmm=loh_bp_hmm,
        loh_hmm_usable=loh_hmm_usable,
        loh_hmm_note=loh_hmm_note,
        loh_hmm_expected_false_bp=loh_hmm_false,
        phase_available=not transitions.phase_unavailable,
        expected_unbuffered=buffering_summary.expected_unbuffered,
        buffering_n_assessed=buffering_summary.n_assessed,
        note=(
            f"{read_report.no_af} variant(s) without a measured allele fraction"
            if read_report.no_af
            else ""
        ),
    )
    return SampleAnalysis(
        metrics=metrics,
        calls=calls,
        loh_map=loh_map,
        phase=phase,
        covered_regions=covered.regions,
        contig_lengths=read_report.contig_lengths or {},
        loh_hmm=hmm_report,
        buffering=tuple(buffering),
    )


def analyse_isolate(
    run: str,
    vcf_path: Path | str,
    index: ResistanceIndex,
    coverage_path: Path | str | None = None,
    genome_bp: int = GENOME_BP,
    min_coverage: float = MIN_COVERED,
    species: str = SPECIES,
    mean_depth: float | None = None,
) -> IsolateMetrics:
    """The metrics alone, for callers that do not need the calls."""
    return analyse(
        run,
        vcf_path,
        index,
        coverage_path=coverage_path,
        genome_bp=genome_bp,
        min_coverage=min_coverage,
        species=species,
        mean_depth=mean_depth,
    ).metrics

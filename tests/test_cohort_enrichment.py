"""Tests for the prediction-3 within-genome enrichment test."""

import pytest

from mycoamr.annotate import AnnotatedCall
from mycoamr.cohort.enrichment import enrichment, resistance_loci
from mycoamr.cohort.manifest import Isolate
from mycoamr.cohort.metrics import IsolateMetrics, SampleAnalysis
from mycoamr.model import (
    Call,
    Confidence,
    MutationType,
    ResistanceRecord,
    Substitution,
    Zygosity,
)
from mycoamr.variants.vcf import AFSource, Variant
from mycoamr.zygosity import LOHMap, PhaseReport


def _record(score: int = 1) -> ResistanceRecord:
    return ResistanceRecord(
        species="Candida albicans",
        gene="ERG11",
        drug="fluconazole",
        mutation=Substitution("Y", 132, "F"),
        mutation_type=MutationType.SNP,
        confidence=Confidence(score),
        source_db="test",
    )


def _call(
    chrom: str = "chr1",
    pos: int = 5_000,
    score: int | None = 1,
) -> AnnotatedCall:
    sub = Substitution("Y", 132, "F")
    matched = (_record(score),) if score is not None else ()
    call = Call(
        gene="ERG11",
        mutation=sub,
        zygosity=Zygosity.HOMOZYGOUS_ALT,
        allele_fraction=0.99,
        matched=matched,
    )
    variant = Variant(
        chrom=chrom,
        pos=pos,
        ref="A",
        alt="T",
        genotype="1/1",
        allele_fraction=0.99,
        af_source=AFSource.FORMAT_AD,
    )
    return AnnotatedCall(call=call, variant=variant)


def _analysis(
    run: str,
    calls: list[AnnotatedCall],
    loh: LOHMap | None = None,
    regions: dict[str, list[tuple[int, int]]] | None = None,
    contigs: dict[str, int] | None = None,
    usable: bool = True,
) -> SampleAnalysis:
    loh = loh if loh is not None else LOHMap([("chr1", 0, 10_000)])
    regions = regions if regions is not None else {"chr1": [(0, 1_000_000)]}
    contigs = contigs if contigs is not None else {"chr1": 1_000_000}
    metrics = IsolateMetrics(
        run=run,
        variants=len(calls),
        heterozygous=0,
        resistance_matches=len(calls),
        unbuffered=0,
        coverage_fraction=1.0,
        loh_bp=10_000,
        loh_tracts=1,
        loh_usable=usable,
    )
    return SampleAnalysis(
        metrics=metrics,
        calls=calls,
        loh_map=loh,
        phase=PhaseReport(),
        covered_regions=regions,
        contig_lengths=contigs,
    )


def _isolate(run: str = "SRR1", patient: str = "p1") -> Isolate:
    return Isolate(run=run, isolate="1", patient=patient, mic=1.0)


def test_loci_inside_loh_are_enriched():
    calls = [_call(pos=1_000 + i) for i in range(10)]
    result = enrichment(
        {"SRR1": _analysis("SRR1", calls)},
        [_isolate()],
        permutations=199,
        seed=7,
    )
    assert result["available"] is True
    assert result["loci"] == 10
    assert result["observed"] == 10
    assert result["expected"] == pytest.approx(10 * 0.01)
    assert result["ratio"] > 50
    assert result["p"] < 0.05


def test_loci_outside_loh_are_not_enriched():
    calls = [_call(pos=500_000 + i) for i in range(10)]
    result = enrichment(
        {"SRR1": _analysis("SRR1", calls)},
        [_isolate()],
        permutations=199,
        seed=7,
    )
    assert result["available"] is True
    assert result["observed"] == 0
    assert result["ratio"] == 0.0
    assert result["p"] == 1.0


def test_no_resistance_loci_is_not_available():
    result = enrichment(
        {"SRR1": _analysis("SRR1", [_call(score=None)])},
        [_isolate()],
        permutations=99,
    )
    assert result["available"] is False
    assert "no assayable" in result["reason"]


def test_sensitivity_records_are_not_resistance_loci():
    result = enrichment(
        {"SRR1": _analysis("SRR1", [_call(score=-1)])},
        [_isolate()],
        permutations=99,
    )
    assert result["available"] is False


def test_unassessed_loh_is_excluded():
    result = enrichment(
        {"SRR1": _analysis("SRR1", [_call()], usable=False)},
        [_isolate()],
        permutations=99,
    )
    assert result["available"] is False


def test_locus_without_covered_bases_is_skipped():
    analysis = _analysis(
        "SRR1",
        [_call(chrom="chr1"), _call(chrom="chr2")],
        regions={"chr1": [(0, 1_000_000)]},
        contigs={"chr1": 1_000_000, "chr2": 1_000_000},
    )
    result = enrichment(
        {"SRR1": analysis}, [_isolate()], permutations=99, seed=7
    )
    assert result["loci"] == 1
    assert result["skipped"] == 1


def test_coverage_is_the_denominator_for_the_null():
    analysis = _analysis(
        "SRR1",
        [_call(pos=1_000 + i) for i in range(10)],
        loh=LOHMap([("chr1", 0, 50_000)]),
        regions={"chr1": [(0, 100_000)]},
        contigs={"chr1": 1_000_000},
    )
    result = enrichment(
        {"SRR1": analysis}, [_isolate()], permutations=99, seed=7
    )
    assert result["expected"] == pytest.approx(5.0)


def test_no_loh_makes_the_ratio_undefined():
    analysis = _analysis("SRR1", [_call()], loh=LOHMap([]))
    result = enrichment(
        {"SRR1": analysis}, [_isolate()], permutations=99, seed=7
    )
    assert result["available"] is True
    assert result["ratio"] is None
    assert result["p"] == 1.0
    assert "no LOH" in result["note"]


def test_same_seed_is_deterministic():
    calls = [_call(pos=1_000 + i) for i in range(3)]
    analyses = {"SRR1": _analysis("SRR1", calls)}
    first = enrichment(analyses, [_isolate()], permutations=199, seed=11)
    second = enrichment(analyses, [_isolate()], permutations=199, seed=11)
    assert first["p"] == second["p"]
    assert first["ratio"] == second["ratio"]


def test_resistance_loci_are_unique_positions():
    call = _call()
    assert resistance_loci([call, call]) == [("chr1", 5_000)]


def test_rows_keep_isolates_with_no_loci():
    result = enrichment(
        {
            "SRR1": _analysis("SRR1", [_call()]),
            "SRR2": _analysis("SRR2", []),
        },
        [_isolate("SRR1", "p1"), _isolate("SRR2", "p2")],
        permutations=99,
        seed=7,
    )
    assert [row["run"] for row in result["rows"]] == ["SRR1", "SRR2"]
    assert result["rows"][1]["loci"] == 0

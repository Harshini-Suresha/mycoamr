"""Tests for concordance, simulation and the truth-set evaluator."""


import pytest

from mycoamr.annotate import AnnotatedCall, Caveat
from mycoamr.benchmark.concordance import (
    Call,
    Site,
    concordance,
    normalise_gt,
    parse_query,
)
from mycoamr.benchmark.simulate import simulate_loh_vcf, simulate_reads
from mycoamr.benchmark.truth import (
    CallView,
    Observed,
    TruthReport,
    TruthRow,
    evaluate,
    render_markdown,
    view,
)
from mycoamr.model import (
    Call as ModelCall,
)
from mycoamr.model import (
    Confidence,
    MutationType,
    ResistanceRecord,
    Substitution,
    Zygosity,
)
from mycoamr.variants import AFSource, Variant, read_vcf
from mycoamr.zygosity import merge_adjacent, scan


def variant(pos: int = 1) -> Variant:
    return Variant(
        chrom="c",
        pos=pos,
        ref="A",
        alt="T",
        genotype="0/1",
        allele_fraction=0.5,
        af_source=AFSource.FORMAT_AD,
    )


def annotated(
    mutation: str = "K143R",
    *,
    score: int = 8,
    caveats: frozenset[Caveat] = frozenset(),
) -> AnnotatedCall:
    ref, pos, alt = mutation[0], int(mutation[1:-1]), mutation[-1]
    record = ResistanceRecord(
        species="Candida albicans",
        gene="ERG11",
        drug="fluconazole",
        mutation=Substitution(ref, pos, alt),
        mutation_type=MutationType.SNP,
        confidence=Confidence(score),
        source_db="test",
    )
    return AnnotatedCall(
        call=ModelCall(
            gene="ERG11",
            mutation=Substitution(ref, pos, alt),
            zygosity=Zygosity.HETEROZYGOUS,
            allele_fraction=0.5,
            matched=(record,),
        ),
        variant=variant(),
        caveats=caveats,
        canonical_gene="ERG11",
    )


def test_normalise_gt_hides_phase_separator():
    assert normalise_gt("0|1") == normalise_gt("0/1")
    assert normalise_gt("1/0") == "0/1"
    assert normalise_gt("./.") == "./."


def test_parse_query_reads_ad_fraction():
    lines = ["c\t10\tA\tT\t0/1\t10,10"]
    calls = parse_query(lines)
    assert calls[Site("c", 10, "A", "T")].allele_fraction == pytest.approx(0.5)


def test_concordance_separates_missing_from_disagreeing():
    a = {
        Site("c", 1, "A", "T"): Call("0/1", 0.5),
        Site("c", 2, "A", "G"): Call("1/1", 0.95),
    }
    b = {
        Site("c", 1, "A", "T"): Call("0/1", 0.48),
        Site("c", 3, "A", "C"): Call("0/1", 0.5),
    }
    result = concordance(a, b)
    assert result["shared"] == 1
    assert result["only_first"] == 1
    assert result["only_second"] == 1
    assert result["exact_genotype_rate"] == 1.0
    assert result["af_spearman"] is None


def test_simulated_reads_have_requested_fraction():
    context = "A" * 200
    reads = simulate_reads(
        context, 100, "C", 0.35, depth=100, read_length=200, reverse_half=False
    )
    alt = sum(1 for _, sequence, _ in reads if sequence[100] == "C")
    assert alt == 35


def test_allele_fraction_out_of_range_is_refused():
    with pytest.raises(ValueError):
        simulate_reads("A" * 200, 100, "C", 1.5, depth=10, read_length=200)


def test_planted_loh_tract_is_found(tmp_path):
    path = tmp_path / "loh.vcf"
    truth = simulate_loh_vcf(
        path,
        contig="SIM",
        length=2_000_000,
        tract=(500_000, 1_500_000),
        het_per_kb=1.0,
    )
    assert truth["tract_start"] == 500_000
    variants, report = read_vcf(path)
    result = scan(
        variants,
        "Candida albicans",
        contig_lengths=report.contig_lengths,
        covered_regions={"SIM": [(0, 2_000_000)]},
    )
    assert result.usable
    tracts = merge_adjacent(result.candidates, result.window_size)
    assert any(start < 1_500_000 and end > 500_000 for _, start, end in tracts)


def test_truth_counts_caveated_match_as_true_negative():
    truth = [
        TruthRow(
            run="r1",
            patient="p",
            level="variant",
            gene="ERG11",
            mutation="K128T",
            metric="asserted_resistance",
            expected="0",
        )
    ]
    call = annotated("K128T", caveats=frozenset({Caveat.CONFLICTING_EVIDENCE}))
    report = evaluate(
        truth, {"r1": Observed(run="r1", calls=(view(call),))}
    )
    assert report.variant_tp == 0
    assert report.variant_fp == 0
    assert report.variant_tn == 1
    assert report.caveated_baits == 1
    assert report.baseline_fp == 1
    assert report.baseline_tn == 0


def test_sensitivity_only_record_is_never_asserted_resistance():
    call = annotated("D116E", score=-3)
    assert view(call).asserted_resistance is False
    report = evaluate([], {"r1": Observed(run="r1", calls=(view(call),))})
    assert report.sensitivity_only == 1


def test_truth_gap_alone_does_not_erase_the_call():
    truth = [
        TruthRow(
            run="r1",
            patient="p",
            level="variant",
            gene="ERG11",
            mutation="F126L",
            metric="asserted_resistance",
            expected="1",
        )
    ]
    call = annotated(
        "F126L", caveats=frozenset({Caveat.HETEROZYGOUS_EVIDENCE_GAP})
    )
    report = evaluate(
        truth, {"r1": Observed(run="r1", calls=(view(call),))}
    )
    assert report.variant_tp == 1
    assert report.variant_fp == 0


def test_truth_counts_asserted_match_as_true_positive():
    truth = [
        TruthRow(
            run="r1",
            patient="p",
            level="variant",
            gene="ERG11",
            mutation="K143R",
            metric="asserted_resistance",
            expected="1",
        )
    ]
    report = evaluate(
        truth, {"r1": Observed(run="r1", calls=(view(annotated()),))}
    )
    assert report.variant_tp == 1
    assert report.precision == 1.0
    assert report.recall == 1.0


def _with_drugs(*records: ResistanceRecord) -> AnnotatedCall:
    return AnnotatedCall(
        call=ModelCall(
            gene="ERG11",
            mutation=Substitution("K", 143, "R"),
            zygosity=Zygosity.HETEROZYGOUS,
            allele_fraction=0.5,
            matched=records,
        ),
        variant=variant(),
        caveats=frozenset({Caveat.CONFLICTING_EVIDENCE}),
        canonical_gene="ERG11",
    )


def _record(drug: str, score: int) -> ResistanceRecord:
    return ResistanceRecord(
        species="Candida albicans",
        gene="ERG11",
        drug=drug,
        mutation=Substitution("K", 143, "R"),
        mutation_type=MutationType.SNP,
        confidence=Confidence(score),
        source_db="test",
    )


def test_drug_scoped_assertion_ignores_conflict_for_other_drugs():
    truth = [
        TruthRow(
            run="r1",
            patient="p",
            level="variant",
            gene="ERG11",
            mutation="K143R",
            metric="asserted_resistance",
            expected="1",
            drug="Fluconazole",
        )
    ]
    call = _with_drugs(_record("fluconazole", 8), _record("itraconazole", -8))
    report = evaluate(
        truth, {"r1": Observed(run="r1", calls=(view(call),))}
    )
    assert report.variant_tp == 1
    assert report.variant_fn == 0


def test_drug_scoped_assertion_respects_conflict_for_the_named_drug():
    truth = [
        TruthRow(
            run="r1",
            patient="p",
            level="variant",
            gene="ERG11",
            mutation="K143R",
            metric="asserted_resistance",
            expected="1",
            drug="Fluconazole",
        )
    ]
    call = _with_drugs(_record("fluconazole", 8), _record("fluconazole", -8))
    report = evaluate(
        truth, {"r1": Observed(run="r1", calls=(view(call),))}
    )
    assert report.variant_fn == 1
    assert report.baseline_tp == 1


def test_truth_render_reports_denominators_and_small_n_caution():
    report = TruthReport(rows=4, variant_tp=7, variant_fn=1, variant_tn=6)
    # precision 7/7 (n=7), recall 7/8 (n=8): both below SMALL_N_LABELS.
    assert report.precision_n == 7
    assert report.recall_n == 8
    assert report.small_n is True
    markdown = render_markdown(report)
    assert "precision on n=7" in markdown
    assert "recall on n=8" in markdown
    assert "Small-n caution" in markdown
    assert "not accuracy against truth" in markdown


def test_truth_render_omits_small_n_caution_at_scale():
    report = TruthReport(
        rows=20, variant_tp=12, variant_fp=1, variant_fn=1, variant_tn=6
    )
    assert report.small_n is False
    assert "Small-n caution" not in render_markdown(report)


def test_shipped_truth_variant_rows_unique_with_sources():
    from pathlib import Path

    from mycoamr.benchmark.truth import load_truth

    path = Path(__file__).parents[1] / "data" / "truth_set.tsv"
    rows = [r for r in load_truth(path) if r.level == "variant"]
    # 7 original (incl. pending Scott ERG251) + 14 from
    # examples/build_variant_truth_expansion.py (8 evaluable Ford,
    # 6 pending Coste). Guards against silently shrinking back to
    # the original six evaluable labels.
    assert len(rows) >= 21
    keys = [
        (r.run, r.gene, r.mutation, r.metric, r.drug) for r in rows
    ]
    assert len(set(keys)) == len(keys)
    for row in rows:
        assert row.gene and row.mutation
        assert row.expected in {"0", "1"}
        assert row.source, f"variant row without source: {row}"


def test_truth_file_isolate_rows_name_a_real_metric():
    from pathlib import Path

    from mycoamr.benchmark.truth import load_truth

    path = Path(__file__).parents[1] / "data" / "truth_set.tsv"
    for row in load_truth(path):
        if row.level == "isolate":
            assert row.metric in {
                "resistance_matches",
                "unbuffered",
                "loh_chr3",
                "loh_chr5",
            }
            assert hasattr(Observed(run="r1"), row.metric)


def test_truth_missing_positive_is_false_negative():
    truth = [
        TruthRow(
            run="r1",
            patient="p",
            level="variant",
            gene="ERG11",
            mutation="K143R",
            metric="asserted_resistance",
            expected="1",
        )
    ]
    report = evaluate(truth, {"r1": Observed(run="r1")})
    assert report.variant_fn == 1


def test_truth_skips_isolate_without_vcf():
    truth = [
        TruthRow(
            run="r1",
            patient="p",
            level="variant",
            gene="ERG11",
            mutation="K143R",
            metric="asserted_resistance",
            expected="1",
        )
    ]
    report = evaluate(truth, {})
    assert report.evaluated == 0
    assert report.skipped == ["r1"]


def test_truth_isolate_counts_report_signed_error():
    truth = [
        TruthRow(
            run="r1",
            patient="p",
            level="isolate",
            gene="",
            mutation="",
            metric="unbuffered",
            expected="2",
        )
    ]
    report = evaluate(
        truth,
        {"r1": Observed(run="r1", unbuffered=1, resistance_matches=2)},
    )
    assert report.isolate_rows[0]["error"] == -1
    assert report.isolate_rows[0]["exact"] is False


def test_truth_loh_chromosome_metric_and_unassessed_skip():
    truth = [
        TruthRow(
            run="r1",
            patient="p",
            level="isolate",
            gene="",
            mutation="",
            metric="loh_chr3",
            expected="1",
        ),
        TruthRow(
            run="r2",
            patient="p",
            level="isolate",
            gene="",
            mutation="",
            metric="loh_chr5",
            expected="0",
        ),
    ]
    # r1 assessed with a chr3 tract; r2 unassessed (None) -> skipped,
    # never scored as an absent tract.
    report = evaluate(
        truth,
        {
            "r1": Observed(run="r1", loh_chr3=1),
            "r2": Observed(run="r2", loh_chr5=None),
        },
    )
    assert report.isolate_rows[0]["exact"] is True
    assert report.skipped == ["r2:loh_chr5"]

class TestZygosityResolvesDatabaseConflict:
    """A same-drug conflict in the database is broken on zygosity.

    Only a conflict where one drug carries both directions reaches this. A
    resistance record for fluconazole and a sensitivity record for miconazole
    is not a conflict about fluconazole and never did demote the call.
    """

    @staticmethod
    def _view(caveats: frozenset[str]) -> CallView:
        return CallView(
            gene="ERG11",
            mutation="V437I",
            asserted_resistance=False,
            has_resistance_record=True,
            has_sensitivity_record=True,
            caveats=caveats,
            resistance_drugs=frozenset({"fluconazole"}),
            sensitivity_drugs=frozenset({"fluconazole"}),
        )

    def test_homozygous_by_loh_asserts(self):
        """No wild-type copy remains, so the variant cannot be buffered."""
        view = self._view(frozenset({"conflicting_evidence", "homozygous_by_loh"}))
        assert view.asserts("Fluconazole") is True

    def test_heterozygous_does_not_assert(self):
        """A wild-type copy remains, which is the buffering case."""
        view = self._view(
            frozenset({"conflicting_evidence", "heterozygous_evidence_gap"})
        )
        assert view.asserts("Fluconazole") is False

    def test_unknown_zygosity_stays_conservative(self):
        """Nothing is known about buffering, so the conflict is not resolved."""
        view = self._view(frozenset({"conflicting_evidence", "zygosity_unknown"}))
        assert view.asserts("Fluconazole") is False

    def test_unknown_wins_over_homozygous_when_both_present(self):
        """An explicit unknown is not overridden by a homozygous flag."""
        view = self._view(
            frozenset({"zygosity_unknown", "homozygous_by_loh"})
        )
        assert view.asserts("Fluconazole") is False

    def test_no_zygosity_information_stays_conservative(self):
        view = self._view(frozenset({"conflicting_evidence"}))
        assert view.asserts("Fluconazole") is False

    def test_zygosity_is_not_consulted_without_a_conflict(self):
        """Heterozygous is not a reason to refuse an unconflicted record.

        Guards the rule against widening into a general zygosity filter: the
        truth set contains heterozygous ERG11 F126L calls that are genuine
        true positives because fluconazole carries no sensitivity record
        there.
        """
        view = CallView(
            gene="ERG11",
            mutation="F126L",
            asserted_resistance=True,
            has_resistance_record=True,
            has_sensitivity_record=False,
            caveats=frozenset({"heterozygous_evidence_gap"}),
            resistance_drugs=frozenset({"fluconazole"}),
            sensitivity_drugs=frozenset(),
        )
        assert view.asserts("Fluconazole") is True

    def test_other_drug_sensitivity_is_not_a_conflict(self):
        view = CallView(
            gene="ERG11",
            mutation="V437I",
            asserted_resistance=False,
            has_resistance_record=True,
            has_sensitivity_record=True,
            caveats=frozenset({"heterozygous_evidence_gap"}),
            resistance_drugs=frozenset({"fluconazole"}),
            sensitivity_drugs=frozenset({"miconazole"}),
        )
        assert view.asserts("Fluconazole") is True

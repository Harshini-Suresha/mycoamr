"""Tests for the post hoc all-consecutive-pairs sensitivity.

The primary baseline→endpoint test is untouched; these tests pin the
ordering, the no-compaction-across-a-gap rule, the cluster-aware
inference, and the all-isolates mixed-model rows.
"""

import pytest

from mycoamr.annotate import ResistanceIndex
from mycoamr.cohort.manifest import Isolate, Series
from mycoamr.cohort.metrics import IsolateMetrics, SampleAnalysis
from mycoamr.cohort.report import (
    _consecutive_pair_rows,
    _consecutive_sensitivity,
    _model_rows,
    build_report,
    render_markdown,
)
from mycoamr.cohort.stats import cluster_bootstrap, within_cluster_permutation
from mycoamr.zygosity import LOHMap, PhaseReport

VCF_BODY = (
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=ANN,Number=.,Type=String,Description="Functional annotations: '
    "'Allele|Annotation|Annotation_Impact|Gene_Name|Gene_ID|Feature_Type|"
    "Feature_ID|Transcript_BioType|Rank|HGVS.c|HGVS.p|cDNA.pos|CDS.pos|AA.pos|"
    "Distance|ERRORS'\">\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tISO\n"
    "chr5\t1000\t.\tA\tT\t900\tPASS\tANN=T|missense_variant|MODERATE|ERG11|g|"
    "transcript|t|protein_coding|1/1|c.395A>T|p.Tyr132Phe|395|395|132||"
    "\tGT:AD\t0/1:95,105\n"
)


def _isolate(run: str, number: str, patient: str, mic: float | None) -> Isolate:
    return Isolate(run=run, isolate=number, patient=patient, mic=mic)


def _analysis(run: str, unbuffered: int) -> SampleAnalysis:
    metrics = IsolateMetrics(
        run=run,
        variants=10,
        heterozygous=5,
        resistance_matches=0,
        unbuffered=unbuffered,
        coverage_fraction=1.0,
        loh_bp=1_000,
        loh_tracts=1,
        loh_usable=True,
    )
    return SampleAnalysis(
        metrics=metrics, calls=[], loh_map=LOHMap([]), phase=PhaseReport()
    )


def _three_isolate_series() -> Series:
    # Deliberately not in MIC order in the tuple: ordering is the series' job.
    return Series(
        patient="p",
        isolates=(
            _isolate("S3", "3", "p", 8.0),
            _isolate("S1", "1", "p", 1.0),
            _isolate("S2", "2", "p", 2.0),
        ),
    )


def test_consecutive_pairs_follow_mic_order_not_tuple_order():
    member = _three_isolate_series()
    assert [i.run for i in member.in_mic_order] == ["S1", "S2", "S3"]
    assert [(a.run, b.run) for a, b in member.consecutive_pairs()] == [
        ("S1", "S2"),
        ("S2", "S3"),
    ]
    assert member.mic_rank(member.isolates[0]) == 2


def test_consecutive_pairs_use_isolate_number_for_mic_ties_and_skip_missing_mic():
    member = Series(
        patient="p",
        isolates=(
            _isolate("S9", "9", "p", 4.0),
            _isolate("S7", "7", "p", 4.0),
            _isolate("SX", "8", "p", None),
            _isolate("S1", "1", "p", 1.0),
        ),
    )
    assert [i.run for i in member.in_mic_order] == ["S1", "S7", "S9"]
    assert [(a.run, b.run) for a, b in member.consecutive_pairs()] == [
        ("S1", "S7"),
        ("S7", "S9"),
    ]


def test_consecutive_deltas_telescope_to_the_primary_delta():
    member = _three_isolate_series()
    analyses = {
        "S1": _analysis("S1", 0),
        "S2": _analysis("S2", 1),
        "S3": _analysis("S3", 1),
    }
    included, excluded = _consecutive_pair_rows([member], analyses)
    assert excluded == []
    assert [(r["log2_mic_fold_change"], r["unbuffered_delta"]) for r in included] == [
        (1.0, 1),
        (2.0, 0),
    ]
    # A complete chain sums to the baseline→endpoint delta the primary uses.
    assert sum(r["unbuffered_delta"] for r in included) == (
        analyses["S3"].metrics.unbuffered - analyses["S1"].metrics.unbuffered
    )


def test_missing_intermediate_is_never_skipped_over():
    member = _three_isolate_series()
    analyses = {"S1": _analysis("S1", 0), "S3": _analysis("S3", 2)}
    included, excluded = _consecutive_pair_rows([member], analyses)
    # Both adjacent pairs touch the missing S2; compacting the chain would
    # invent a non-consecutive S1→S3 pair.
    assert included == []
    assert [(r["before_run"], r["after_run"]) for r in excluded] == [
        ("S1", "S2"),
        ("S2", "S3"),
    ]
    assert all("VCF missing" in r["reason"] for r in excluded)


def test_sensitivity_counts_intermediates_and_multi_pair_patients():
    members = [
        _three_isolate_series(),
        Series(
            patient="q",
            isolates=(
                _isolate("T1", "1", "q", 1.0),
                _isolate("T2", "2", "q", 4.0),
            ),
        ),
    ]
    analyses = {
        "S1": _analysis("S1", 0),
        "S2": _analysis("S2", 1),
        "S3": _analysis("S3", 1),
        "T1": _analysis("T1", 0),
        "T2": _analysis("T2", 1),
    }
    block = _consecutive_sensitivity(members, analyses)
    assert block["label"].startswith("post hoc")
    assert block["n_pairs"] == 3
    assert block["n_patients"] == 2
    assert block["n_patients_with_multiple_pairs"] == 1
    assert block["n_isolates_in_pairs"] == 5
    # S2 is neither patient p's baseline nor its endpoint.
    assert block["n_intermediate_isolates"] == 1
    assert block["n_pairs_excluded"] == 0


def test_cluster_bootstrap_refuses_too_few_clusters():
    result = cluster_bootstrap([[(0.0, 0.0), (1.0, 1.0)]], resamples=50)
    assert result["ci"] is None
    assert result["n_valid"] == 0


def test_cluster_bootstrap_is_deterministic_and_brackets_strong_alignment():
    grouped = [
        [(0.0, 0.0), (1.0, 0.0), (2.0, 1.0), (3.0, 1.0)],
        [(0.0, 0.0), (2.0, 1.0)],
        [(1.0, 0.0), (3.0, 1.0)],
        [(0.0, 0.0), (1.0, 1.0), (3.0, 2.0)],
    ]
    first = cluster_bootstrap(grouped, resamples=500)
    second = cluster_bootstrap(grouped, resamples=500)
    assert first == second
    assert first["ci"] is not None
    lo, hi = first["ci"]
    assert -1.0 <= lo <= hi <= 1.0
    assert first["n_valid"] == 500


def test_within_patient_permutation_finds_perfect_timing_alignment():
    grouped = [
        [(0.0, 0.0), (1.0, 1.0), (3.0, 2.0)],
        [(0.0, 0.0), (2.0, 1.0), (4.0, 2.0)],
        [(1.0, 0.0), (2.0, 1.0), (5.0, 2.0)],
    ]
    result = within_cluster_permutation(grouped, permutations=999)
    assert result["p"] is not None
    assert 0 < result["p"] <= 0.05
    assert within_cluster_permutation(grouped, permutations=999) == result


def test_within_patient_permutation_is_uninformative_for_single_pair_patients():
    # One pair per patient: shuffling within a patient changes nothing, so
    # every permutation reproduces the observed rho and p = 1. This is the
    # honest statement that such patients carry no timing information.
    grouped = [[(0.0, 0.0)], [(1.0, 1.0)], [(2.0, 1.0)], [(3.0, 2.0)]]
    result = within_cluster_permutation(grouped, permutations=99)
    assert result["p"] == pytest.approx(1.0)


def test_within_patient_permutation_refuses_too_few_pairs():
    result = within_cluster_permutation([[(0.0, 0.0)]], permutations=99)
    assert result["p"] is None


def test_model_rows_include_intermediates_and_singletons():
    isolates = [
        _isolate("S1", "1", "p", 1.0),
        _isolate("S2", "2", "p", 2.0),
        _isolate("S3", "3", "p", 8.0),
        _isolate("T1", "1", "solo", 4.0),
        _isolate("X1", "9", "p", None),
        _isolate("Y1", "10", "p", 16.0),
    ]
    analyses = {
        run: _analysis(run, 1)
        for run in ("S1", "S2", "S3", "T1", "X1")  # Y1: no VCF
    }
    rows = _model_rows(isolates, analyses)
    assert [(r["run"], r["timepoint"]) for r in rows] == [
        ("S1", 0),
        ("S2", 1),
        ("S3", 2),
        ("T1", 0),
    ]


def test_build_report_wires_consecutive_pairs_without_touching_primary(
    tmp_path, monkeypatch
):
    results = tmp_path / "vcf"
    results.mkdir()
    manifest_rows = [
        ("S1", "1", "p", "1"),
        ("S2", "2", "p", "2"),
        ("S3", "3", "p", "8"),
        ("T1", "1", "q", "1"),
        ("T2", "2", "q", "4"),
    ]
    for run, *_ in manifest_rows:
        (results / f"{run}.csq.vcf").write_text(VCF_BODY, encoding="utf-8")
    manifest = tmp_path / "cohort.tsv"
    manifest.write_text(
        "run_accession\tisolate\tpatient\tfluconazole_mic_ug_ml\n"
        + "".join("\t".join(row) + "\n" for row in manifest_rows),
        encoding="utf-8",
    )
    # Stub the mixed model: this test pins the wiring and which rows reach
    # it, not statsmodels on five constant-outcome isolates (covered by
    # the mixed-effects tests in test_cohort.py).
    model_rows_seen: list[dict[str, object]] = []

    def _stub_mixed_effects(rows, **_kwargs):
        model_rows_seen.extend(rows)
        return {"available": False, "reason": "stubbed in test"}

    monkeypatch.setattr(
        "mycoamr.cohort.report.mixed_effects", _stub_mixed_effects
    )
    report = build_report(manifest, results, ResistanceIndex([], "Candida albicans"))
    # Every isolate — intermediates included — reaches the mixed model.
    assert [r["run"] for r in model_rows_seen] == ["S1", "S2", "S3", "T1", "T2"]

    # Primary and BH family are exactly the pre-registered ones.
    assert report["primary"]["n"] == 2
    assert set(report["secondary"]) == {
        "endpoint_unbuffered_vs_log2_mic",
        "buffer_losses_vs_log2_fold",
        "loh_bp_vs_log2_fold",
        "het_density_vs_log2_fold",
    }
    block = report["sensitivity"]["consecutive_pairs"]
    assert block["n_pairs"] == 3
    assert block["n_intermediate_isolates"] == 1
    assert len(block["pairs"]) == 3

    markdown = render_markdown(report)
    assert "Sensitivity: all consecutive pairs (post hoc" in markdown
    assert "## Mixed-effects model" in markdown

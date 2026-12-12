"""Tests for the public Python API and its shared R parity fixture."""

import json
from pathlib import Path

import pytest

import mycoamr

FIXTURES = (
    Path(__file__).parents[1]
    / "r"
    / "mycoamr"
    / "inst"
    / "extdata"
    / "parity"
)


def _annotate(declared_ploidy: int = 2) -> dict:
    return mycoamr.annotate_vcf(
        str(FIXTURES / "parity.vcf"),
        species="Candida albicans",
        declared_ploidy=declared_ploidy,
        database_path=str(FIXTURES / "parity.tsv"),
        database_name="parity-fixture",
        sample="PARITY",
    )


def _annotate_with_loh_and_phase() -> dict:
    return mycoamr.annotate_vcf(
        str(FIXTURES / "analysis.vcf"),
        species="Candida albicans",
        database_path=str(FIXTURES / "parity.tsv"),
        database_name="parity-fixture",
        sample="PARITY",
        loh=True,
        coverage_path=str(FIXTURES / "coverage.bed"),
        coverage_format="bed",
        loh_window=100,
        phase=True,
    )


def test_public_api_matches_shared_golden_output():
    actual = _annotate()
    actual["provenance"]["vcf"] = "<VCF>"
    expected = json.loads((FIXTURES / "expected.json").read_text())

    assert actual == expected


def test_public_api_matches_loh_and_phase_golden_output():
    actual = _annotate_with_loh_and_phase()
    actual["provenance"]["vcf"] = "<VCF>"
    actual["provenance"]["coverage"] = "<COVERAGE>"
    expected = json.loads((FIXTURES / "analysis-expected.json").read_text())

    assert actual == expected


def test_loh_analysis_requires_coverage_inputs_to_be_consistent():
    with pytest.raises(ValueError, match="coverage_path requires loh=True"):
        mycoamr.annotate_vcf(
            str(FIXTURES / "analysis.vcf"),
            species="Candida albicans",
            coverage_path=str(FIXTURES / "coverage.bed"),
        )

    with pytest.raises(ValueError, match="loh_window must be a positive integer"):
        mycoamr.annotate_vcf(
            str(FIXTURES / "analysis.vcf"),
            species="Candida albicans",
            loh=True,
            loh_window=0,
        )


@pytest.mark.parametrize("thresholds", ["", 1])
def test_invalid_thresholds_are_not_silently_defaulted(thresholds):
    with pytest.raises(ValueError, match="thresholds"):
        mycoamr.annotate_vcf(
            str(FIXTURES / "parity.vcf"),
            species="Candida albicans",
            thresholds=thresholds,
        )


def test_declared_ploidy_is_provenance_not_an_interpretation_override():
    diploid = _annotate(declared_ploidy=2)
    haploid = _annotate(declared_ploidy=1)

    assert diploid["declared_ploidy"] == 2
    assert haploid["declared_ploidy"] == 1
    diploid.pop("declared_ploidy")
    haploid.pop("declared_ploidy")
    assert diploid == haploid


@pytest.mark.parametrize("declared_ploidy", [0, 3, 1.5, 1.0, True])
def test_invalid_declared_ploidy_is_rejected(declared_ploidy):
    with pytest.raises(ValueError, match="declared_ploidy"):
        _annotate(declared_ploidy=declared_ploidy)


def test_custom_database_provenance_uses_content_hash():
    result = _annotate()
    assert result["provenance"]["database_release"].startswith("sha256:")


def test_explicit_custom_database_release_is_preserved():
    result = mycoamr.annotate_vcf(
        str(FIXTURES / "parity.vcf"),
        species="Candida albicans",
        database_path=str(FIXTURES / "parity.tsv"),
        database_name="parity-fixture",
        database_release="curated-fixture-v1",
        sample="PARITY",
    )

    assert result["provenance"]["database_release"] == "curated-fixture-v1"


def test_vcf_sample_name_is_used_when_sample_argument_is_omitted():
    result = mycoamr.annotate_vcf(
        str(FIXTURES / "parity.vcf"),
        species="Candida albicans",
        database_path=str(FIXTURES / "parity.tsv"),
        database_name="parity-fixture",
    )

    assert result["isolate"] == "PARITY"


def test_default_database_reports_its_pinned_release(monkeypatch, tmp_path):
    from mycoamr.databases import fungamr

    monkeypatch.setattr(fungamr, "load", lambda: ([], None))
    empty_vcf = tmp_path / "empty.vcf"
    empty_vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    result = mycoamr.annotate_vcf(
        str(empty_vcf),
        species="Candida albicans",
        declared_ploidy=2,
    )

    assert result["provenance"]["database_release"] == fungamr.RELEASE

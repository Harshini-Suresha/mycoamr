"""Tests for the FungAMR↔ENA cohort miner (``examples/build_fungamr_ena_cohort.py``).

Fixtures are tiny synthetic/mimicking rows, so the suite runs offline:
ENA runs come from a written TSV, never the network. One test class is
skipped unless the pinned FungAMR release is in the local cache, mirroring
``test_fungamr.TestAgainstRealFile``.
"""

from pathlib import Path

import pytest

from examples.build_fungamr_ena_cohort import (
    build_manifest,
    has_numeric_mic,
    is_ambiguous_numeric,
    is_placeholder,
    is_sc5314_family,
    load_fungamr_c_albicans,
    parse_mic,
    split_strain_tokens,
    strain_key,
)
from mycoamr.databases import fungamr

HEADER = "\t".join(
    [
        "first author name",
        "journal",
        "year",
        "pubmedid",
        "species",
        "gene or protein name",
        "drug",
        "mutation",
        "confidence score",
        "MIC",
        "strain origin if available",
        "notes",
        "clinical_outcome",
        "species_synonyms",
        "ortho_homolog",
        "drug_usage",
        "host",
        "Strongest resistance evidence reported",
        "Strongest sensitivity evidence reported",
        "ortho_mut",
        "ortho_res",
        "mutation_type",
        "mutation_composition",
        "accession number for protein name",
        "source of accession number",
        "strain_ID",
        "curator",
        "ref_seq_uniprot_accession",
        "Verification",
        "ID",
    ]
)


def _row(**over) -> str:
    cells = dict.fromkeys(HEADER.split("\t"), "")
    cells.update(
        {
            "species": "Candida albicans",
            "gene or protein name": "Erg11",
            "drug": "Fluconazole",
            "mutation": "Y132F",
            "confidence score": "1.0",
            "mutation_type": "SNPs",
            "mutation_composition": "single",
            "pubmedid": "111",
            "MIC": "16 µg/mL",
            "strain_ID": "412",
            "ID": "rec1",
        }
    )
    cells.update(over)
    return "\t".join(cells[c] for c in HEADER.split("\t"))


@pytest.fixture
def fungamr_file(tmp_path: Path) -> Path:
    rows = [
        HEADER,
        _row(),  # 412, numeric MIC, strain id -> counts
        _row(**{"MIC": ">32 µg/mL", "strain_ID": "2307", "ID": "rec2"}),
        _row(
            **{
                "MIC": "Selection coefficient = -0.01",
                "strain_ID": "9999",
                "ID": "rec3",
            }
        ),
        _row(
            **{"MIC": "Not determined", "strain_ID": "8888", "ID": "rec4"}
        ),  # no number
        _row(**{"strain_ID": "nan", "ID": "rec5"}),  # numeric MIC, no strain id
        _row(**{"strain_ID": "ND", "ID": "rec6"}),  # placeholder token
        _row(**{"strain_ID": "Variable", "ID": "rec7"}),  # placeholder token
        _row(**{"strain_ID": "SC5314", "ID": "rec8"}),
        _row(**{"strain_ID": "SC5314 (RRMH2)", "ID": "rec9"}),
        _row(**{"strain_ID": "412, 2307", "MIC": "64 µg/mL", "ID": "rec10"}),
        _row(**{"strain_ID": "ATCC90029", "ID": "rec11"}),
        _row(**{"strain_ID": "19", "ID": "rec12"}),
        _row(**{"species": "Aspergillus fumigatus", "strain_ID": "77", "ID": "rec13"}),
        # serial-candidate shape: two MICs, same drug, one strain
        _row(**{"strain_ID": "AMS1", "MIC": "1 µg/mL", "ID": "rec14"}),
        _row(**{"strain_ID": "AMS1", "MIC": "8 µg/mL", "ID": "rec15"}),
    ]
    path = tmp_path / "fungamr_fixture.tsv"
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return path


def _ena_run(accession: str, strain: str, study: str = "PRJTEST") -> dict[str, str]:
    return {
        "run_accession": accession,
        "strain": strain,
        "study_accession": study,
        "scientific_name": "Candida albicans",
        "library_layout": "PAIRED",
        "read_count": "1000",
        "base_count": "300000",
        "instrument_platform": "ILLUMINA",
    }


@pytest.fixture
def ena_runs() -> list[dict[str, str]]:
    return [
        _ena_run("SRR001", "412", "PRJNA257929"),  # in ford set below
        _ena_run("SRR002", "2307", "PRJNA257929"),
        _ena_run("SRR003", "SC5314"),
        _ena_run("SRR010", "SC5314"),  # 2nd reference run: still not serial
        _ena_run("SRR004", "ATCC 90029"),  # fuzzy vs ATCC90029
        _ena_run("SRR005", "19"),  # ambiguous numeric
        _ena_run("SRR006", "AMS1"),
        _ena_run("SRR007", "AMS1"),  # second run -> serial shape
        _ena_run("SRR008", "ND"),  # placeholder in ENA too: never matched
    ]


class TestMicParsing:
    def test_any_number_counts_including_censored(self):
        assert has_numeric_mic("16 µg/mL")
        assert has_numeric_mic(">32 µg/mL")
        assert has_numeric_mic("1 µg/mL (in RPMI), 0.5 µg/mL (in AM3)")
        assert has_numeric_mic("Selection coefficient = -0.01")
        assert not has_numeric_mic("Not determined")
        assert not has_numeric_mic("nan")

    def test_parse_mic_extracts_value_censor_unit(self):
        parsed = parse_mic(">32 µg/mL")
        assert parsed["value"] == 32.0
        assert parsed["censor"] == ">"
        assert parsed["unit"] == "µg/mL"
        assert parsed["multi_value"] is False

    def test_parse_mic_flags_multi_value_and_unparseable(self):
        parsed = parse_mic("1 µg/mL (in RPMI), 0.5 µg/mL (in AM3)")
        assert parsed["multi_value"] is True
        assert parse_mic("Selection coefficient = -0.01")["value"] is None


class TestTokenRules:
    def test_split_and_key(self):
        assert split_strain_tokens("412, 2307") == ["412", "2307"]
        assert strain_key("ATCC90029") == strain_key("ATCC 90029") == "ATCC90029"
        assert strain_key("Ca10") == strain_key("CA10")

    def test_placeholders(self):
        for token in ("ND", "Variable", "Various", ".", "6 isolates", "Not indicated"):
            assert is_placeholder(token), token
        assert not is_placeholder("412")
        assert not is_placeholder("ATCC 90029")

    def test_sc5314_family(self):
        assert is_sc5314_family("SC5314")
        assert is_sc5314_family("SC5314 (RRMH2)")
        assert is_sc5314_family("SC5314 + Mutant allele")
        assert not is_sc5314_family("SC5320")

    def test_ambiguous_numeric(self):
        assert is_ambiguous_numeric("8")
        assert is_ambiguous_numeric("24")
        assert not is_ambiguous_numeric("412")
        assert not is_ambiguous_numeric("19A")


class TestSizing:
    def test_section_4a_counting_rules_on_fixture(self, fungamr_file):
        fung = load_fungamr_c_albicans(fungamr_file)
        assert fung["total_rows"] == 15
        # every row except "Not determined" carries a number somewhere
        assert fung["numeric_mic_rows"] == 14
        # minus strain_ID == "nan" (rec5); placeholders still count here,
        # exactly as in §4a's 6,031
        assert fung["numeric_mic_with_strain_rows"] == 13
        # C. albicans only: rec13 (A. fumigatus) excluded
        assert fung["c_albicans_rows"] == 12


class TestJoin:
    def test_classifications_and_serial_detection(self, fungamr_file, ena_runs):
        manifest, summary = build_manifest(
            fungamr_file, ena_runs, ford_runs={"SRR001", "SRR002", "SRR999"}
        )
        by_run = {r["run_accession"]: r for r in manifest}

        assert by_run["SRR001"]["classification"] == "ford_overlap"
        assert by_run["SRR002"]["classification"] == "ford_overlap"
        assert by_run["SRR003"]["classification"] == "reference_sc5314"
        assert "sc5314_reference_family_excluded" in by_run["SRR003"]["caution"]
        # many reference runs + many MICs must not read as a serial series
        assert by_run["SRR003"]["serial_series_candidate"] == "false"
        assert by_run["SRR010"]["classification"] == "reference_sc5314"
        assert by_run["SRR004"]["classification"] == "candidate_new"
        assert by_run["SRR004"]["fungamr_strain_tokens"] == "ATCC90029"
        assert by_run["SRR005"]["classification"] == "ambiguous_numeric_label"

        # placeholders are never matched, even if ENA carries the label
        assert "SRR008" not in by_run

        # comma-split: the grouped Perea-style row lands on both strains
        assert by_run["SRR001"]["mic_summary"].count("Fluconazole") == 1
        assert "64 µg/mL" in by_run["SRR001"]["mic_summary"]
        assert "rec10" in by_run["SRR001"]["fungamr_record_ids"].split(";")

        # serial candidate: AMS1 has 2 runs and 2 distinct fluconazole MICs
        assert by_run["SRR006"]["serial_series_candidate"] == "true"
        assert by_run["SRR007"]["serial_series_candidate"] == "true"
        assert summary["serial_series_candidates"] == ["AMS1"]

        # singletons are not serial candidates
        assert by_run["SRR004"]["serial_series_candidate"] == "false"
        assert summary["classification_key_counts"] == {
            "ambiguous_numeric_label": 1,
            "candidate_new": 2,
            "ford_overlap": 2,
            "reference_sc5314": 1,
        }

    def test_unmatched_strains_produce_no_rows(self, fungamr_file, ena_runs):
        manifest, _ = build_manifest(fungamr_file, ena_runs, ford_runs=set())
        assert {r["strain_key"] for r in manifest}.isdisjoint({"9999", "8888"})


@pytest.mark.skipif(
    not fungamr.cache_path().exists(), reason="full FungAMR file not present"
)
class TestAgainstRealRelease:
    """§4a figures measured against the pinned FungAMR release."""

    def test_sizing_reproduces_section_4a(self):
        fung = load_fungamr_c_albicans(fungamr.cache_path())
        assert fung["total_rows"] == 35_792
        assert fung["numeric_mic_rows"] == 31_300
        assert fung["numeric_mic_with_strain_rows"] == 6_031
        assert fung["c_albicans_rows"] == 1_093
        assert fung["c_albicans_raw_strain_ids"] == 290
        assert fung["c_albicans_pubmed_ids"] == 49

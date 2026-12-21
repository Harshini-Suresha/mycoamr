"""Join logic of the Bridge B input builder (no VCFs, no cohort data)."""

import math

import pytest

from examples.build_p_no_wt_input import (
    FRAMES,
    fluconazole_from_summary,
    join_rows,
    read_mic,
)


def test_fluconazole_summary_needs_exactly_one_value():
    assert fluconazole_from_summary("Fluconazole:2 µg/mL; Miconazole:0.06 µg/mL") == 2.0
    assert fluconazole_from_summary("Miconazole:0.5 µg/mL") is None
    assert fluconazole_from_summary("Fluconazole:2 µg/mL; Fluconazole:4 µg/mL") is None
    assert fluconazole_from_summary("Fluconazole:>256 µg/mL") is None


def _mic_table(path):
    path.write_text(
        "run_accession\tfluconazole_mic_ug_ml\tsurvey_frame\n"
        "R1\t2\tnational_survey\n"
        "R2\t256\tenriched\n"
        "R3\t\tnational_survey\n"
        "R4\t8\tnational_survey\n",
        encoding="utf-8",
    )
    return path


def _mic_detail(path):
    path.write_text(
        "run_accession\tfluconazole_mic_ug_ml\tmic_is_censored\n"
        "R2\t256\tabove_range\n",
        encoding="utf-8",
    )
    return path


def test_read_mic_joins_detail_and_prefers_censoring(tmp_path):
    mic = read_mic(_mic_table(tmp_path / "m.tsv"), _mic_detail(tmp_path / "d.tsv"))
    assert mic["R1"]["mic"] == 2.0
    assert mic["R2"]["censored"] == "above_range"
    assert mic["R3"]["mic"] is None
    assert mic["R1"]["frame"] == "national_survey"


def test_join_rows_excludes_and_names_every_gap(tmp_path):
    mic = read_mic(_mic_table(tmp_path / "m.tsv"), _mic_detail(tmp_path / "d.tsv"))
    metrics = [
        {"run": "R1", "p_no_wt": 0.4, "binary": 1, "af_sum": 0.5},
        {"run": "R2", "p_no_wt": 0.9, "binary": 2, "af_sum": 1.0},
        {"run": "R3", "p_no_wt": 0.1, "binary": 0, "af_sum": 0.0},
        {"run": "R4", "p_no_wt": None, "binary": 1, "af_sum": 0.3},
        {"run": "RX", "p_no_wt": 0.2, "binary": 1, "af_sum": 0.2},
    ]
    rows, excluded = join_rows(metrics, mic, frame="national_survey")
    assert [r["run"] for r in rows] == ["R1"]
    assert rows[0]["cohort"] == FRAMES["national_survey"]
    assert rows[0]["log2_mic"] == pytest.approx(1.0)
    reasons = dict(excluded)
    assert reasons["R4"] == "P(no WT) not assessed for every matched call"
    assert reasons["R3"] == "no positive fluconazole MIC"
    assert reasons["RX"] == "not in the MIC manifest"
    # R2 is outside the primary frame: filtered, not counted as an exclusion.
    assert "R2" not in reasons


def test_all_frame_keeps_enriched_and_censored_rows(tmp_path):
    mic = read_mic(_mic_table(tmp_path / "m.tsv"), _mic_detail(tmp_path / "d.tsv"))
    metrics = [
        {"run": "R1", "p_no_wt": 0.4, "binary": 1, "af_sum": 0.5},
        {"run": "R2", "p_no_wt": 0.9, "binary": 2, "af_sum": 1.0},
    ]
    rows, excluded = join_rows(metrics, mic, frame="all")
    assert [r["run"] for r in rows] == ["R1", "R2"]
    assert rows[1]["mic_censored"] == "above_range"
    assert rows[1]["log2_mic"] == math.log2(256)
    assert excluded == []


def test_join_rows_refuses_an_unknown_frame(tmp_path):
    with pytest.raises(ValueError, match="frame must be"):
        join_rows([], {}, frame="no-such-frame")


def test_refusal_writes_nothing(tmp_path):
    """An empty results dir exits non-zero and leaves no files behind."""
    from examples.build_p_no_wt_input import main

    empty = tmp_path / "vcf"
    empty.mkdir()
    manifest = _mic_table(tmp_path / "m.tsv")
    out = tmp_path / "out.tsv"
    calls = tmp_path / "calls.tsv"
    with pytest.raises(SystemExit):
        main(
            [
                "--results", str(empty),
                "--manifest", str(manifest),
                "--mic-table", str(tmp_path / "absent.tsv"),
                "--frame", "all",
                "--out", str(out),
                "--calls-out", str(calls),
            ]
        )
    assert not out.exists()
    assert not calls.exists()

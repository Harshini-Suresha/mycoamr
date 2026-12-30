"""The manuscript must cite the truth report that matches the shipped truth set.

Four truth reports sit in data/validation/ with different row counts. Three are
retained as history (ROADMAP.md says so explicitly): truth_report.json,
truth_report_expanded.json (14 labels) and truth_report_complete.json (six
labels). Only truth_set_report.json matches the current data/truth_set.tsv.

The manuscript cited the historical one, and so understated its own evidence as
"14 rows" while the shipped set evaluates 60. These tests make the staleness
detectable the next time the truth set grows, because nothing else catches it:
every report is valid output, just for a different input.
"""

from __future__ import annotations

import hashlib
import json
import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
TRUTH = ROOT / "data" / "truth_set.tsv"
CURRENT = ROOT / "data" / "validation" / "truth_set_report.json"
HISTORICAL = ("truth_report_complete.json", "truth_report_expanded.json")
TEX = ROOT / "manuscript" / "latex" / "main_original_paper.tex"


def test_the_current_report_matches_the_shipped_truth_set() -> None:
    """The identity that decides which report is current."""
    if not (TRUTH.exists() and CURRENT.exists()):
        pytest.skip("truth set or report absent")
    digest = hashlib.sha256(TRUTH.read_bytes()).hexdigest()
    assert json.loads(CURRENT.read_text())["provenance"]["truth_sha256"] == digest


def test_the_historical_reports_do_not_match_it() -> None:
    """If one of these starts matching, the naming has drifted again."""
    if not TRUTH.exists():
        pytest.skip("truth set absent")
    digest = hashlib.sha256(TRUTH.read_bytes()).hexdigest()
    for name in HISTORICAL:
        f = CURRENT.parent / name
        if not f.exists():
            continue
        got = json.loads(f.read_text()).get("provenance", {}).get("truth_sha256")
        assert got != digest, f"{name} now matches; which report is current?"


def test_the_manuscript_quotes_the_current_denominators() -> None:
    if not (TEX.exists() and CURRENT.exists()):
        pytest.skip("manuscript or report absent")
    d = json.loads(CURRENT.read_text())
    tex = TEX.read_text()
    assert str(d["rows"]) in tex, "row count not in the manuscript"
    assert str(d["evaluated"]) in tex, "evaluated count not in the manuscript"
    v = d["variant"]
    counts = f'{v["tp"]}/{v["fp"]}/{v["fn"]}/{v["tn"]}'
    assert counts in tex, f"variant counts {counts} not in the manuscript"


def test_the_manuscript_no_longer_claims_fourteen_rows() -> None:
    """The retracted wording, with its reason recorded."""
    if not TEX.exists():
        pytest.skip("manuscript absent")
    assert "complete truth\nset evaluates 14 rows" not in TEX.read_text()
    assert "truth set evaluates 14 rows" not in TEX.read_text()


def test_precision_and_recall_are_not_quoted_without_their_denominators() -> None:
    """0.917 and 0.846 rest on n=12 and n=13; the n must travel with them."""
    if not TEX.exists():
        pytest.skip("manuscript absent")
    tex = TEX.read_text()
    for value, n in (("0.917", "12"), ("0.846", "13")):
        if value in tex:
            window = tex[max(0, tex.index(value) - 200):tex.index(value) + 320]
            assert f"n = {n}" in window or f"n={n}" in window, (
                f"{value} quoted without n = {n}")

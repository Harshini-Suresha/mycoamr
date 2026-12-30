"""`mycoamr calibrate` output must be usable without retyping the number.

Before this, a user who calibrated their genome had to read the asymptote out
of the JSON themselves and pass it as --buffering-p-trans-unresolved, so the
path of least resistance was the conventional 0.5 the paper argues against.
"""

import json
import subprocess
import sys
from pathlib import Path

import pytest

from mycoamr.cli import _asymptote_from_calibration

REPO = Path(__file__).resolve().parents[1]
REAL = sorted((REPO / "data" / "v141" / "trans_prior").glob("*.json"))


@pytest.mark.skipif(not REAL, reason="no committed calibration outputs")
def test_reads_the_asymptote_from_a_real_calibration():
    payload = json.loads(REAL[0].read_text())
    expected = payload["fit"]["models"]["flat"]["p_trans"]
    assert _asymptote_from_calibration(REAL[0]) == pytest.approx(expected)


@pytest.mark.skipif(not REAL, reason="no committed calibration outputs")
def test_it_is_not_the_adjacent_site_value():
    # p_trans_adjacent is roughly half the asymptote; picking it would be a
    # quiet twofold error, so pin that they differ and we took the right one.
    payload = json.loads(REAL[0].read_text())
    adjacent = payload["p_trans_adjacent"]
    got = _asymptote_from_calibration(REAL[0])
    assert got != pytest.approx(adjacent)
    assert got > adjacent


def test_a_file_without_the_estimator_is_an_error(tmp_path):
    bad = tmp_path / "not_calibration.json"
    bad.write_text(json.dumps({"p_trans_adjacent": 0.04}))
    with pytest.raises(ValueError, match=r"no fit\.models\.flat\.p_trans"):
        _asymptote_from_calibration(bad)


def test_an_unreadable_file_is_an_error(tmp_path):
    with pytest.raises(ValueError, match="cannot read calibration"):
        _asymptote_from_calibration(tmp_path / "missing.json")


def test_a_non_probability_is_rejected(tmp_path):
    bad = tmp_path / "wild.json"
    bad.write_text(json.dumps({"fit": {"models": {"flat": {"p_trans": 1.7}}}}))
    with pytest.raises(ValueError, match="not a probability"):
        _asymptote_from_calibration(bad)


def test_the_two_ways_of_setting_the_prior_are_mutually_exclusive():
    # Otherwise "I calibrated and also passed a number" would silently pick one.
    out = subprocess.run(
        [sys.executable, "-m", "mycoamr.cli", "annotate",
         "--vcf", "x.vcf", "--species", "Candida albicans",
         "--buffering-p-trans-unresolved", "0.1",
         "--buffering-calibration", "c.json"],
        capture_output=True, text=True, cwd=REPO,
        env={"PYTHONPATH": str(REPO / "src"), "PATH": "/usr/bin:/bin"},
    )
    assert out.returncode != 0
    assert "not allowed with argument" in out.stderr

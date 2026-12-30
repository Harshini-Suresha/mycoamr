"""v1.42's scored result is fixed by its registration, so lock it in CI.

The point of a pre-registered endpoint is that nobody can quietly move the
number afterwards. This re-derives it from the committed measurement and
checks it against the thresholds in ANALYSIS_PLAN.md v1.42.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def test_v142_scores_as_registered(tmp_path):
    out = tmp_path / "score.json"
    proc = subprocess.run(
        [sys.executable, str(REPO / "examples/score_v142_trans.py"),
         "--out", str(out)],
        capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stderr
    r = json.loads(out.read_text())

    # The registered floor, and the registered thresholds.
    assert r["min_isolates"] == 2
    assert r["min_pairs"] == 100_000
    assert r["primary_ci_upper_below"] == 0.25
    assert r["secondary_window"] == [0.070, 0.130]

    assert r["evaluable"] is True
    assert r["isolates_meeting_pair_floor"] == 3
    assert r["ci95"][1] < 0.25
    assert 0.070 <= r["pooled_p_trans"] <= 0.130
    assert r["primary_met"] is True
    assert r["secondary_met"] is True
    assert r["verdict"] == "primary and secondary met"

    # Every isolate ran clean, and they are the registered accessions.
    assert [x["run"] for x in r["per_isolate"]] == [
        "SRR27719056", "SRR27719057", "SRR27719058"]
    assert all(not x["warnings"] for x in r["per_isolate"])


def test_v142_kernel_written_pair_fields_are_not_trusted():
    """The kernel's own resolved_pairs/meets_pair_floor fields are wrong.

    They were summed from a ``genomewide`` bin list that this invocation of
    ``mycoamr calibrate`` does not emit, so they read 0/false everywhere.
    This pins that they are still wrong in the committed files, so nobody
    later reads them as a floor failure.
    """
    for f in sorted((REPO / "data/v142/trans_prior").glob("*.json")):
        o = json.loads(f.read_text())
        assert o["resolved_pairs"] == 0
        assert o["meets_pair_floor"] is False
        assert o["n_resolved_pairs"] >= 100_000      # the real count

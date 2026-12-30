"""v1.41's scored result, locked in CI.

The secondary criterion FAILED. That is the whole reason to pin this: a
failed pre-registered criterion is the easiest thing in a project to let
drift into "approximately met" later, and the window was fixed before the
answer was known.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def test_v141_scores_as_registered(tmp_path):
    out = tmp_path / "score.json"
    proc = subprocess.run(
        [sys.executable, str(REPO / "examples/score_v141_trans.py"),
         "--out", str(out)],
        capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stderr
    r = json.loads(out.read_text())

    assert r["min_isolates"] == 8
    assert r["min_pairs"] == 100_000
    assert r["primary_ci_upper_below"] == 0.25
    assert r["secondary_window"] == [0.070, 0.130]
    assert r["loo_margin"] == 0.002

    assert r["evaluable"] is True
    assert r["isolates_meeting_pair_floor"] == 12

    # Primary met: 0.5 is wrong in C. tropicalis too.
    assert r["ci95"][1] < 0.25
    assert r["primary_met"] is True

    # Secondary FAILED: the value is species-specific, not transferable.
    assert not (0.070 <= r["pooled_p_trans"] <= 0.130)
    assert r["secondary_met"] is False
    assert r["pooled_p_trans"] > 0.130

    # Tertiary met in every isolate, far above the margin.
    assert r["loo_isolates_beating_margin"] == 12
    assert r["tertiary_met"] is True
    assert min(x["advantage"] for x in r["loo"]) > 0.002

    assert r["verdict"] == "primary met, secondary failed"


def test_the_two_arms_disagree_as_reported():
    """v1.42 lands inside the window and v1.41 outside it.

    That contrast is the finding -- same species replicates the value,
    a different species does not -- so it is pinned rather than left to
    prose that could be edited either way.
    """
    v141 = json.loads(
        (REPO / "data/validation/v141_trans_score.json").read_text())
    v142 = json.loads(
        (REPO / "data/validation/v142_trans_score.json").read_text())
    assert v141["secondary_met"] is False
    assert v142["secondary_met"] is True
    assert v141["primary_met"] and v142["primary_met"]
    assert v141["pooled_p_trans"] > v142["pooled_p_trans"]

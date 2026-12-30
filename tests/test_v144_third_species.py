"""v1.44: the third species is NOT EVALUABLE, and no value may be quoted.

The kernel completed cleanly and returned a trans measurement for each of the
three registered Pichia kudriavzevii isolates. None reaches the registered
floor of 100,000 read-resolved pairs, and the registration requires 2 of 3, so
the endpoint returns no measurement.

These tests exist because the tempting failure here is not a wrong number but
a quoted one: the JSONs contain values, and pooling the three isolates reaches
117,729 pairs, which would clear a floor that was written as per-isolate. Both
moves are blocked here.
"""

from __future__ import annotations

import json
import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
TRANS = ROOT / "data" / "v144" / "trans_prior"
PLAN = ROOT / "ANALYSIS_PLAN.md"

FLOOR = 100_000          # registered, per isolate
NEEDED = 2               # registered, of three
REGISTERED = ("SRR28254451", "SRR28254452", "SRR28254453")


def _counts() -> dict[str, int]:
    if not TRANS.exists():
        pytest.skip("v1.44 artefacts absent")
    return {
        f.stem: json.loads(f.read_text())["n_resolved_pairs"]
        for f in sorted(TRANS.glob("*.json"))
    }


def test_the_registered_cohort_ran_in_full() -> None:
    assert tuple(sorted(_counts())) == REGISTERED


def test_no_isolate_reaches_the_floor() -> None:
    counts = _counts()
    assert all(n < FLOOR for n in counts.values()), counts
    assert sum(1 for n in counts.values() if n >= FLOOR) < NEEDED


def test_pooling_is_not_a_route_past_a_per_isolate_floor() -> None:
    """117,729 pooled clears 100,000; the floor is per isolate and stays so."""
    counts = _counts()
    assert sum(counts.values()) > FLOOR          # the temptation is real
    assert max(counts.values()) < FLOOR          # and it is still not met


def test_the_plan_records_it_as_not_evaluable() -> None:
    if not PLAN.exists():
        pytest.skip("plan absent")
    section = PLAN.read_text().split("### v1.44 — result", 1)
    assert len(section) == 2, "v1.44 result not recorded"
    body = section[1][:3000]
    assert "NOT EVALUABLE" in body
    for acc, n in (("SRR28254451", "61,382"), ("SRR28254452", "32,575"),
                   ("SRR28254453", "23,772")):
        assert acc in body and n in body, acc


def test_no_trans_value_from_this_endpoint_reaches_the_manuscript() -> None:
    """A below-floor measurement must not appear as a number in the paper."""
    vals = set()
    if not TRANS.exists():
        pytest.skip("v1.44 artefacts absent")
    for f in TRANS.glob("*.json"):
        d = json.loads(f.read_text())
        v = d.get("p_trans_adjacent")
        if v is not None:
            vals.add(f"{v:.4f}")
    for doc in (ROOT / "manuscript" / "bioinformatics_original_paper.md",
                ROOT / "manuscript" / "latex" / "main_original_paper.tex"):
        if not doc.exists():
            continue
        text = doc.read_text()
        leaked = sorted(v for v in vals if v in text)
        assert not leaked, f"{doc.name} quotes a below-floor v1.44 value: {leaked}"

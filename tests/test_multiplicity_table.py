"""The multiplicity table must track ANALYSIS_PLAN.md, not drift from it."""

import csv
from pathlib import Path

from examples.multiplicity_table import PLAN, plan_sections

REPO = Path(__file__).resolve().parents[1]
TABLE = REPO / "data/validation/multiplicity_table.tsv"

#: Pinned at introduction (2026-12-20, plan v1.19), then updated with
#: v1.21's telomere-proximal section (2026-12-21), v1.22's dominance-class
#: section (2026-12-23) v1.23's discordance-selected cohort (2026-12-24) and v1.24's
#: CHIF-NET allele-dosage section (2026-12-24) and v1.35's LOH mean
#: tract length and v1.36's orthogonal-caller sections (2026-12-26), and
#: v1.39's posterior-information and v1.40's AF-rule sections
#: (2026-12-28), and v1.41's, v1.42's, v1.43's and v1.44's trans-asymptote replication
#: sections (2026-12-31), which form one Holm-corrected family.
#: Amendment sections carry no new thresholds and no verdicts.
#: A new test-bearing plan section must update this count AND regenerate the
#: table, in the same change.
EXPECTED_TEST_SECTIONS = 61


def test_table_matches_programmatic_count_from_the_plan():
    rows = plan_sections(PLAN)
    assert len(rows) == EXPECTED_TEST_SECTIONS
    committed = list(csv.DictReader(TABLE.open(encoding="utf-8"), delimiter="\t"))
    assert len(committed) == len(rows)
    assert [r["plan_section"] for r in committed] == [r["plan_section"] for r in rows]


def test_every_family_states_its_correction():
    for row in plan_sections(PLAN):
        assert row["family"] and row["correction"]
        assert row["correction"] != "see plan section"


def test_bridge_b_is_a_named_family():
    rows = plan_sections(PLAN)
    bridge_b = [r for r in rows if r["plan_version"] == "v1.18"]
    assert len(bridge_b) == 1
    assert "Holm" in bridge_b[0]["correction"]

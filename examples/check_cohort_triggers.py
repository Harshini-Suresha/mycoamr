"""Report whether a registered trigger cohort has become available.

The standing registration in `ANALYSIS_PLAN.md` names the cohorts whose
release would let the carrier-stratified MIC test be applied to data this
project does not have today. This script answers one question about each:
**are there runs in the archive yet?**

It exists because the alternative is remembering to check by hand, and a
registration whose trigger is a memory is not a registration.

It deliberately does very little. It does **not** download reads, call
variants, compute zygosity, fit anything, or score. It cannot change a
verdict, and it carries no threshold, because every floor that matters is
fixed in the plan and is not a function of what the archive holds. A
release is news; it is not a result.

Usage::

    python -m examples.check_cohort_triggers
    python examples/check_cohort_triggers.py --json out.json
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

# Registered in ANALYSIS_PLAN.md, "Standing registration". The note is the
# reason the accession is named, not a judgement on what it will contain.
TRIGGERS: dict[str, str] = {
    "PRJNA1452242": (
        "CHIF-NET 2022-23, 604 C. tropicalis with azole MICs; the single "
        "best candidate any screen has found"
    ),
    "PRJNA1427196": (
        "12 lab-evolved C. albicans; below the stratum floor regardless, "
        "kept because release would still be informative about the deposit"
    ),
}

ENA_FILEREPORT = (
    "https://www.ebi.ac.uk/ena/portal/api/filereport"
    "?accession={acc}&result=read_run&fields=run_accession"
)

# Generic, per this project's rule that external requests never carry the
# user's identity.
USER_AGENT = "mycoamr-research/1.0"


def ena_run_count(accession: str, timeout: int = 90) -> tuple[int | None, str]:
    """Return (number of runs, note) for an accession, or (None, reason).

    A zero count and a failed query are different things and are never
    collapsed: "still embargoed" and "we could not ask" must not be
    confused, because only the first is evidence.
    """
    url = ENA_FILEREPORT.format(acc=accession)
    try:
        completed = subprocess.run(
            ["curl", "-sS", "-A", USER_AGENT, "--max-time", str(timeout), url],
            capture_output=True,
            text=True,
            check=False,
        )
    except OSError as err:  # curl missing, or not executable
        return None, f"could not run curl: {err}"
    if completed.returncode != 0:
        return None, f"curl rc={completed.returncode}: {completed.stderr.strip()[:200]}"
    lines = [ln for ln in completed.stdout.splitlines() if ln.strip()]
    if not lines:
        return None, "empty response from ENA"
    # First line is the header row; the rest are runs.
    return len(lines) - 1, "ok"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--json", type=Path, default=None, help="also write the report here"
    )
    args = parser.parse_args()

    report: dict[str, object] = {
        "checked_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "scored": False,
        "triggers": {},
    }
    triggers: dict[str, object] = report["triggers"]  # type: ignore[assignment]

    released = []
    for accession, why in TRIGGERS.items():
        count, note = ena_run_count(accession)
        triggers[accession] = {"runs": count, "note": note, "why_registered": why}
        if count is None:
            state = f"UNKNOWN ({note})"
        elif count == 0:
            state = "still embargoed (0 runs)"
        else:
            state = f"RELEASED: {count} runs"
            released.append(accession)
        print(f"{accession:<16} {state}")
        print(f"{'':<16} {why}")
        time.sleep(2)

    if released:
        print(
            "\nAt least one trigger has released. The plan's criteria 1-4 now "
            "apply to it, and the stratum floor in criterion 5 applies after "
            "calling. Nothing here has been scored, and no floor has moved."
        )
    else:
        print("\nNo trigger has released. Nothing to do, which is the expected outcome.")

    if args.json is not None:
        args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(f"wrote {args.json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

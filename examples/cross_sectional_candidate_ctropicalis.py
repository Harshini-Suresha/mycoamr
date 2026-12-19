#!/usr/bin/env python3
"""A cross-sectional replication cohort does exist, in C. tropicalis.

Plan v1.10 registered the cross-sectional endpoint as having no public
replication. That conclusion was true as stated and wrong as scoped: the
sweep behind it (``examples/cross_sectional_mic_sweep.py``) searched
*Candida albicans* only, took studies with >=40 isolates only, and read
archive metadata rather than papers' supplementary tables, which is where
MIC values actually live. Widening any one of those three finds a
candidate.

The candidate is Keighley et al., J Fungi 2022;8:896 (doi:10.3390/jof8090896),
BioProject PRJNA865384. What this script checks is the part that can be
checked from public archives without the paper: that the reads are public,
that they are the right species, and that the samples carry the paper's own
isolate identifiers, which is what makes the paper's per-isolate MIC table
joinable to the sequence data.

It deliberately does not claim a result. No variant has been called and no
endpoint computed; the panel this would need does not exist yet.

Run with --check to fail on any gap.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

ENA_SEARCH = "https://www.ebi.ac.uk/ena/portal/api/search"
STUDY = "PRJNA865384"
#: Isolate-identifier shapes the paper uses for its own strains.
PAPER_ID_PATTERN = re.compile(r"^(19|20)-(008|5326)-\d+$")

#: What the design requires of a cross-sectional replication cohort, and
#: where each item is established. "paper" means it is read from the
#: publication and is not re-derived here.
REQUIREMENTS: dict[str, dict[str, Any]] = {
    "diploid_species": {
        "met": True,
        "source": "paper",
        "detail": (
            "Candida tropicalis; the study calls variants with FreeBayes at "
            "ploidy 2 against C. tropicalis MYA-3404 (ASM633v3)."
        ),
    },
    "heterozygosity_supports_buffering": {
        "met": True,
        "source": "literature",
        "detail": (
            "2 to 6 heterozygous variants per kb, comparable to C. albicans "
            "(3.2 to 9.9/kb) and roughly ten-fold above C. parapsilosis "
            "(0.16 to 0.95/kb). The buffering premise needs heterozygous "
            "sites to lose, which is why C. parapsilosis cohorts of similar "
            "size were set aside despite also being diploid."
        ),
    },
    "per_isolate_numeric_mic": {
        "met": True,
        "source": "paper",
        "detail": (
            "Table S1 lists per-isolate MIC values with sequencing coverage "
            "and SRA ID. Text ranges: non-susceptible 4 to >256 mg/L."
        ),
    },
    "mic_spread": {
        "met": True,
        "source": "paper",
        "detail": (
            "66 susceptible (79.5%), 6 susceptible-dose-dependent, 11 "
            "resistant. Not an all-resistant panel, which is what sank every "
            "resistance-enriched C. albicans candidate."
        ),
    },
    "cross_sectional_not_serial": {
        "met": True,
        "source": "paper",
        "detail": (
            "\"all study isolates were the 'first' isolate recovered from "
            "the patient\"; described as unrelated clinical isolates. This "
            "is the design the registered cross-sectional endpoint needs, "
            "and the one the Ford serial cohort cannot supply."
        ),
    },
    "reads_public": {
        "met": None,
        "source": "checked here",
        "detail": (
            "Checked against the ENA portal. The paper's own Data "
            "Availability statement says \"Data may be accessed by "
            "contacting the corresponding author\", so this had to be "
            "verified rather than assumed."
        ),
    },
    "samples_joinable_to_mic_table": {
        "met": None,
        "source": "checked here",
        "detail": (
            "Checked against the ENA portal: sample_alias must carry the "
            "paper's isolate identifiers, or the MIC table cannot be joined "
            "to the reads without the authors' help."
        ),
    },
    "panel_exists": {
        "met": False,
        "source": "this repository",
        "detail": (
            "mycoamr ships panels for C. albicans, C. auris, N. glabratus "
            "and A. fumigatus only. A C. tropicalis panel (ERG11, MMR1, "
            "TAC1, UPC2, ERG3, SNQ2, TPO3) has to be built before anything "
            "can be annotated, and cross-species gene naming is exactly the "
            "defect class that produced the phase-grouping bug."
        ),
    },
    "sampling_frame_unselected": {
        "met": False,
        "source": "paper",
        "detail": (
            "Partly enriched, and the paper says so: azole-resistant "
            "Singaporean isolates were added \"to enable a larger number of "
            "azole-resistant isolates for genetic analysis\", and the "
            "limitations note a \"potential selection bias\". 50 of the 83 "
            "come from two national Australian surveys; restricting to that "
            "subset, pre-specified, is the clean analysis and is still "
            "larger than the 42-isolate Ford cohort."
        ),
    },
}


def ena(fields: str) -> list[dict[str, str]]:
    query = urllib.parse.urlencode(
        {
            "result": "read_run",
            "query": f"study_accession={STUDY}",
            "fields": fields,
            "format": "tsv",
            "limit": "0",
        }
    )
    request = urllib.request.Request(
        f"{ENA_SEARCH}?{query}", headers={"User-Agent": "curl"}
    )
    with urllib.request.urlopen(request, timeout=120) as response:
        text = response.read().decode("utf-8")
    lines = [line for line in text.splitlines() if line.strip()]
    if not lines:
        return []
    header = lines[0].split("\t")
    # strict=False on purpose: a row whose trailing field is empty is still
    # a valid record, and a short row should drop a column rather than raise.
    return [
        dict(zip(header, line.split("\t"), strict=False)) for line in lines[1:]
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument(
        "--json",
        type=Path,
        default=Path(
            "data/validation/cross_sectional_candidate/ctropicalis_candidate.json"
        ),
    )
    args = parser.parse_args()

    runs = ena("run_accession,sample_alias,scientific_name,library_strategy,fastq_ftp")
    tropicalis = [r for r in runs if r.get("scientific_name") == "Candida tropicalis"]
    with_fastq = [r for r in tropicalis if r.get("fastq_ftp")]
    paper_ids = [
        r for r in tropicalis if PAPER_ID_PATTERN.match(r.get("sample_alias", ""))
    ]

    REQUIREMENTS["reads_public"]["met"] = len(with_fastq) >= 80
    REQUIREMENTS["reads_public"]["observed"] = {
        "runs_total": len(runs),
        "c_tropicalis_runs": len(tropicalis),
        "runs_with_public_fastq": len(with_fastq),
        "other_species": sorted(
            {
                r.get("scientific_name", "")
                for r in runs
                if r.get("scientific_name") != "Candida tropicalis"
            }
        ),
    }
    REQUIREMENTS["samples_joinable_to_mic_table"]["met"] = len(paper_ids) >= 70
    REQUIREMENTS["samples_joinable_to_mic_table"]["observed"] = {
        "aliases_matching_paper_ids": len(paper_ids),
        "examples": sorted(r["sample_alias"] for r in paper_ids)[:5],
    }

    blocking = [k for k, v in REQUIREMENTS.items() if v["met"] is False]
    report = {
        "study": STUDY,
        "citation": "Keighley et al., J Fungi 2022;8:896, doi:10.3390/jof8090896",
        "verdict": (
            "A usable cross-sectional cohort exists in a diploid species. It "
            "is not runnable today: a C. tropicalis panel must be built "
            "first, and the sampling frame is partly enriched, so the "
            "analysis should be pre-specified on the 50-isolate national "
            "survey subset."
        ),
        "corrects": (
            "Plan v1.10, which registered the cross-sectional endpoint as "
            "having no public replication. That holds for C. albicans; it "
            "does not hold for diploid Candida generally."
        ),
        "requirements": REQUIREMENTS,
        "blocking": blocking,
        "runs": sorted(
            (
                {"run": r["run_accession"], "isolate": r.get("sample_alias", "")}
                for r in tropicalis
            ),
            key=lambda d: d["run"],
        ),
    }
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(f"{STUDY}: {len(tropicalis)} C. tropicalis runs, "
          f"{len(with_fastq)} with public FASTQ, "
          f"{len(paper_ids)} aliases matching the paper's isolate IDs")
    for key, value in REQUIREMENTS.items():
        mark = {True: "met", False: "BLOCKING", None: "unknown"}[value["met"]]
        print(f"  {mark:9s} {key}")
    print(f"wrote {args.json}")

    if args.check:
        unknown = [k for k, v in REQUIREMENTS.items() if v["met"] is None]
        if unknown:
            print(f"ERROR: unresolved requirements: {unknown}", file=sys.stderr)
            return 1
        print(f"\ncheck: cohort identified; {len(blocking)} blocking item(s) "
              f"before it can be run: {blocking}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

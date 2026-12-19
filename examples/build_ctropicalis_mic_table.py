"""Extract the Keighley 2022 isolate->MIC table and join it to ENA runs.

Inputs, both external and neither redistributed by this repository:

- ``Supplementary_Tables.xlsx`` from
  https://www.mdpi.com/article/10.3390/jof8090896/s1 (MDPI, CC BY 4.0), whose
  ``Table S1`` sheet carries one row per isolate with its fluconazole MIC,
  sequencing coverage, jurisdiction, year of isolation and BioSample.
- ENA's ``filereport`` for BioProject PRJNA865384, for the run accessions.

The join is on BioSample, not on ``sample_alias``. The candidate check
(``cross_sectional_candidate_ctropicalis.py``) reports 77 of 86 aliases
carrying the paper's isolate identifiers, which was enough to establish that
the cohort was joinable at all. It is not the best join available: Table S1's
"SRA Accession" column holds ``SAMN…`` BioSample accessions, and those match
ENA's ``sample_accession`` for all 83 *C. tropicalis* runs. Three further
runs in the BioProject are *C. albicans* and are dropped on
``scientific_name``.

**The sampling frame is the hard part, and it is why this script emits a
``survey_frame`` column rather than a boolean.** ANALYSIS_PLAN.md v1.13
pre-specifies the primary analysis on "the 50 isolates from the two national
Australian surveys". Table S1 has no column naming the survey an isolate came
from -- only its jurisdiction and year -- so that exact set of 50 cannot be
recovered from the public record. See data/validation/ANALYSIS_DEVIATIONS.md,
entry of 2026-12-19, for the year-based reconstruction used instead and for
why it yields 52 rather than 50.

Two files are written from the one extraction, so they cannot drift: the MIC
table above, and the cohort manifest ``mycoamr.cohort`` loads. The manifest's
``patient`` column carries the isolate identifier, one isolate per patient --
"all study isolates were the 'first' isolate recovered from the patient", so
every cluster is a singleton. That is what makes the design cross-sectional
and it is also what the isolate-cluster bootstrap resamples.

Usage:
    python examples/build_ctropicalis_mic_table.py \\
        --xlsx /path/to/Supplementary_Tables.xlsx \\
        --out data/keighley2022_ctropicalis_mic.tsv
"""

from __future__ import annotations

import argparse
import csv
import io
import sys
import urllib.parse
import urllib.request
from dataclasses import dataclass, fields
from pathlib import Path

ENA_PORTAL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
BIOPROJECT = "PRJNA865384"
SPECIES = "Candida tropicalis"

PAPER = "Keighley et al. 2022, J Fungi 8:896, doi:10.3390/jof8090896"

#: Years covered by the two national Australian surveys, as reconstructed
#: from the paper's own citations: the Australian Candidaemia Study of
#: 2001-2004 (Chen et al. 2006) and the 2014-2015 survey (Chapman et al.
#: 2017, the paper's reference [4]). See ANALYSIS_DEVIATIONS.md.
SURVEY_YEARS = frozenset({2001, 2002, 2003, 2004, 2014, 2015})

#: Column indices in the ``Table S1`` sheet, which carries three header rows
#: above the column names. Read positionally and then checked against the
#: header text, so a reordered sheet fails loudly instead of silently
#: shifting a MIC into the coverage column.
HEADER_ROW = 3
FIRST_DATA_ROW = 4
EXPECTED_HEADERS = {
    0: "Isolate ID",
    1: "Country/Jurisdiction",
    2: "Year of isolation",
    3: "Fluconazole",
    12: "Coverage",
    22: "SRA Accession",
}


@dataclass(frozen=True)
class Row:
    isolate_id: str
    run_accession: str
    biosample: str
    fluconazole_mic_ug_ml: str
    mic_is_censored: str
    jurisdiction: str
    year: str
    paper_coverage_x: str
    survey_frame: str
    read_count: str
    fastq_bytes: str


def _norm(value: object) -> str:
    return "" if value is None else str(value).strip()


def read_table_s1(path: Path) -> list[dict[str, str]]:
    """The isolate rows of the ``Table S1`` sheet."""
    try:
        from openpyxl import load_workbook
    except ImportError:  # pragma: no cover - environment problem, not logic
        raise SystemExit("openpyxl is required: pip install openpyxl") from None

    book = load_workbook(path, read_only=True, data_only=True)
    if "Table S1" not in book.sheetnames:
        raise SystemExit(f"{path} has no 'Table S1' sheet: {book.sheetnames}")
    rows = list(book["Table S1"].iter_rows(values_only=True))

    header = rows[HEADER_ROW]
    for index, expected in EXPECTED_HEADERS.items():
        found = _norm(header[index])
        if found.rstrip() != expected:
            raise SystemExit(
                f"Table S1 column {index} reads {found!r}, expected {expected!r}; "
                "the sheet's layout has changed and the positional read is no "
                "longer safe"
            )

    out: list[dict[str, str]] = []
    for row in rows[FIRST_DATA_ROW:]:
        isolate = _norm(row[0])
        # The sheet's last row is a footnote on in-house MLST allele numbers.
        if not isolate or isolate.startswith("*"):
            continue
        out.append(
            {
                "isolate_id": isolate,
                "jurisdiction": _norm(row[1]),
                "year": _norm(row[2]),
                "fluconazole": _norm(row[3]),
                "coverage": _norm(row[12]),
                "biosample": _norm(row[22]),
            }
        )
    return out


def fetch_ena_runs() -> list[dict[str, str]]:
    """The *C. tropicalis* runs of the BioProject, from ENA's portal."""
    query = urllib.parse.urlencode(
        {
            "accession": BIOPROJECT,
            "result": "read_run",
            "fields": ",".join(
                (
                    "run_accession",
                    "sample_accession",
                    "sample_alias",
                    "scientific_name",
                    "read_count",
                    "fastq_bytes",
                )
            ),
            "format": "tsv",
        }
    )
    with urllib.request.urlopen(f"{ENA_PORTAL}?{query}", timeout=120) as resp:
        text = resp.read().decode("utf-8")
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    return [r for r in reader if (r.get("scientific_name") or "").strip() == SPECIES]


def parse_mic(raw: str) -> tuple[str, str]:
    """Split a Sensititre MIC into a number and whether it was off-scale.

    Returns the numeric value and ``"censored"`` when the reading was
    reported as above or below the dilution range. ``>256`` is kept at 256
    rather than extrapolated: the plate cannot distinguish 256 from 2048, and
    the registered endpoint is a rank correlation, where the tie is honest
    and an invented 512 is not.

    >>> parse_mic("2")
    ('2', '')
    >>> parse_mic(">256")
    ('256', 'above_range')
    >>> parse_mic("<0.06")
    ('0.06', 'below_range')
    """
    raw = raw.strip()
    if not raw:
        return "", ""
    if raw.startswith(">"):
        return raw[1:].strip(), "above_range"
    if raw.startswith("<"):
        return raw[1:].strip(), "below_range"
    return raw, ""


def survey_frame(jurisdiction: str, year: str) -> str:
    """Which sampling frame an isolate belongs to.

    Three values, and the distinction between them is the whole reason the
    primary analysis is restricted:

    ``national_survey``
        Australian, isolated in a year covered by one of the two national
        surveys. The pre-registered primary frame, reconstructed by year
        because Table S1 does not name the survey.
    ``australia_other``
        Australian, outside those years. The paper's "22 additional isolates
        from Australia spanning 2010-2021".
    ``enriched``
        Singapore (added by the authors to raise the count of azole-resistant
        isolates, which is the selection bias their limitations concede) and
        the ATCC reference strain.
    """
    if not jurisdiction.startswith("Australia"):
        return "enriched"
    try:
        numeric = int(year)
    except ValueError:
        return "enriched"
    return "national_survey" if numeric in SURVEY_YEARS else "australia_other"


def build(xlsx: Path) -> tuple[list[Row], list[str]]:
    isolates = read_table_s1(xlsx)
    runs = fetch_ena_runs()
    by_biosample = {r["sample_accession"]: r for r in runs}

    rows: list[Row] = []
    notes: list[str] = []
    for rec in isolates:
        run = by_biosample.get(rec["biosample"])
        if run is None:
            notes.append(f"no ENA run for {rec['isolate_id']} ({rec['biosample']})")
            continue
        mic, censored = parse_mic(rec["fluconazole"])
        if not mic:
            notes.append(f"no fluconazole MIC for {rec['isolate_id']}")
        rows.append(
            Row(
                isolate_id=rec["isolate_id"],
                run_accession=run["run_accession"],
                biosample=rec["biosample"],
                fluconazole_mic_ug_ml=mic,
                mic_is_censored=censored,
                jurisdiction=rec["jurisdiction"],
                year=rec["year"],
                paper_coverage_x=f"{float(rec['coverage']):.2f}"
                if rec["coverage"]
                else "",
                survey_frame=survey_frame(rec["jurisdiction"], rec["year"]),
                read_count=run.get("read_count", ""),
                fastq_bytes=run.get("fastq_bytes", ""),
            )
        )

    matched = {r.biosample for r in rows}
    for run in runs:
        if run["sample_accession"] not in matched:
            notes.append(
                f"ENA run {run['run_accession']} ({run['sample_alias']}) "
                "has no Table S1 row"
            )
    rows.sort(key=lambda r: r.isolate_id)
    return rows, notes


def write(rows: list[Row], out: Path) -> None:
    names = [f.name for f in fields(Row)]
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(names)
        for row in rows:
            writer.writerow([getattr(row, n) for n in names])


#: Columns ``mycoamr.cohort.manifest`` requires, plus what the report shows.
MANIFEST_FIELDS = (
    "run_accession",
    "isolate",
    "patient",
    "fluconazole_mic_ug_ml",
    "mic_source",
    "survey_frame",
    "jurisdiction",
    "year",
    "caution",
    "library_layout",
)


def write_manifest(rows: list[Row], out: Path) -> None:
    """The cohort manifest, in the format ``python -m mycoamr.cohort`` reads."""
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(MANIFEST_FIELDS)
        for row in rows:
            writer.writerow(
                (
                    row.run_accession,
                    row.isolate_id,
                    # One isolate per patient: this cohort is cross-sectional,
                    # so there is no within-patient series to group.
                    row.isolate_id,
                    row.fluconazole_mic_ug_ml,
                    "Keighley 2022 Table S1 (doi:10.3390/jof8090896)",
                    row.survey_frame,
                    row.jurisdiction,
                    row.year,
                    "MIC reported off-scale; held at the plate limit"
                    if row.mic_is_censored
                    else "",
                    "PAIRED",
                )
            )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xlsx", type=Path, required=True)
    parser.add_argument(
        "--out", type=Path, default=Path("data/keighley2022_ctropicalis_mic.tsv")
    )
    parser.add_argument(
        "--manifest", type=Path, default=Path("data/keighley2022_cohort.tsv")
    )
    args = parser.parse_args(argv)

    rows, notes = build(args.xlsx)
    write(rows, args.out)
    write_manifest(rows, args.manifest)

    frames: dict[str, int] = {}
    for row in rows:
        frames[row.survey_frame] = frames.get(row.survey_frame, 0) + 1
    print(f"{len(rows)} isolates joined to ENA runs -> {args.out}")
    print(f"cohort manifest -> {args.manifest}")
    for frame in sorted(frames):
        print(f"  {frame:17s} {frames[frame]}")
    print(f"  with a numeric MIC: {sum(1 for r in rows if r.fluconazole_mic_ug_ml)}")
    print(f"  censored readings:  {sum(1 for r in rows if r.mic_is_censored)}")
    for note in notes:
        print(f"  note: {note}")
    print(f"source: {PAPER}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

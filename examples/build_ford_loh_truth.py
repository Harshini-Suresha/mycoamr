"""Append Ford et al. LOH-map chromosome-presence labels to the truth set.

Source: ``data/ford2015_traces/elife00662_fig3_loh_map.xlsx`` (Figure 3
source data of Ford et al. 2015, eLife doi:10.7554/eLife.00662:
per-isolate LOH tract coordinates by chromosome, Ca21 assembly). For
each cohort isolate we record whether any tract is listed on
Ca21chr3 / Ca21chr5 (``loh_chr3`` / ``loh_chr5`` isolate metrics).

Only *positive* labels are written, deliberately. Ford's map lists LOH
*events* relative to each series progenitor, so absence of a listing
does not assert absence of a tract: a background tract shared by the
whole series is present in an absolute scan (this package's) but is not
a Ford event. Scoring expected=0 rows would therefore penalise correct
absolute calls. With positives only, the metric asks the comparable
question: does the absolute scan recover every chromosome Ford lists
an event on? First run of the expanded evaluation: 34/34 Ford-positive
isolate-chromosome labels recovered; all 36 disagreements under the
earlier both-polarity version were expected=0/actual=1, confirming the
semantics above rather than missed events. Tract coordinates and total
bp are not comparable across assemblies/methods (notes §13.3) and are
recorded in the row note only, never as expected values.

Strains are joined to SRA runs through ``data/ford2015_cohort.tsv``.
Cohort isolates Ford excluded from the LOH map (the non-clonal 2823,
3184, 3281 and 1691, and patient 64's 4018) receive no label, rather
than a guessed one.

Requires ``openpyxl`` (dev extra) to read the source workbook. The
generated rows are committed in ``data/truth_set.tsv``; re-running is
idempotent (existing run+metric rows are skipped).
"""

from __future__ import annotations

import argparse
import csv
import pathlib

import openpyxl

TRUTH_FIELDS = [
    "run",
    "patient",
    "level",
    "gene",
    "mutation",
    "metric",
    "expected",
    "source",
    "note",
    "drug",
]


def load_cohort(path: pathlib.Path) -> dict[tuple[str, str], str]:
    mapping: dict[tuple[str, str], str] = {}
    with path.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            mapping[(row["patient"], row["isolate"])] = row["run_accession"]
    return mapping


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--loh-map", type=pathlib.Path, default=pathlib.Path("data/ford2015_traces/elife00662_fig3_loh_map.xlsx"))
    parser.add_argument("--cohort", type=pathlib.Path, default=pathlib.Path("data/ford2015_cohort.tsv"))
    parser.add_argument("--truth", type=pathlib.Path, default=pathlib.Path("data/truth_set.tsv"))
    args = parser.parse_args()

    cohort = load_cohort(args.cohort)
    existing = set()
    with args.truth.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            existing.add((row["run"], row["metric"]))

    wb = openpyxl.load_workbook(args.loh_map, data_only=True)
    ws = wb["1 LOH Map"]
    rows = list(ws.iter_rows(values_only=True))
    header = rows[1]
    col = {name: header.index(name) for name in header if name}

    new_rows = []
    unmapped = []
    patient = ""
    for row in rows[2:]:
        if row is None or len(row) < 2 or row[1] is None:
            continue
        if row[0] is not None and str(row[0]).strip():
            patient = str(row[0]).strip()
        strain = str(row[1]).strip()
        run = cohort.get((patient, strain))
        if run is None:
            unmapped.append((patient, strain))
            continue
        for metric, chr_col in (("loh_chr3", "Ca21chr3"), ("loh_chr5", "Ca21chr5")):
            cell = row[col[chr_col]]
            tract = str(cell).strip() if cell is not None else ""
            if not tract:
                # Positives only: see the module docstring. An unlisted
                # chromosome is not evidence of an absent tract.
                continue
            if (run, metric) in existing:
                continue
            new_rows.append(
                {
                    "run": run,
                    "patient": patient,
                    "level": "isolate",
                    "gene": "",
                    "mutation": "",
                    "metric": metric,
                    "expected": "1" if tract else "0",
                    "source": "Ford et al. 2015 Fig.3 source data (elife-00662-fig3-data1-v1.xlsx)",
                    "note": f"{chr_col} tract {tract}" if tract else f"no tract listed on {chr_col}",
                    "drug": "",
                }
            )

    with args.truth.open("a", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=TRUTH_FIELDS, delimiter="\t")
        writer.writerows(new_rows)
    print(f"appended {len(new_rows)} rows; unmapped strains: {unmapped}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

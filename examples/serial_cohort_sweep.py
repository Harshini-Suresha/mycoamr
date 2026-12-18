"""Can the serial cohort be grown from public data? Reproducer for v1.9.

Registered under ``ANALYSIS_PLAN.md`` v1.9 (2026-12-18). This script does not
test any endpoint. It answers one question: does the public archive hold
further *C. albicans* serial isolate sets that could extend the 12-series
cohort?

The earlier join (``examples/build_fungamr_ena_cohort.py``) matched FungAMR
strain identifiers against ENA's ``strain`` and ``sample_alias`` fields. That
finds a series only when someone wrote the strain names consistently in both
places, and it returned zero serial candidates from 1,265 rows. This script
searches on *structure* instead -- a serial set is several runs from one
subject at different collection dates -- which needs none of the names to
agree.

What it found on 2026-12-18 is recorded in the plan: 1,950 runs over 165
studies, 46 studies with more than one collection date, and one large serial
cohort (PRJNA926612) that is unusable because its fluconazole MICs do not
vary. The conclusion is a ceiling, not a cohort: see v1.9.

Usage::

    python examples/serial_cohort_sweep.py --fetch --out data/validation/serial_cohort_sweep
    python examples/serial_cohort_sweep.py --tsv <saved.tsv>

``--fetch`` re-queries ENA, so its result will drift as the archive grows;
the archived TSV and its SHA-256 in the plan are the frozen evidence.
"""

from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import pathlib
import re
import sys
import urllib.parse
import urllib.request

ENA = "https://www.ebi.ac.uk/ena/portal/api/search"
TAXON = 5476  # Candida albicans
FIELDS = [
    "run_accession", "sample_accession", "study_accession", "sample_alias",
    "sample_title", "collection_date", "host", "isolate", "strain",
    "library_layout", "instrument_platform", "base_count", "first_public",
]
#: Dates ENA accepts but that carry no information.
NULL_DATES = {"", "missing", "not collected", "not provided", "NA", "na", "unknown"}

#: PRJNA926612 writes ``<subject><c|m>_v<visit>``: 72c_v3 and 72c_v4 are one
#: child at two visits. Other studies use other schemes; this is deliberately
#: not generalised, because guessing a subject out of a free-text alias is how
#: unrelated isolates get merged into a fake series.
VISIT_ALIAS = re.compile(r"^(?P<subject>\d+)(?P<kind>[cm])_v(?P<visit>\d+)$")


def fetch(limit: int = 0) -> str:
    """All WGS runs for the taxon, as TSV. ``limit=0`` means no cap."""
    query = f'tax_eq({TAXON}) AND library_strategy="WGS"'
    params = urllib.parse.urlencode(
        {
            "result": "read_run",
            "query": query,
            "fields": ",".join(FIELDS),
            "format": "tsv",
            "limit": limit,
        }
    )
    with urllib.request.urlopen(f"{ENA}?{params}", timeout=900) as response:
        return response.read().decode("utf-8")


def sha256(path: pathlib.Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def summarise(rows: list[dict[str, str]]) -> dict[str, object]:
    studies = {r["study_accession"] for r in rows}
    dated = [
        r for r in rows
        if (r.get("collection_date") or "").strip() not in NULL_DATES
    ]

    by_study: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
    for row in dated:
        by_study[row["study_accession"]].append(row)
    multi_date = {
        study: runs for study, runs in by_study.items()
        if len({r["collection_date"] for r in runs}) > 1 and len(runs) >= 2
    }

    # Subject-resolved series, where the alias scheme makes the subject explicit.
    by_subject: dict[tuple[str, str, str], list[str]] = collections.defaultdict(list)
    for row in rows:
        match = VISIT_ALIAS.match((row.get("sample_alias") or "").strip())
        if match:
            key = (row["study_accession"], match["subject"], match["kind"])
            by_subject[key].append(row["run_accession"])
    serial = {k: v for k, v in by_subject.items() if len(v) >= 2}

    return {
        "runs": len(rows),
        "studies": len(studies),
        "runs_with_collection_date": len(dated),
        "studies_with_multiple_dates": len(multi_date),
        "largest_multi_date_studies": sorted(
            (
                {
                    "study": s,
                    "runs": len(r),
                    "distinct_dates": len({x["collection_date"] for x in r}),
                }
                for s, r in multi_date.items()
            ),
            key=lambda d: -int(d["runs"]),
        )[:10],
        "subject_resolved_series": len(serial),
        "runs_in_subject_resolved_series": sum(len(v) for v in serial.values()),
        "note": (
            "A serial set is necessary but not sufficient: the outcome must "
            "also vary. PRJNA926612 supplies 38 subject-resolved series and "
            "is still unusable, because its fluconazole MICs are 0.25-1 "
            "ug/mL and 100% susceptible (Alkhars et al., J Fungi 2023, "
            "doi:10.3390/jof9050580). See ANALYSIS_PLAN.md v1.9."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="re-query ENA")
    parser.add_argument("--tsv", type=pathlib.Path, default=None)
    parser.add_argument(
        "--out", type=pathlib.Path,
        default=pathlib.Path("data/validation/serial_cohort_sweep"),
    )
    args = parser.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)
    if args.fetch:
        target = args.out / "ena_calbicans_wgs_refetched.tsv"
        target.write_text(fetch(), encoding="utf-8")
    elif args.tsv is not None:
        target = args.tsv
    else:
        print("give --fetch or --tsv", file=sys.stderr)
        return 2
    if not target.exists():
        print(f"no such file: {target}", file=sys.stderr)
        return 1

    with target.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    report = {"source": target.as_posix(), "source_sha256": sha256(target)}
    report.update(summarise(rows))
    out_json = args.out / "serial_cohort_sweep.json"
    out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(f"{report['runs']} runs across {report['studies']} studies")
    print(f"{report['studies_with_multiple_dates']} studies with >1 collection date")
    print(
        f"{report['subject_resolved_series']} subject-resolved series "
        f"({report['runs_in_subject_resolved_series']} runs)"
    )
    print(f"wrote {out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

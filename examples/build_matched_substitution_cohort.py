"""Build the v1.5 matched-substitution manifest.

The 26 isolates are defined in ANALYSIS_PLAN.md v1.5 by BioProject and in
kaggle/matched_substitution_call by batch. This writes them to one file so
the endpoint has a single reproducible input rather than a list embedded in
a notebook.
"""

from __future__ import annotations

import csv
import pathlib

BATCHES = {
    1: "SRR13587587 SRR13587591 SRR13587609 SRR13587615 SRR13587617 "
       "SRR13587623 SRR13587668 SRR13587728 SRR13587756",
    2: "SRR13587758 SRR13587791 SRR13587793 SRR13587848 SRR13587870 "
       "SRR13587873 SRR13587889 SRR12969466 SRR12969469",
    3: "SRR12969475 SRR12969476 SRR12969478 SRR11347407 SRR11347408 "
       "SRR11347409 SRR11347413 SRR12130697",
}
COLUMNS = (
    "run_accession",
    "batch",
    "study_accession",
    "drugs",
    "mic_summary",
    "ena_strain_label",
    "classification",
    "caution",
)


def main() -> int:
    src = pathlib.Path("data/fungamr_ena_cohort.tsv")
    with src.open(encoding="utf-8", newline="") as fh:
        rows = {r["run_accession"]: r for r in csv.DictReader(fh, delimiter="\t")}

    wanted = {a: b for b, s in BATCHES.items() for a in s.split()}
    missing = sorted(a for a in wanted if a not in rows)
    if missing:
        raise SystemExit(f"not in {src}: {', '.join(missing)}")

    out = pathlib.Path("data/matched_substitution_cohort.tsv")
    with out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        for acc in sorted(wanted):
            r = rows[acc]
            w.writerow(
                [acc, wanted[acc]] + [r.get(c, "") for c in COLUMNS[2:]]
            )
    print(f"wrote {out} with {len(wanted)} isolates")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Combine the Ford 2015 and McTaggart 2020 serial cohorts into one manifest.

Written as a separate output, ``data/combined_cohort.tsv``, rather than by
editing ``data/ford2015_cohort.tsv``. The Ford manifest is the input to the
pre-registered primary endpoint, whose result has been reproduced
byte-identically; appending to it in place would change that result silently
the moment the new runs are called. The combined manifest is used only once
the McTaggart VCFs exist, and the Ford-only result stays reproducible from
the Ford-only manifest for as long as the repository exists.

Only the 4 McTaggart isolates (2 series) whose fluconazole MICs were verified
against Table 4 by direct read are included. The other 10 rows in that cohort
are excluded: 3 series are echinocandin cases whose FLU and VORI cells are
empty, which an earlier revision of this repository wrongly recorded as
usable fluconazole series.

**Censoring rule, stated before these runs are called.** The PA0188 and
PA2062 endpoint MICs are reported as ">= 256", so the true value is unknown
above that bound. They are entered as 256, which *understates* the fold
change from baseline. Since the hypothesis predicts a positive association
between loss of buffering and MIC rise, understating the rise biases the test
toward the null, so the choice cannot manufacture a positive result. The
alternative -- dropping the censored series -- would discard the only two
verified series available.
"""

from __future__ import annotations

import argparse
import csv
import pathlib

FORD = pathlib.Path("data/ford2015_cohort.tsv")
MCTAGGART = pathlib.Path("data/mctaggart2020_cohort.tsv")
OUT = pathlib.Path("data/combined_cohort.tsv")

FIELDS = [
    "run_accession",
    "ena_strain_label",
    "isolate",
    "patient",
    "fluconazole_mic_ug_ml",
    "mic_source",
    "isolate_mapping",
    "caution",
    "library_layout",
    "base_count",
    "cohort",
]


def _rows(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def build(ford: pathlib.Path, mctaggart: pathlib.Path, out: pathlib.Path) -> int:
    combined: list[dict[str, str]] = []

    for row in _rows(ford):
        entry = {field: row.get(field, "") for field in FIELDS}
        entry["cohort"] = "ford2015"
        combined.append(entry)

    for row in _rows(mctaggart):
        if row.get("usable_for_flc_endpoint") != "yes":
            continue
        caution = row.get("caution", "")
        combined.append(
            {
                "run_accession": row["run_accession"],
                "ena_strain_label": row["specimen"],
                "isolate": row["specimen"],
                # Patient ids are PA-prefixed and Ford's are bare integers, so
                # the two cohorts cannot collide into one spurious series.
                "patient": row["patient"],
                "fluconazole_mic_ug_ml": row["fluconazole_mic_ug_ml"],
                "mic_source": "McTaggart 2020 Table 4 (verified by direct read)",
                "isolate_mapping": "ena_sample_alias_to_specimen_id",
                "caution": caution,
                "library_layout": "",
                "base_count": "",
                "cohort": "mctaggart2020",
            }
        )

    patients = {row["patient"] for row in combined}
    with out.open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(combined)
    print(f"{out}: {len(combined)} isolates, {len(patients)} patients")
    print(
        f"  ford2015:      {sum(r['cohort'] == 'ford2015' for r in combined)}\n"
        f"  mctaggart2020: {sum(r['cohort'] == 'mctaggart2020' for r in combined)}"
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ford", type=pathlib.Path, default=FORD)
    parser.add_argument("--mctaggart", type=pathlib.Path, default=MCTAGGART)
    parser.add_argument("--out", type=pathlib.Path, default=OUT)
    args = parser.parse_args()
    return build(args.ford, args.mctaggart, args.out)


if __name__ == "__main__":
    raise SystemExit(main())

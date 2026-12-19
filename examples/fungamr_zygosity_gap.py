"""The gap this package exists to fill, measured on the field's own database.

The mechanism is textbook. A heterozygous resistance allele can be masked
by its wild-type partner and unmasked when LOH makes it homozygous; this
is documented for FUR1 and 5-flucytosine, for MDR1, and for ERG11 G464S,
where heterozygous and homozygous strains could not be told apart on
fluconazole agar. None of that is new here.

What has never been published is the magnitude: how often a variant
reported as resistance-conferring is actually observed in a state where it
cannot act. That question cannot even be asked of the field's reference
database, and this script measures why.

FungAMR is the curated reference for fungal AMR variants. It has 30
columns. Not one records zygosity, allele fraction or copy number, and
free text mentions zygosity for a fraction of a percent of records --
while roughly two thirds of its records concern diploid species, where
zygosity decides whether the variant does anything at all. A resistance
call drawn from it is therefore zygosity-blind by construction, not by
oversight.

This is a statement about a database, so it is cheap to check and cheap to
refute: run the script. It deliberately counts free-text mentions as
well as structured fields, because a claim that the database "records no
zygosity" would be wrong if the curators had put it in the notes. They
did, for 0.38% of records.

Usage::

    python examples/fungamr_zygosity_gap.py
    python examples/fungamr_zygosity_gap.py --json out.json
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path

from mycoamr.databases.fungamr import cache_path

#: Species in FungAMR that are obligately or predominantly diploid, so a
#: reported variant's zygosity determines whether a wild-type copy remains.
DIPLOID_SPECIES: frozenset[str] = frozenset(
    {
        "Candida albicans",
        "Candida tropicalis",
        "Candida parapsilosis",
        "Candida dubliniensis",
        "Candida orthopsilosis",
    }
)

#: Structured columns that would record zygosity if any did.
ZYGOSITY_FIELD_PATTERN = re.compile(
    r"zygo|allele|heteroz|homoz|ploidy|copy.?number|allele.?frequency", re.I
)

#: Free-text evidence of zygosity, counted so the claim cannot be dismissed
#: by pointing at the notes column.
ZYGOSITY_TEXT_PATTERN = re.compile(
    r"homozyg|heterozyg|zygos|allele frequency|allelic|\bLOH\b|loss of heterozyg",
    re.I,
)

FREE_TEXT_COLUMNS = (
    "notes",
    "mutation_composition",
    "mutation_type",
    "clinical_outcome",
    "Verification",
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path", type=Path, default=None)
    parser.add_argument("--json", type=Path, default=None)
    args = parser.parse_args()

    path = args.path or cache_path()
    if not path.exists():
        print(f"FungAMR not cached at {path}; run a command that fetches it first")
        return 1

    with path.open(newline="", encoding="utf-8", errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = list(reader.fieldnames or [])
        rows = list(reader)

    structured = [c for c in columns if ZYGOSITY_FIELD_PATTERN.search(c)]
    diploid = [r for r in rows if (r.get("species") or "").strip() in DIPLOID_SPECIES]

    per_column: dict[str, int] = {}
    mentioned: set[int] = set()
    for column in FREE_TEXT_COLUMNS:
        if column not in columns:
            continue
        hits = 0
        for index, row in enumerate(rows):
            if ZYGOSITY_TEXT_PATTERN.search(row.get(column) or ""):
                hits += 1
                mentioned.add(index)
        per_column[column] = hits

    report = {
        "database": path.name,
        "records": len(rows),
        "columns": len(columns),
        "structured_zygosity_columns": structured,
        "diploid_records": len(diploid),
        "diploid_fraction": round(len(diploid) / len(rows), 4) if rows else None,
        "free_text_zygosity_mentions_by_column": per_column,
        "records_mentioning_zygosity_anywhere": len(mentioned),
        "zygosity_mention_fraction": (
            round(len(mentioned) / len(rows), 6) if rows else None
        ),
        "claim": (
            "FungAMR records no structured zygosity, allele fraction or copy "
            "number, and mentions zygosity in free text for a fraction of a "
            "percent of records, while the majority of its records concern "
            "diploid species in which zygosity determines whether the "
            "reported variant can act."
        ),
    }

    if args.json:
        args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    pct_dip = 100 * len(diploid) / len(rows) if rows else 0.0
    pct_men = 100 * len(mentioned) / len(rows) if rows else 0.0
    print(f"{path.name}: {len(rows)} records, {len(columns)} columns")
    print(f"  structured zygosity columns: {structured or 'NONE'}")
    print(f"  records in diploid species : {len(diploid)} ({pct_dip:.1f}%)")
    for column, hits in per_column.items():
        print(f"  free-text mentions, {column:22s}: {hits}")
    print(f"  mentions zygosity anywhere : {len(mentioned)} ({pct_men:.2f}%)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

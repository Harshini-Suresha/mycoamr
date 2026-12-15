"""Append published/cohort-documented variant labels to the truth set.

The variant truth set originally carried six evaluable labels (ERG11
K143R/F126L in the Ford patient-9 pair, plus the two caveated SC5314
polymorphisms), so every precision/recall Wilson interval spanned
0.34-1.00. This script adds locus-isolate labels that are already
documented in the repository, following the same pattern as
``build_ford_loh_truth.py`` (idempotent; existing rows are skipped).

Ford et al. 2015 rows (patients 42, 1 and 14; VCFs present, so these
are evaluable immediately):

- Patient 42 (MIC 256 in both isolates): ERG11 K143R (hom_alt) and
  F126L (het) in SRR1544598 and SRR1544616. ``notes/source-findings.md``
  §18 states patient 42 "shares the same ERG11 F126L/K143R states" as
  patient 9; §16.1 records two resistance matches in both isolates.
- Patient 1 (MIC 0.25 -> 96): ERG11 R467K absent in SRR1548194 and
  hom_alt inside an acquired LOH tract in SRR1554083 (§19;
  ``data/validation/fungar_expansion/``).
- Patient 14 (MIC 1.5 -> 96): ERG11 V437I het (buffered, susceptible
  MIC) in SRR1554184 and hom_alt in SRR1554289 (§19). Expected values
  score *asserted fluconazole resistance*, not mere presence, so the
  susceptible carrier is expected=0 exactly as the SC5314 bait rows
  are. V437I is labelled expected=1 in the resistant isolate on the
  MIC/zygosity trajectory even though FungAMR carries a fluconazole
  sensitivity record for it: a drug-scoped abstention on that locus
  therefore scores as an FN. That is deliberate. Labelling only loci
  the current rule already handles would cherry-pick the truth set.

Ford et al. 2015 name no specific substitution in their text
(§13.3), so these rows do not claim the paper named K143R/F126L/
R467K/V437I. The locus is this project's cohort-VCF measurement,
concordant with FUNGAR (``data/validation/fungar_expansion/
comparison.json``); the phenotype/MIC is Ford Table 1 via
``data/ford2015_cohort.tsv``.

Coste et al. 2007 rows (``data/coste2007_cohort.tsv``, Table 2;
PENDING — no VCF for these runs exists in the repository yet, so the
evaluator skips them until reads are called, exactly as it already
skips Scott's ERG251 W145* row for SRR33436583):

- ERG11 S405F in DSY348/DSY289/DSY2322/DSY2323 (resistant, expected=1)
  and DSY2321 (susceptible carrier, expected=0); ERG11 Y132H in
  DSY289 (expected=1). In group C (DSY2322/DSY2323) resistance is
  TAC1-driven and S405F is also carried by the susceptible DSY2321,
  so those two expected=1 labels are phenotype-based and confounded
  by TAC1 co-inheritance; the note on each row says so, and the
  labels must be revisited once VCFs are scored.
- TAC1 alleles (A736V, G980E, dM677) are deliberately *not* labelled
  yet: dM677 is a deletion whose mycoamr notation spelling is
  unverified, and labelling an unscored notation would manufacture
  FNs. They become candidates when Coste VCFs exist and the TAC1
  call spelling is confirmed against a real call.

Requires nothing beyond the standard library. Re-running is
idempotent (existing run+gene+mutation+metric+drug rows are skipped).
"""

from __future__ import annotations

import argparse
import csv
import pathlib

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

FORD42_SOURCE = (
    "notes/source-findings.md §16.1, §18 (Ford et al. 2015 cohort, "
    "MIC 256 µg/mL in both isolates; data/ford2015_cohort.tsv)"
)
FORD_EXPANSION_SOURCE = (
    "notes/source-findings.md §19; data/validation/fungar_expansion/ "
    "(Ford et al. 2015 cohort MICs via data/ford2015_cohort.tsv)"
)
COSTE_SOURCE = "Coste et al. 2007 Table 2 via data/coste2007_cohort.tsv"

CASES: list[dict[str, str]] = [
    # Patient 42: stably resistant pair, same ERG11 states as patient 9.
    {
        "run": "SRR1544598", "patient": "42", "gene": "ERG11",
        "mutation": "K143R", "expected": "1", "source": FORD42_SOURCE,
        "note": "hom_alt, AF 1.00; §18 same ERG11 states as patient 9; locus measured on cohort VCF (Ford 2015 names no substitution, §13.3)",
    },
    {
        "run": "SRR1544598", "patient": "42", "gene": "ERG11",
        "mutation": "F126L", "expected": "1", "source": FORD42_SOURCE,
        "note": "het, AF 0.34; §18 same ERG11 states as patient 9; locus measured on cohort VCF (Ford 2015 names no substitution, §13.3)",
    },
    {
        "run": "SRR1544616", "patient": "42", "gene": "ERG11",
        "mutation": "K143R", "expected": "1", "source": FORD42_SOURCE,
        "note": "hom_alt, AF 0.99; §18 same ERG11 states as patient 9; locus measured on cohort VCF (Ford 2015 names no substitution, §13.3)",
    },
    {
        "run": "SRR1544616", "patient": "42", "gene": "ERG11",
        "mutation": "F126L", "expected": "1", "source": FORD42_SOURCE,
        "note": "het, AF 0.36; §18 same ERG11 states as patient 9; locus measured on cohort VCF (Ford 2015 names no substitution, §13.3)",
    },
    # Patient 1: R467K gained homozygous in acquired LOH (MIC 0.25 -> 96).
    {
        "run": "SRR1548194", "patient": "1", "gene": "ERG11",
        "mutation": "R467K", "expected": "0", "source": FORD_EXPANSION_SOURCE,
        "note": "absent in susceptible isolate (MIC 0.25); R467K gained hom_alt in descendant SRR1554083",
    },
    {
        "run": "SRR1554083", "patient": "1", "gene": "ERG11",
        "mutation": "R467K", "expected": "1", "source": FORD_EXPANSION_SOURCE,
        "note": "hom_alt, AF 1.00, in acquired LOH tract; MIC 96 (0.25 -> 96)",
    },
    # Patient 14: V437I het-buffered -> hom_alt in LOH (MIC 1.5 -> 96).
    {
        "run": "SRR1554184", "patient": "14", "gene": "ERG11",
        "mutation": "V437I", "expected": "0", "source": FORD_EXPANSION_SOURCE,
        "note": "het, AF 0.33, present but buffered; MIC 1.5 susceptible; expected=0 scores asserted resistance, not presence",
    },
    {
        "run": "SRR1554289", "patient": "14", "gene": "ERG11",
        "mutation": "V437I", "expected": "1", "source": FORD_EXPANSION_SOURCE,
        "note": "hom_alt, AF 1.00, MIC 96; FungAMR fluconazole records conflict, so a drug-scoped abstention scores FN by design (see module docstring)",
    },
    # Coste et al. 2007: published ERG11 loci; PENDING (no VCF yet).
    {
        "run": "SRR33615100", "patient": "DSY348", "gene": "ERG11",
        "mutation": "S405F", "expected": "1", "source": COSTE_SOURCE,
        "note": "PENDING: no VCF in repo, skipped until called. Resistant MIC 16; TAC1 A736V co-present",
    },
    {
        "run": "SRR33615171", "patient": "DSY289", "gene": "ERG11",
        "mutation": "S405F", "expected": "1", "source": COSTE_SOURCE,
        "note": "PENDING: no VCF in repo, skipped until called. Resistant MIC >128; TAC1 A736V co-present",
    },
    {
        "run": "SRR33615171", "patient": "DSY289", "gene": "ERG11",
        "mutation": "Y132H", "expected": "1", "source": COSTE_SOURCE,
        "note": "PENDING: no VCF in repo, skipped until called. Resistant MIC >128",
    },
    {
        "run": "SRR33614967", "patient": "DSY2321", "gene": "ERG11",
        "mutation": "S405F", "expected": "0", "source": COSTE_SOURCE,
        "note": "PENDING: no VCF in repo, skipped until called. Susceptible MIC 0.25 carrier (TAC1 wild-type); expected=0 scores asserted resistance, not presence",
    },
    {
        "run": "SRR33614966", "patient": "DSY2322", "gene": "ERG11",
        "mutation": "S405F", "expected": "1", "source": COSTE_SOURCE,
        "note": "PENDING: no VCF in repo, skipped until called. Resistant MIC 16; phenotype-based, TAC1 G980E co-present and S405F also carried by susceptible DSY2321 (attribution confounded, revisit when scored)",
    },
    {
        "run": "SRR33614964", "patient": "DSY2323", "gene": "ERG11",
        "mutation": "S405F", "expected": "1", "source": COSTE_SOURCE,
        "note": "PENDING: no VCF in repo, skipped until called. Resistant MIC 32; phenotype-based, TAC1 G980E co-present and S405F also carried by susceptible DSY2321 (attribution confounded, revisit when scored)",
    },
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--truth", type=pathlib.Path, default=pathlib.Path("data/truth_set.tsv")
    )
    parser.add_argument(
        "--dry-run", action="store_true", help="print rows without appending"
    )
    args = parser.parse_args()

    existing = set()
    with args.truth.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            existing.add(
                (
                    row["run"],
                    row["level"],
                    row["gene"],
                    row["mutation"],
                    row["metric"],
                    row["drug"],
                )
            )

    new_rows = []
    for case in CASES:
        row = {
            "run": case["run"],
            "patient": case["patient"],
            "level": "variant",
            "gene": case["gene"],
            "mutation": case["mutation"],
            "metric": "asserted_resistance",
            "expected": case["expected"],
            "source": case["source"],
            "note": case["note"],
            "drug": "Fluconazole",
        }
        key = (
            row["run"],
            row["level"],
            row["gene"],
            row["mutation"],
            row["metric"],
            row["drug"],
        )
        if key in existing:
            continue
        existing.add(key)
        new_rows.append(row)

    if args.dry_run:
        for row in new_rows:
            print("\t".join(row[field] for field in TRUTH_FIELDS))
        print(f"would append {len(new_rows)} rows")
        return 0

    with args.truth.open("a", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=TRUTH_FIELDS, delimiter="\t")
        writer.writerows(new_rows)
    print(f"appended {len(new_rows)} rows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

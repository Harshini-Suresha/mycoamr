"""Extract the v1.28 labelled ERG11 substitution set and the Erg11 sequence.

Runs on CPU with no model. Produces exactly what ANALYSIS_PLAN.md v1.28 fixed:
C. albicans ERG11 substitutions at FungAMR confidence strength 3 (deep
mutational scanning, a measured phenotype), single substitutions only, excluding
any whose sign is ambiguous within that stratum.

The GPU job that scores the protein never sees this file. It emits a label-free
log-likelihood-ratio matrix for every position and amino acid, and the labels
join afterwards, so the scoring cannot be influenced by the labels.

Usage:
    python examples/build_erg11_esm_dataset.py --out data/validation/erg11_esm/
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import re

# Fixed by the registration.
GENE_NAMES = ("ERG11", "CYP51", "ERG11/CYP51")
STRENGTH = 3
SUB = re.compile(r"^([A-Z])(\d+)([A-Z])$")
DEFAULT_FUNGAMR = pathlib.Path.home() / "Library/Caches/mycoamr/FungAMR_070425.tsv"
DEFAULT_SEQ = pathlib.Path(
    "data/validation/chroqueta_assembly/local/SRR1542425/SRR1542425_Cyp51.1.faa"
)


def load_sequence(path: pathlib.Path) -> str:
    """The protein, with any translation stop removed.

    ChroQueTas writes the trailing ``*`` for the stop codon, which makes the
    FASTA 529 characters for a 528-residue protein. Left in, it reaches the
    language model as an unknown token -- which is exactly how it was found,
    by a coordinate probe at the last position failing on the live GPU run.
    """
    lines = path.read_text().splitlines()
    seq = "".join(line.strip() for line in lines if not line.startswith(">"))
    return seq.rstrip("*")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fungamr", type=pathlib.Path, default=DEFAULT_FUNGAMR)
    ap.add_argument("--sequence", type=pathlib.Path, default=DEFAULT_SEQ)
    ap.add_argument("--out", type=pathlib.Path, required=True)
    args = ap.parse_args()

    seq = load_sequence(args.sequence)
    print(f"  Erg11/Cyp51 sequence: {len(seq)} aa from {args.sequence.name}")

    with args.fungamr.open(encoding="utf-8", errors="replace") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    signs: dict[tuple[str, int, str], set[int]] = {}
    for row in rows:
        if row["gene or protein name"].strip().upper() not in GENE_NAMES:
            continue
        if "albicans" not in row["species"].lower():
            continue
        try:
            score = int(float(row["confidence score"]))
        except (ValueError, TypeError):
            continue
        if abs(score) != STRENGTH:
            continue
        m = SUB.match(row["mutation"].strip())
        if not m:
            continue
        key = (m.group(1), int(m.group(2)), m.group(3))
        signs.setdefault(key, set()).add(1 if score > 0 else -1)

    # Coordinate-frame check: every substitution's wild-type residue must match.
    mismatched = [k for k in signs if k[1] > len(seq) or seq[k[1] - 1] != k[0]]
    if mismatched:
        raise SystemExit(
            f"coordinate frame mismatch at {len(mismatched)} substitutions, "
            f"e.g. {mismatched[:3]} -- refusing to proceed"
        )
    print(f"  coordinate frame verified: {len(signs):,}/{len(signs):,} "
          f"wild-type residues match the sequence")

    ambiguous = {k: v for k, v in signs.items() if len(v) > 1}
    clean = {k: next(iter(v)) for k, v in signs.items() if len(v) == 1}
    n_res = sum(1 for v in clean.values() if v == 1)
    n_sen = sum(1 for v in clean.values() if v == -1)
    print(f"  excluded as sign-ambiguous within the stratum: {len(ambiguous):,}")
    print(f"  labelled substitutions: {len(clean):,} "
          f"(resistance {n_res:,} / sensitivity {n_sen:,}, "
          f"{n_res / len(clean):.1%} positive)")

    args.out.mkdir(parents=True, exist_ok=True)
    tsv = args.out / "erg11_labels.tsv"
    with tsv.open("w", newline="") as handle:
        w = csv.writer(handle, delimiter="\t")
        w.writerow(["wild_type", "position", "mutant", "label"])
        for (wt, pos, mut), sign in sorted(clean.items(), key=lambda kv: kv[0][1]):
            w.writerow([wt, pos, mut, "resistance" if sign == 1 else "sensitivity"])
    (args.out / "erg11_sequence.txt").write_text(seq + "\n")

    positions = sorted({pos for _, pos, _ in clean})
    meta = {
        "plan_section": "v1.28",
        "sequence_length": len(seq),
        "sequence_source": str(args.sequence),
        "fungamr_file": args.fungamr.name,
        "confidence_strength": STRENGTH,
        "confidence_meaning": "quantified by bulk competition assay (DMS)",
        "labelled": len(clean),
        "resistance": n_res,
        "sensitivity": n_sen,
        "excluded_sign_ambiguous": len(ambiguous),
        "distinct_positions": len(positions),
        "position_range": [positions[0], positions[-1]],
    }
    (args.out / "erg11_dataset_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"  distinct positions: {len(positions)} "
          f"({positions[0]}..{positions[-1]})")
    print(f"  written to {args.out}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

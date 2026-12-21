"""Classify C. tropicalis ASM633v3 scaffold ends as chromosome-terminal or internal.

The C. tropicalis LOH atlas is built on ASM633v3 (MYA-3404), whose 24
supercontigs carry no chromosome assignment: the GFF's region features say
``chromosome=Unknown`` and no terminal tandem repeat is detectable, so a
scaffold end is not necessarily a telomere. A subtelomere test that treated
every scaffold end as telomeric would test the wrong thing.

This script maps each scaffold end to a chromosome-level C. tropicalis
assembly (default GCA_049862575.1, strain 37, seven chromosomes) by exact
anchor search. For each end it takes the terminal 8 kb and tries anchors of
80, 60 then 40 bp at offsets 100, 300, 600, 1,200, 2,500 and 5,000 bp from
the end; an anchor is accepted only when it occurs exactly once across the
whole chromosome assembly, and the first accepted anchor fixes the position.
Longer anchors are tried first, so an accepted 80-mer is essentially unique
by construction rather than by luck. An end is labelled ``terminal`` when
its mapped position is within ``--flank-bp`` (default 100 kb) of a
chromosome end, ``interior`` otherwise, and ``unmapped`` when no anchor is
accepted - the last case is reported, not guessed.

The chromosome-level assembly is fetched from
https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/049/862/575/GCA_049862575.1_ASM4986257v1/
(GCA_049862575.1_ASM4986257v1_genomic.fna.gz); the ASM633v3 scaffolds come
from the ``ctropicalis-mya3404-reference`` Kaggle dataset (GCF_000006335.3).

Strain 37 is not MYA-3404, so anchors can fail on genuine polymorphism;
that is why three anchor lengths and six offsets are tried, and why an
unmapped end is recorded as unmapped. The classification is about which
ends are plausibly telomere-proximal, which is all a registration needs.

Run from the repository root:

    python examples/classify_ctropicalis_ends.py \
      --scaffolds data/reference/ctropicalis/ctrop.fa \
      --chromosomes data/reference/ctropicalis_chromlevel/GCA_049862575.1_genomic.fna.gz
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

_REPO_ROOT = Path(__file__).resolve().parent.parent
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from examples.atlas_negative_controls import (  # noqa: E402
    _sha256,
    read_fasta,
)

ANCHOR_LENGTHS = (80, 60, 40)
ANCHOR_OFFSETS = (100, 300, 600, 1_200, 2_500, 5_000)
END_FRAGMENT_BP = 8_000
DEFAULT_FLANK_BP = 100_000


def locate_end(
    fragment: str, side: str, chromosomes: dict[str, str]
) -> dict[str, Any] | None:
    """Map one scaffold end by the first anchor that occurs exactly once."""
    for length in ANCHOR_LENGTHS:
        for offset in ANCHOR_OFFSETS:
            if len(fragment) < offset + length:
                continue
            anchor = (
                fragment[-offset - length : -offset]
                if side == "right"
                else fragment[offset : offset + length]
            )
            hits = [
                (contig, position, len(sequence))
                for contig, sequence in chromosomes.items()
                if (position := sequence.find(anchor)) >= 0
                and sequence.rfind(anchor) == position
            ]
            if len(hits) == 1:
                contig, position, chromosome_length = hits[0]
                return {
                    "chromosome": contig,
                    "position": position,
                    "chromosome_length": chromosome_length,
                    "distance_to_end_bp": min(
                        position, chromosome_length - position
                    ),
                    "anchor_length": length,
                    "anchor_offset": offset,
                }
    return None


def classify(
    scaffolds: dict[str, str],
    chromosomes: dict[str, str],
    *,
    flank_bp: int,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for contig, sequence in scaffolds.items():
        for side in ("left", "right"):
            fragment = (
                sequence[:END_FRAGMENT_BP]
                if side == "left"
                else sequence[-END_FRAGMENT_BP:]
            )
            located = locate_end(fragment, side, chromosomes)
            row: dict[str, Any] = {
                "scaffold": contig,
                "side": side,
                "scaffold_length": len(sequence),
                "chromosome": "",
                "position": "",
                "distance_to_end_bp": "",
                "anchor_length": "",
                "anchor_offset": "",
                "class": "unmapped",
            }
            if located is not None:
                row.update({key: value for key, value in located.items()})
                row["class"] = (
                    "terminal"
                    if located["distance_to_end_bp"] <= flank_bp
                    else "interior"
                )
            rows.append(row)
    return rows


def write_tsv(rows: list[dict[str, Any]], path: Path) -> None:
    columns = [
        "scaffold",
        "side",
        "scaffold_length",
        "chromosome",
        "position",
        "distance_to_end_bp",
        "anchor_length",
        "anchor_offset",
        "class",
    ]
    with path.open("w", encoding="utf-8", newline="") as output:
        output.write("\t".join(columns) + "\n")
        for row in rows:
            output.write("\t".join(str(row[column]) for column in columns) + "\n")


def run(
    scaffolds_path: Path,
    chromosomes_path: Path,
    *,
    flank_bp: int = DEFAULT_FLANK_BP,
) -> dict[str, Any]:
    scaffolds = read_fasta(scaffolds_path)
    chromosomes = read_fasta(chromosomes_path)
    rows = classify(scaffolds, chromosomes, flank_bp=flank_bp)
    by_class: dict[str, int] = {}
    for row in rows:
        by_class[row["class"]] = by_class.get(row["class"], 0) + 1
    return {
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "inputs": {
            "scaffolds": str(scaffolds_path),
            "scaffolds_sha256": _sha256(scaffolds_path),
            "chromosomes": str(chromosomes_path),
            "chromosomes_sha256": _sha256(chromosomes_path),
        },
        "parameters": {
            "flank_bp": flank_bp,
            "anchor_lengths": list(ANCHOR_LENGTHS),
            "anchor_offsets": list(ANCHOR_OFFSETS),
            "end_fragment_bp": END_FRAGMENT_BP,
        },
        "chromosomes": {contig: len(seq) for contig, seq in chromosomes.items()},
        "ends": rows,
        "terminal_ends": [
            f"{row['scaffold']}:{row['side']}"
            for row in rows
            if row["class"] == "terminal"
        ],
        "counts": by_class,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--scaffolds",
        type=Path,
        default=Path("data/reference/ctropicalis/ctrop.fa"),
    )
    parser.add_argument(
        "--chromosomes",
        type=Path,
        default=Path(
            "data/reference/ctropicalis_chromlevel/GCA_049862575.1_genomic.fna.gz"
        ),
    )
    parser.add_argument("--flank-bp", type=int, default=DEFAULT_FLANK_BP)
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/validation/ctropicalis_scaffold_ends.tsv"),
    )
    parser.add_argument(
        "--json",
        type=Path,
        default=Path("data/validation/ctropicalis_scaffold_ends.json"),
    )
    args = parser.parse_args()

    report = run(args.scaffolds, args.chromosomes, flank_bp=args.flank_bp)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.json.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(report["ends"], args.out)
    args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report["counts"], indent=2))
    print("terminal ends:", ", ".join(report["terminal_ends"]))
    print(f"wrote {args.out} and {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

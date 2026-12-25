"""Rebuild the VCF excerpt the Python vignette reads.

The vignette used to read `SRR1544598.phased.vcf`, which is 24.7 MB and
excluded by `.gitignore`. A reader cloning the repository therefore hit
`FileNotFoundError` on that cell, and CI could not execute the notebook at
all -- which is how this was found, on the notebook job's first run.

Of the 104,628 variants in that file, exactly 60 produce an annotated call.
This keeps those 60 records and the original header, giving a 20 KB file that
yields an **identical call set**. The excerpt is committed; the full VCF stays
ignored.

Run after regenerating the phased VCF, and commit the result:

    python examples/build_notebook_vcf_excerpt.py
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import mycoamr

SPECIES = "Candida albicans"
PLOIDY = 2


def _chrom_pos(call: object) -> tuple[str, int] | None:
    chrom = getattr(call, "chrom", None)
    pos = getattr(call, "pos", None)
    if chrom is None and isinstance(call, dict):
        chrom, pos = call.get("chrom"), call.get("pos")
    if chrom is None or pos is None:
        return None
    return str(chrom), int(pos)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", type=pathlib.Path,
                    default=pathlib.Path("data/validation/phased/SRR1544598.phased.vcf"))
    ap.add_argument("--out", type=pathlib.Path,
                    default=pathlib.Path("data/validation/phased/SRR1544598.erg11_panel.vcf"))
    args = ap.parse_args()

    if not args.source.exists():
        print(f"source not present: {args.source}", file=sys.stderr)
        print("It is gitignored by design; regenerate it before running this.",
              file=sys.stderr)
        return 1

    full = mycoamr.annotate_vcf(str(args.source), species=SPECIES,
                                declared_ploidy=PLOIDY)
    wanted = {cp for c in full["calls"] if (cp := _chrom_pos(c)) is not None}
    print(f"  full file: {full['vcf_summary']['variants']:,} variants, "
          f"{len(full['calls'])} calls at {len(wanted)} positions")

    # Multiallelic sites are kept as well as the calling positions. The
    # vignettes state, right beside this chunk's output, that a multiallelic
    # site yields more variants than sites -- and an excerpt of only the 60
    # calling positions has none, so the document would print numbers that
    # contradict the sentence next to them.
    header: list[str] = []
    kept: list[str] = []
    multiallelic = 0
    with args.source.open() as fh:
        for line in fh:
            if line.startswith("#"):
                header.append(line)
                continue
            fields = line.split("\t", 5)
            is_multi = "," in fields[4]
            if is_multi:
                multiallelic += 1
            if (fields[0], int(fields[1])) in wanted or is_multi:
                kept.append(line)
    print(f"  multiallelic sites carried through: {multiallelic}")

    args.out.write_text("".join(header) + "".join(kept))
    print(f"  wrote {len(kept)} records to {args.out} "
          f"({args.out.stat().st_size / 1024:.1f} KB)")

    # The excerpt is only worth committing if it annotates to the same thing.
    excerpt = mycoamr.annotate_vcf(str(args.out), species=SPECIES,
                                   declared_ploidy=PLOIDY)
    before = sorted(filter(None, (_chrom_pos(c) for c in full["calls"])))
    after = sorted(filter(None, (_chrom_pos(c) for c in excerpt["calls"])))
    if before != after:
        print("  CALL SET DIFFERS -- not writing a misleading excerpt",
              file=sys.stderr)
        args.out.unlink(missing_ok=True)
        return 1
    print(f"  identical call set: {len(after)} calls")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

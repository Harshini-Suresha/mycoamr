"""Write a BED of resistance-panel gene intervals from the reference GFF.

Gene rows are resolved through the library's own species-aware name
resolution, so NCBI names (``GSC1`` for the echinocandin target,
``FCA1`` for ``FCY1``) land in the panel interval they belong to.
Flanks (default 2 kb each side) include proximal promoter sequence;
the choice is recorded in the output paths' provenance by the caller.
"""

from __future__ import annotations

import argparse
import pathlib
import re
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from mycoamr.panels import canonical_gene, get_panel

SPECIES = "Candida albicans"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gff", type=pathlib.Path, default=pathlib.Path("data/reference/calb.gff"))
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("data/validation/panel_intervals.bed"))
    parser.add_argument("--flank", type=int, default=2000)
    args = parser.parse_args()

    panel = get_panel(SPECIES)
    panel_names = {g.name for g in panel.genes} if panel else set()

    intervals: list[tuple[str, int, int, str]] = []
    for line in args.gff.open(encoding="utf-8"):
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9 or fields[2] != "gene":
            continue
        match = re.search(r"(?:^|;)Name=([^;]+)", fields[8])
        if not match:
            continue
        raw_name = match.group(1)
        canonical = canonical_gene(raw_name, SPECIES)
        if canonical in panel_names or raw_name in panel_names:
            start = max(0, int(fields[3]) - 1 - args.flank)
            end = int(fields[4]) + args.flank
            intervals.append((fields[0], start, end, canonical or raw_name))

    intervals.sort()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8") as fh:
        for chrom, start, end, name in intervals:
            fh.write(f"{chrom}\t{start}\t{end}\t{name}\n")
    print(f"wrote {len(intervals)} intervals to {args.out}")
    for chrom, start, end, name in intervals:
        print(f"  {name}: {chrom}:{start}-{end}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

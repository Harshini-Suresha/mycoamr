"""Reduce one called VCF + depth track to per-run atlas windows.

This is the kernel's window reduction (`kaggle/loh_atlas_a`, cell 10)
extracted verbatim in behaviour so the pipeline no longer needs Kaggle:

- heterozygous/homozygous-alt counts from GT in PASS/. records only
  (``bcftools query`` output is parsed here from the filtered VCF directly);
- a base counts as covered at depth >= ``--min-depth`` (``samtools depth -a``);
- a window is emitted when covered bases reach ``--min-fraction`` of its
  true length (contig-end windows shortened), and is LOH when emitted with
  zero heterozygous calls;
- the QC JSON records genome coverage exactly as the kernel did
  (emitted window bases / genome bases).

Usage:
    python windows_from_vcf.py --vcf filt.vcf --depth depth.tsv \
        --fai calb.fa.fai --run ERR000000 --study PRJEB000000 \
        --window 10000 --out run.windows.tsv --qc run.qc.json
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path


def read_fai(fai: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    with fai.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                lengths[fields[0]] = int(fields[1])
    return lengths


def count_genotypes(vcf: Path, window: int) -> tuple[dict[tuple[str, int], int], dict[tuple[str, int], int]]:
    het: dict[tuple[str, int], int] = defaultdict(int)
    hom: dict[tuple[str, int], int] = defaultdict(int)
    opener = __import__("gzip").open if str(vcf).endswith(".gz") else open
    with opener(vcf, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            chrom, pos, filt = fields[0], int(fields[1]), fields[6]
            if filt not in ("PASS", "."):
                continue
            fmt = fields[8].split(":")
            if "GT" not in fmt:
                continue
            gt = fields[9].split(":")[fmt.index("GT")]
            alleles = [a for a in re.split(r"[/|]", gt) if a != "."]
            key = (chrom, (pos - 1) // window)
            if len(alleles) >= 2 and len(set(alleles)) >= 2:
                het[key] += 1
            elif len(alleles) >= 2 and len(set(alleles)) == 1 and alleles[0] != "0":
                hom[key] += 1
    return het, hom


def count_covered(depth_path: Path, window: int, min_depth: int) -> dict[tuple[str, int], int]:
    covered: dict[tuple[str, int], int] = defaultdict(int)
    with depth_path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            if int(fields[2]) >= min_depth:
                covered[(fields[0], (int(fields[1]) - 1) // window)] += 1
    return covered


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", type=Path, required=True)
    parser.add_argument("--depth", type=Path, required=True)
    parser.add_argument("--fai", type=Path, required=True)
    parser.add_argument("--run", required=True)
    parser.add_argument("--study", default="")
    parser.add_argument("--window", type=int, default=10_000)
    parser.add_argument("--min-depth", type=int, default=10)
    parser.add_argument("--min-fraction", type=float, default=0.8)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--qc", type=Path, required=True)
    args = parser.parse_args(argv)

    contig_lengths = read_fai(args.fai)
    het, hom = count_genotypes(args.vcf, args.window)
    covered = count_covered(args.depth, args.window, args.min_depth)

    rows = []
    for (chrom, index), n_covered in sorted(covered.items()):
        if chrom not in contig_lengths:
            continue
        start = index * args.window
        end = min(start + args.window, contig_lengths[chrom])
        length = end - start
        if length <= 0 or n_covered < args.min_fraction * length:
            continue
        n_het = het[(chrom, index)]
        rows.append(
            (
                args.run,
                args.study,
                chrom,
                start,
                end,
                n_covered,
                n_het,
                hom[(chrom, index)],
                int(n_het == 0),
            )
        )
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["run", "study", "contig", "start", "end", "covered_bp", "het", "hom", "loh"])
        writer.writerows(rows)
    genome_bp = sum(contig_lengths.values())
    genome_covered = sum(row[4] - row[3] for row in rows)
    qc = {
        "run": args.run,
        "study": args.study,
        "windows": len(rows),
        "genome_coverage": round(genome_covered / genome_bp, 4) if genome_bp else 0.0,
        "genome_bp_covered": genome_covered,
        "het_sites": sum(row[6] for row in rows),
        "hom_sites": sum(row[7] for row in rows),
        "loh_windows": sum(row[8] for row in rows),
    }
    args.qc.write_text(json.dumps(qc, indent=1) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())

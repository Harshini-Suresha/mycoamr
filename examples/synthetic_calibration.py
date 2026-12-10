"""Calibrate allele-fraction calling and LOH detection on synthetic input.

    python synthetic_calibration.py --mode loh
    python synthetic_calibration.py --mode reads --reference calb.fa

LOH mode is pure Python: plant a tract in a synthetic VCF and ask the scanner
whether it finds it. Reads mode needs bwa, samtools and bcftools and runs the
same pipeline as the cohort, at known allele fractions and depths, so the
reported het/hom boundary can be checked rather than assumed.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from pathlib import Path

from mycoamr.benchmark.simulate import (
    simulate_loh_vcf,
    simulate_reads,
    write_fastq,
)
from mycoamr.variants import read_vcf
from mycoamr.zygosity import merge_adjacent, scan

AF_GRID = (0.05, 0.10, 0.20, 0.35, 0.50, 0.65, 0.80, 0.95)
DEPTH_GRID = (10, 30, 60, 100)


def read_fasta_window(path: Path, length: int = 1_200) -> tuple[str, str]:
    name, chunks, size = "", [], 0
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    break
                name = line[1:].strip().split()[0]
            else:
                chunks.append(line.strip())
                size += len(line.strip())
                if size >= length:
                    break
    return name, "".join(chunks)[:length]


def loh_mode(outdir: Path) -> list[dict[str, object]]:
    results: list[dict[str, object]] = []
    length = 14_282_666  # SC5314, so the genome-wide median is realistic
    covered = {"SIM": [(0, length)]}
    for tract_mb in (2, 5):
        tract = (4_000_000, 4_000_000 + tract_mb * 1_000_000)
        for density in (0.5, 1.0, 2.0):
            path = outdir / f"loh_{tract_mb}mb_{density}.vcf"
            truth = simulate_loh_vcf(
                path,
                contig="SIM",
                length=length,
                tract=tract,
                het_per_kb=density,
            )
            variants, report = read_vcf(path)
            result = scan(
                variants,
                "Candida albicans",
                contig_lengths=report.contig_lengths,
                covered_regions=covered,
            )
            tracts = merge_adjacent(result.candidates, result.window_size)
            overlap = sum(
                max(0, min(end, tract[1]) - max(start, tract[0]))
                for _, start, end in tracts
            )
            called_bp = sum(end - start for _, start, end in tracts)
            results.append(
                {
                    "tract_mb": tract_mb,
                    "het_per_kb": density,
                    "markers": truth["markers"],
                    "usable": result.usable,
                    "refusal": result.refusal,
                    "tracts": len(tracts),
                    "called_bp": called_bp,
                    "overlap_bp": overlap,
                    "detected": overlap > 0,
                    "false_positive_bp": called_bp - overlap,
                }
            )
    (outdir / "loh_calibration.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8"
    )
    return results


def reads_mode(ref: Path, outdir: Path) -> list[dict[str, object]]:
    for tool in ("bwa", "samtools", "bcftools"):
        if shutil.which(tool) is None:
            raise SystemExit(f"reads mode requires {tool} on PATH")
    if not ref.with_suffix(ref.suffix + ".bwt").exists():
        subprocess.run(f"bwa index {ref}", shell=True, check=True)

    contig, sequence = read_fasta_window(ref, length=1_200)
    offset = 500
    reference_base = sequence[offset]
    alt = next(b for b in "ACGT" if b != reference_base)
    results: list[dict[str, object]] = []
    for af in AF_GRID:
        for depth in DEPTH_GRID:
            stem = outdir / f"sim_{af:.2f}_{depth}"
            reads = simulate_reads(
                sequence, offset, alt, af, depth, seed=int(af * 1000) + depth
            )
            write_fastq(stem.with_suffix(".fq"), reads)
            bam = stem.with_suffix(".bam")
            subprocess.run(
                f"bwa mem -t 2 {ref} {stem.with_suffix('.fq')} 2>/dev/null "
                f"| samtools sort -o {bam} -",
                shell=True,
                check=True,
            )
            subprocess.run(f"samtools index {bam}", shell=True, check=True)
            vcf = stem.with_suffix(".vcf")
            subprocess.run(
                f"bcftools mpileup -f {ref} -a AD,DP -q 20 -Q 20 -Ou {bam} "
                f"2>/dev/null | bcftools call -mv -Ov -o {vcf} 2>/dev/null",
                shell=True,
                check=True,
            )
            variants, _ = read_vcf(vcf)
            hit = next(
                (v for v in variants if abs(v.pos - (offset + 1)) <= 3),
                None,
            )
            results.append(
                {
                    "expected_af": af,
                    "depth": depth,
                    "called": hit is not None,
                    "observed_af": hit.allele_fraction if hit else None,
                    "zygosity": hit.zygosity.value if hit else None,
                }
            )
    (outdir / "reads_calibration.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8"
    )
    return results


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=("loh", "reads", "both"), default="loh")
    parser.add_argument("--reference", type=Path, default=None)
    parser.add_argument("--outdir", type=Path, default=Path("calibration"))
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    if args.mode in ("loh", "both"):
        for row in loh_mode(args.outdir):
            print(row)
    if args.mode in ("reads", "both"):
        if args.reference is None:
            raise SystemExit("--reference is required for reads mode")
        for row in reads_mode(args.reference, args.outdir):
            print(row)
    print(f"wrote results under {args.outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

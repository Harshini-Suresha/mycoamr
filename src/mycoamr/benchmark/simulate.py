"""Synthetic controls for the two calls the cohort depends on.

Heterozygosity is a statement about allele fraction; LOH is a statement about
heterozygous density along a chromosome. They fail in different ways, so they
are calibrated separately:

- :func:`simulate_reads` makes FASTQ at a known allele fraction and depth, to
  be aligned and called by the real pipeline. The question is whether the
  caller recovers the fraction it was given.
- :func:`simulate_loh_vcf` makes a variant file with a planted LOH tract. The
  question is whether the scanner finds that tract, and how much it calls
  outside it.

Neither is a result about the cohort. They are limits on what the cohort
numbers can mean.
"""

from __future__ import annotations

import gzip
import random
from pathlib import Path

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def simulate_reads(
    context: str,
    offset: int,
    alt: str,
    allele_fraction: float,
    depth: int,
    read_length: int = 150,
    error_rate: float = 0.001,
    seed: int = 20261210,
    reverse_half: bool = True,
) -> list[tuple[str, str, str]]:
    """Reads covering one locus at a known fraction.

    Every read covers the locus, so ``depth`` is the depth at the variant
    rather than an average that may not apply there. By default half the
    reads are reverse-complemented so the caller does not see a one-strand
    library; tests switch that off to count alleles directly.
    Errors are substitutions at ``error_rate`` and never at the variant base,
    so the expected fraction is exactly the requested one.
    """
    if not 0.0 <= allele_fraction <= 1.0:
        raise ValueError(f"allele fraction out of range: {allele_fraction}")
    if offset < 0 or offset >= len(context):
        raise ValueError(f"offset {offset} outside context of {len(context)}")
    if alt not in "ACGT":
        raise ValueError(f"alt must be one of ACGT, got {alt!r}")
    limit = len(context) - read_length
    low = max(0, offset - read_length + 1)
    high = min(offset, limit)
    if high < low:
        raise ValueError("context is shorter than one read around the locus")

    rng = random.Random(seed)
    alt_count = round(depth * allele_fraction)
    alt_positions = set(rng.sample(range(depth), alt_count))
    reads: list[tuple[str, str, str]] = []
    for i in range(depth):
        start = rng.randint(low, high)
        chunk = list(context[start : start + read_length])
        local = offset - start
        if i in alt_positions:
            chunk[local] = alt
        for j in range(len(chunk)):
            if j == local:
                continue
            if rng.random() < error_rate:
                choices = [b for b in "ACGT" if b != chunk[j]]
                chunk[j] = rng.choice(choices)
        sequence = "".join(chunk)
        if reverse_half and i % 2:
            sequence = reverse_complement(sequence)
        reads.append((f"sim{i}_{allele_fraction:.2f}_{depth}", sequence, "I" * read_length))
    return reads


def write_fastq(path: Path | str, reads: list[tuple[str, str, str]]) -> None:
    """Write FASTQ, gzipped when the name ends in ``.gz``."""
    text = "".join(
        f"@{name}\n{sequence}\n+\n{quality}\n"
        for name, sequence, quality in reads
    )
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "wt", encoding="ascii") as fh:
            fh.write(text)
    else:
        path.write_text(text, encoding="ascii")


def simulate_loh_vcf(
    path: Path | str,
    contig: str = "NC_032091.1",
    length: int = 8_000_000,
    tract: tuple[int, int] = (3_000_000, 5_000_000),
    het_per_kb: float = 1.0,
    residual_het: float = 0.02,
    seed: int = 20261210,
) -> dict[str, int | str]:
    """A VCF with heterozygous sites everywhere but a planted LOH tract.

    Background markers are spaced with jitter; inside the tract only
    ``residual_het`` of them survive, modelling the few heterozygous sites a
    real tract retains. Returns the truth used to score the scan.
    """
    if not 0 < tract[0] < tract[1] < length:
        raise ValueError("tract must lie inside the contig")
    rng = random.Random(seed)
    spacing = max(1, int(1_000 / het_per_kb))
    positions: list[tuple[int, bool]] = []
    pos = rng.randint(1, spacing)
    while pos < length:
        in_tract = tract[0] <= pos < tract[1]
        keep = (not in_tract) or (rng.random() < residual_het)
        if keep:
            positions.append((pos, in_tract))
        pos += max(1, spacing + rng.randint(-spacing // 2, spacing // 2))
    positions.sort()
    header = (
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID={contig},length={length}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSIM\n"
    )
    lines = []
    for pos, _ in positions:
        ref = rng.choice("ACGT")
        alt = rng.choice([b for b in "ACGT" if b != ref])
        lines.append(
            f"{contig}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:AD:DP\t"
            "0/1:10,10:20"
        )
    Path(path).write_text(header + "\n".join(lines) + "\n", encoding="ascii")
    return {
        "contig": contig,
        "length": length,
        "tract_start": tract[0],
        "tract_end": tract[1],
        "markers": len(positions),
    }


__all__ = [
    "reverse_complement",
    "simulate_loh_vcf",
    "simulate_reads",
    "write_fastq",
]

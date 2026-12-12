"""Read-backed phasing of variant pairs, using samtools mpileup read names.

For two heterozygous positions close enough to share reads, the reads
themselves say whether the two alternate alleles travel together (cis) or
apart (trans). This is the measurement the VCF lacks.

Produces a phased VCF that mycoamr can then read, so the library stays
pure-Python and does the interpretation while this does the measurement.
"""

import gzip
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from typing import IO

MAX_DISTANCE = 2000


def open_text(path: str | Path) -> IO[str]:
    """Open a VCF for reading, transparently handling gzip.

    The cohort's VCFs are bgzipped, and reading one as text raises
    UnicodeDecodeError at the first compressed byte -- after all the phasing
    work has already been done. Decompressing by suffix keeps the rewrite
    independent of the caller's file naming.
    """
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def write_phased_vcf(vcf_in, vcf_out, hap) -> int:
    """Rewrite the input VCF with the resolved pairs' genotypes phased.

    Only genotypes the reads actually resolved are touched; every other line
    passes through byte for byte. Returns the number of genotypes rewritten.
    """
    written = 0
    with open_text(vcf_in) as fi, open(vcf_out, "w", encoding="utf-8") as fo:
        for line in fi:
            if line.startswith("#"):
                fo.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            key = (f[0], int(f[1]))
            if key in hap:
                gt_fields = f[9].split(":")
                if gt_fields[0] in ("0/1", "1/0"):
                    gt_fields[0] = "1|0" if hap[key] == 0 else "0|1"
                    f[9] = ":".join(gt_fields)
                    written += 1
            fo.write("\t".join(f) + "\n")
    return written


def insert_size_stats(bam, sample=200_000):
    """Median and 90th-percentile template length, from the BAM itself.

    This sets the real limit on read-backed phasing. Two heterozygous sites
    can only be phased from short reads if one fragment spans both, so the
    reach is the fragment-length distribution -- not the read length, and not
    a number anyone picks. Measuring it turns "no shared reads" from a silent
    result into an explained one.
    """
    out = subprocess.run(
        ["samtools", "view", "-f", "66", bam],
        capture_output=True, text=True,
    )
    sizes = []
    for i, line in enumerate(out.stdout.splitlines()):
        if i >= sample:
            break
        f = line.split("\t")
        if len(f) > 8:
            try:
                t = abs(int(f[8]))
            except ValueError:
                continue
            if 0 < t < 100_000:
                sizes.append(t)
    if not sizes:
        return None, None
    sizes.sort()
    return sizes[len(sizes) // 2], sizes[int(len(sizes) * 0.9)]


def pileup_reads(bam, ref, chrom, pos):
    """Return {read_name: base} at a 1-based position.

    A read name can appear twice when both mates of a pair overlap the
    position. Keeping whichever came last would quietly accept a
    disagreement between the two mates, which is exactly the case where the
    base is least trustworthy, so a conflicting name is dropped instead.
    """
    out = subprocess.run(
        [
            "samtools", "mpileup", "-f", ref, "-r", f"{chrom}:{pos}-{pos}",
            "--output-QNAME", "-Q", "20", "-q", "20", "-A", bam,
        ],
        capture_output=True, text=True,
    )
    if out.returncode != 0 or not out.stdout.strip():
        return {}
    f = out.stdout.rstrip("\n").split("\t")
    if len(f) < 7:
        return {}
    refbase, bases, names = f[2].upper(), f[4], f[6].split(",")
    # strip pileup markup, keeping one symbol per read in order
    calls = []
    i = 0
    while i < len(bases):
        c = bases[i]
        if c == "^":
            i += 2
            continue
        if c == "$":
            i += 1
            continue
        if c in "+-":
            m = re.match(r"[+-](\d+)", bases[i:])
            if m:
                i += 1 + len(m.group(1)) + int(m.group(1))
                continue
        if c in ".,":
            calls.append(refbase)
        elif c.upper() in "ACGTN":
            calls.append(c.upper())
        elif c in "*#":
            calls.append("-")
        i += 1
    if len(calls) != len(names):
        return {}
    seen = {}
    conflicting = set()
    for name, call in zip(names, calls, strict=True):
        if name in seen and seen[name] != call:
            conflicting.add(name)
        seen[name] = call
    for name in conflicting:
        del seen[name]
    return seen


def phase_pair(bam, ref, chrom, pos_a, alt_a, pos_b, alt_b):
    """Count read support for each haplotype combination.

    Both mates of a fragment carry one read name, so an intersection on name
    links the two positions across the whole fragment, not merely within one
    read. That is what makes the reach the fragment length.
    """
    a = pileup_reads(bam, ref, chrom, pos_a)
    b = pileup_reads(bam, ref, chrom, pos_b)
    shared = set(a) & set(b)
    counts = defaultdict(int)
    for name in shared:
        ba, bb = a[name], b[name]
        if ba == "-" or bb == "-":
            continue
        counts[(ba == alt_a.upper(), bb == alt_b.upper())] += 1
    return counts, len(shared)


def classify(counts, min_reads=5):
    cis = counts[(True, True)] + counts[(False, False)]
    trans = counts[(True, False)] + counts[(False, True)]
    total = cis + trans
    if total < min_reads:
        return "insufficient", cis, trans, total
    frac = max(cis, trans) / total
    if frac < 0.8:
        return "ambiguous", cis, trans, total
    return ("cis" if cis > trans else "trans"), cis, trans, total


def main():
    if len(sys.argv) < 5:
        print(
            "usage: readbacked_phase.py BAM REF VCF_IN VCF_OUT "
            "[GENE,GENE,...]\n\n"
            "Measures phase from the reads for heterozygous variant pairs in "
            "the named genes\nand writes a phased VCF that mycoamr can read. "
            "Needs samtools on PATH.",
            file=sys.stderr,
        )
        raise SystemExit(2)
    bam, ref, vcf_in, vcf_out = sys.argv[1:5]
    target_genes = (
        set(sys.argv[5].split(",")) if len(sys.argv) > 5 else None
    )
    from mycoamr.model import Zygosity
    from mycoamr.panels import canonical_gene
    from mycoamr.variants import read_vcf

    med, p90 = insert_size_stats(bam)
    if med:
        print(
            f"fragment length: median {med} bp, 90th percentile {p90} bp.\n"
            f"Two heterozygous sites can be phased from these reads only if "
            f"one fragment spans both,\nso pairs much further apart than "
            f"{p90} bp are beyond reach -- a property of the library, not a "
            f"failure of the method.",
            file=sys.stderr,
        )

    variants, _ = read_vcf(vcf_in)
    by_gene = defaultdict(list)
    for v in variants:
        if v.zygosity is not Zygosity.HETEROZYGOUS:
            continue
        for c in v.consequences:
            if c.substitution is None or not c.gene:
                continue
            g = canonical_gene(c.gene, "Candida albicans")
            if target_genes is None or g in target_genes:
                by_gene[g].append(v)
                break

    print(f"{'gene':8} {'pair':28} {'dist':>6} {'cis':>5} {'trans':>6} {'reads':>6}  verdict")
    print("-" * 78)
    decisions = {}
    unreachable = []
    for gene, group in sorted(by_gene.items()):
        group.sort(key=lambda v: v.pos)
        for i in range(len(group) - 1):
            a, b = group[i], group[i + 1]
            if a.chrom != b.chrom or b.pos - a.pos > MAX_DISTANCE:
                continue
            counts, shared = phase_pair(
                bam, ref, a.chrom, a.pos, a.alt, b.pos, b.alt
            )
            verdict, cis, trans, total = classify(counts)
            label = f"{a.pos}/{b.pos}"
            print(
                f"{gene:8} {label:28} {b.pos-a.pos:>6} {cis:>5} {trans:>6} "
                f"{total:>6}  {verdict}"
            )
            if verdict in ("cis", "trans"):
                decisions[(a.chrom, a.pos, b.pos)] = verdict
            elif verdict == "insufficient" and med:
                dist = abs(b.pos - a.pos)
                reach = "within" if dist <= p90 else "beyond"
                unreachable.append((a.chrom, a.pos, b.pos, dist, reach))

    if unreachable:
        print(
            f"\n{len(unreachable)} pair(s) had too few shared reads:",
            file=sys.stderr,
        )
        for chrom, pa, pb, dist, reach in unreachable:
            print(
                f"  {chrom}:{pa}-{pb}  {dist} bp apart, {reach} the "
                f"{p90} bp fragment reach",
                file=sys.stderr,
            )

    # write a phased VCF: assign haplotypes gene by gene from the decisions
    hap = {}
    for _gene, group in sorted(by_gene.items()):
        group.sort(key=lambda v: v.pos)
        if not group:
            continue
        hap[(group[0].chrom, group[0].pos)] = 0
        for i in range(len(group) - 1):
            a, b = group[i], group[i + 1]
            key = (a.chrom, a.pos, b.pos)
            prev = hap.get((a.chrom, a.pos))
            if key in decisions and prev is not None:
                hap[(b.chrom, b.pos)] = (
                    prev if decisions[key] == "cis" else 1 - prev
                )

    written = write_phased_vcf(vcf_in, vcf_out, hap)
    print("-" * 78)
    print(f"phased {written} genotypes -> {vcf_out}")


if __name__ == "__main__":
    main()

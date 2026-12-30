"""Derive true phase for v1.50 from two long-read haplotype assemblies.

A phased diploid assembly deposits one homologue as the primary assembly and
the other as haplotigs. Aligning both to the same reference tells us, at every
position both cover, which base each homologue carries. Two heterozygous sites
are in *cis* when their non-reference alleles sit on the same homologue and in
*trans* when they sit on opposite ones.

This is phase determined from PacBio reads and an assembler, using none of the
short-read evidence mycoamr uses, which is what makes it an orthogonal check
rather than another short-read comparison.

What it is not: ground truth in an absolute sense. FALCON-Unzip infers the
phasing and can switch haplotypes, and the published assemblies phase 84-92%
of the genome. Registered as such in ANALYSIS_PLAN.md under v1.50.

Usage (paths are arguments; the assemblies are downloaded data and live
elsewhere):

    python examples/v150_assembly_phase_truth.py \
        --hap-a <primary>.paf --hap-b <haplotigs>.paf \
        --ref data/reference/calb.fa --out truth.json
"""

from __future__ import annotations

import argparse
import json
import pathlib
import re
from collections import defaultdict
from typing import Any

MAX_DISTANCE = 600          # the window this paper measures, registered
CS_TOKEN = re.compile(r"(:\d+|\*[a-z][a-z]|\+[a-z]+|-[a-z]+)")


def read_reference(path: pathlib.Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = None
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in seqs.items()}


def parse_paf(path: pathlib.Path) -> tuple[dict[str, dict[int, str]],
                                           dict[str, list[tuple[int, int]]]]:
    """``(substitutions, covered)`` keyed by reference contig.

    Substitutions map a 0-based reference position to the base this haplotype
    carries there. ``covered`` holds the reference intervals the haplotype
    aligns over, so a position inside one with no substitution carries the
    reference base.
    """
    subs: dict[str, dict[int, str]] = defaultdict(dict)
    covered: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with path.open() as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            chrom, tstart, tend = f[5], int(f[7]), int(f[8])
            cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), None)
            if cs is None:
                continue
            covered[chrom].append((tstart, tend))
            pos = tstart
            for tok in CS_TOKEN.findall(cs):
                if tok[0] == ":":
                    pos += int(tok[1:])
                elif tok[0] == "*":
                    subs[chrom][pos] = tok[2].upper()
                    pos += 1
                elif tok[0] == "-":
                    pos += len(tok) - 1
                # "+" consumes query only
    return subs, covered


def covered_once(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Intervals covered by exactly one alignment.

    A position under two alignments is ambiguous about which homologue the
    base belongs to, so it is dropped rather than guessed.
    """
    events: list[tuple[int, int]] = []
    for a, b in intervals:
        events.append((a, 1))
        events.append((b, -1))
    events.sort()
    out: list[tuple[int, int]] = []
    depth = 0
    start = 0
    for pos, delta in events:
        if depth == 1 and pos > start:
            out.append((start, pos))
        depth += delta
        if depth == 1:
            start = pos
    return out


def in_any(sorted_iv: list[tuple[int, int]], pos: int) -> bool:
    lo, hi = 0, len(sorted_iv) - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        a, b = sorted_iv[mid]
        if pos < a:
            hi = mid - 1
        elif pos >= b:
            lo = mid + 1
        else:
            return True
    return False


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--hap-a", type=pathlib.Path, required=True)
    ap.add_argument("--hap-b", type=pathlib.Path, required=True)
    ap.add_argument("--ref", type=pathlib.Path, required=True)
    ap.add_argument("--out", type=pathlib.Path, required=True)
    args = ap.parse_args()

    ref = read_reference(args.ref)
    ref_bases = sum(len(s) for s in ref.values())
    subs_a, cov_a = parse_paf(args.hap_a)
    subs_b, cov_b = parse_paf(args.hap_b)

    once_a = {c: covered_once(v) for c, v in cov_a.items()}
    once_b = {c: covered_once(v) for c, v in cov_b.items()}
    both_bp = 0
    het: dict[str, list[tuple[int, str]]] = defaultdict(list)

    for chrom, seq in ref.items():
        ia, ib = once_a.get(chrom, []), once_b.get(chrom, [])
        if not ia or not ib:
            continue
        # Positions either haplotype calls different from the reference are the
        # only candidates; everywhere else both carry the reference base and
        # the site is homozygous reference.
        cand = set(subs_a.get(chrom, {})) | set(subs_b.get(chrom, {}))
        for a, b in ia:
            for c, d in ib:
                both_bp += max(0, min(b, d) - max(a, c))
        for pos in sorted(cand):
            if pos >= len(seq):
                continue
            if not (in_any(ia, pos) and in_any(ib, pos)):
                continue
            rb = seq[pos].upper()
            ba = subs_a.get(chrom, {}).get(pos, rb)
            bb = subs_b.get(chrom, {}).get(pos, rb)
            if ba == bb:
                continue                      # homozygous, reference or not
            if rb not in (ba, bb):
                continue                      # two non-reference alleles
            if ba not in "ACGT" or bb not in "ACGT":
                continue
            # Which homologue carries the non-reference allele.
            het[chrom].append((pos, "A" if bb == rb else "B"))

    pairs = {"cis": 0, "trans": 0}
    per_chrom: dict[str, dict[str, int]] = {}
    for chrom, rows in het.items():
        rows.sort()
        c = t = 0
        for i, (pi, hi_) in enumerate(rows):
            for pj, hj in rows[i + 1:]:
                if pj - pi > MAX_DISTANCE:
                    break
                if hi_ == hj:
                    c += 1
                else:
                    t += 1
        per_chrom[chrom] = {"het_sites": len(rows), "cis": c, "trans": t}
        pairs["cis"] += c
        pairs["trans"] += t

    n = pairs["cis"] + pairs["trans"]
    result: dict[str, Any] = {
        "endpoint": "v1.50 truth",
        "max_distance_bp": MAX_DISTANCE,
        "reference_bases": ref_bases,
        "bases_covered_once_by_both": both_bp,
        "fraction_covered": both_bp / ref_bases if ref_bases else 0.0,
        "het_sites": sum(len(v) for v in het.values()),
        "pairs_resolved": n,
        "cis_pairs": pairs["cis"],
        "trans_pairs": pairs["trans"],
        "p_trans": (pairs["trans"] / n) if n else None,
        "per_chrom": per_chrom,
        "caveat": (
            "Phase inferred by FALCON-Unzip from PacBio reads, not absolute "
            "truth; haplotype switches are possible and the published "
            "assemblies phase 84-92% of the genome. Positions under more than "
            "one alignment of either haplotype are dropped as ambiguous."
        ),
        "p_trans_is_not_comparable_to_section_3_3": (
            "This p_trans is over every assembly-resolved pair within "
            "600 bp, with no cap on how many heterozygous sites separate "
            "them. The asymptotes in Section 3.3 are fitted over pairs at "
            "most 8 het-site steps apart that the reads themselves resolve, "
            "which is a different and much more strongly linked population. "
            "The two numbers answer different questions and must not be "
            "quoted against each other; score_v150_assembly_phase.py builds "
            "one pair set from the called sites and judges it twice, which "
            "is the comparison v1.50 registered."
        ),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(f"covered by both, once: {both_bp:,} bp "
          f"({100 * both_bp / ref_bases:.1f}% of {ref_bases:,})")
    print(f"heterozygous sites: {result['het_sites']:,}")
    if n:
        print(f"pairs within {MAX_DISTANCE} bp: {n:,} "
              f"(cis {pairs['cis']:,}, trans {pairs['trans']:,})")
        print(f"assembly p_trans = {result['p_trans']:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

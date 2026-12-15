"""Measure P(trans | both heterozygous) against distance and het-site steps.

    python examples/measure_trans_prior.py \
        --bam data/batch4/bam/SRR1542425.bam \
        --vcf data/batch4/vcf/SRR1542425.csq.vcf.gz \
        --ref data/reference/calb.fa \
        --run SRR1542425 --out data/validation/trans_prior_SRR1542425.json \
        [--max-distance 600] [--max-steps 8]

This is the measurement behind the distance/step-aware trans prior in
``mycoamr.zygosity.buffering`` and the executable half of
``docs/LONGREAD_VALIDATION_PLAN.md``: pairs of heterozygous sites are
phased by co-occurrence on individual reads/fragments (samtools mpileup
read names, the same logic as ``examples/readbacked_phase.py``), one
mpileup pass per chromosome. Short-read BAMs reach ~one fragment length;
a long-read BAM (minimap2-mapped ONT/PacBio, SC5314 in the plan) reaches
kilobases with ``--max-distance 20000`` — the script does not care which.

For every pair of heterozygous sites with ``steps`` het-site intervals
between them (1 = adjacent het sites) within ``--max-distance``, the
reads covering both sites vote cis (alt alleles travel together) or
trans (they do not). Pairs need >= --min-reads shared reads and a
--min-majority share for one configuration to be called; the rest are
counted as insufficient/ambiguous, never silently dropped. Counts are
written aggregated by (distance, steps) — genome-wide and for the
same-coding-gene subset buffering actually consumes — plus the verdict
totals, so the JSON stays small and the fit in
``mycoamr.benchmark.buffering_calibration.fit_trans_switch_models`` is a
pure function of it.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

MAX_DISTANCE_DEFAULT = 600
MAX_STEPS_DEFAULT = 8


def _parse_bases(bases: str, refbase: str) -> list[str]:
    """One base per read from a pileup string (markup stripped)."""
    calls: list[str] = []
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
    return calls


def _classify(cis: int, trans: int, min_reads: int, min_majority: float) -> str:
    total = cis + trans
    if total < min_reads:
        return "insufficient"
    if max(cis, trans) / total < min_majority:
        return "ambiguous"
    return "cis" if cis > trans else "trans"


def measure(
    bam: str,
    vcf: str,
    ref: str,
    *,
    max_distance: int = MAX_DISTANCE_DEFAULT,
    max_steps: int = MAX_STEPS_DEFAULT,
    min_reads: int = 5,
    min_majority: float = 0.8,
) -> dict:
    from mycoamr.model import Zygosity
    from mycoamr.panels import canonical_gene
    from mycoamr.variants import read_vcf

    variants, _report = read_vcf(vcf)
    hets = [v for v in variants if v.zygosity is Zygosity.HETEROZYGOUS]

    def gene_of(variant) -> str | None:
        for cons in variant.consequences:
            if cons.gene and cons.substitution is not None:
                return canonical_gene(cons.gene, "Candida albicans")
        return None

    gene_by_pos = {
        (v.chrom, v.pos): gene_of(v) for v in hets if gene_of(v) is not None
    }
    by_chrom: dict[str, list] = defaultdict(list)
    for v in hets:
        by_chrom[v.chrom].append(v)

    # (distance, steps) -> [cis, trans, ambiguous, insufficient]
    genomewide: dict[tuple[int, int], Counter] = defaultdict(Counter)
    same_gene: dict[tuple[int, int], Counter] = defaultdict(Counter)

    for chrom, group in sorted(by_chrom.items()):
        group.sort(key=lambda v: v.pos)
        with tempfile.NamedTemporaryFile(
            "w", suffix=".pos", delete=False
        ) as fh:
            for v in group:
                fh.write(f"{chrom}\t{v.pos}\n")
            posfile = fh.name
        try:
            out = subprocess.run(
                [
                    "samtools", "mpileup", "-f", ref, "-l", posfile,
                    "--output-QNAME", "-Q", "20", "-q", "20", "-A", bam,
                ],
                capture_output=True,
                text=True,
            )
        finally:
            Path(posfile).unlink(missing_ok=True)
        if out.returncode != 0:
            raise RuntimeError(f"samtools mpileup failed for {chrom}: {out.stderr[:500]}")

        # position -> {read name: base}; a name whose two mates disagree
        # at a site is dropped at that site (same rule as readbacked_phase).
        at: dict[int, dict[str, str]] = defaultdict(dict)
        conflict: dict[int, set[str]] = defaultdict(set)
        for line in out.stdout.splitlines():
            fields = line.split("\t")
            if len(fields) < 7:
                continue
            pos = int(fields[1])
            calls = _parse_bases(fields[4], fields[2].upper())
            names = fields[6].split(",")
            if len(calls) != len(names):
                continue
            site = at[pos]
            for name, call in zip(names, calls, strict=True):
                if name in conflict[pos]:
                    continue
                if name in site and site[name] != call:
                    conflict[pos].add(name)
                    del site[name]
                else:
                    site[name] = call

        for steps in range(1, max_steps + 1):
            for i in range(len(group) - steps):
                a, b = group[i], group[i + steps]
                dist = b.pos - a.pos
                if dist <= 0 or dist > max_distance:
                    continue
                da, db = at.get(a.pos, {}), at.get(b.pos, {})
                cis = trans = 0
                for name, ba in da.items():
                    bb = db.get(name)
                    if bb is None or ba == "-" or bb == "-":
                        continue
                    if (ba == a.alt.upper()) == (bb == b.alt.upper()):
                        cis += 1
                    else:
                        trans += 1
                verdict = _classify(cis, trans, min_reads, min_majority)
                genomewide[(dist, steps)][verdict] += 1
                ga = gene_by_pos.get((a.chrom, a.pos))
                if ga is not None and ga == gene_by_pos.get((b.chrom, b.pos)):
                    same_gene[(dist, steps)][verdict] += 1
        print(f"{chrom}: done", file=sys.stderr)

    def dump(table: dict) -> list[dict]:
        rows = []
        for (dist, steps), counts in sorted(table.items()):
            rows.append(
                {
                    "distance_bp": dist,
                    "steps": steps,
                    "cis": counts["cis"],
                    "trans": counts["trans"],
                    "ambiguous": counts["ambiguous"],
                    "insufficient": counts["insufficient"],
                }
            )
        return rows

    return {
        "bam": bam,
        "vcf": vcf,
        "ref": ref,
        "max_distance": max_distance,
        "max_steps": max_steps,
        "min_reads": min_reads,
        "min_majority": min_majority,
        "n_het_sites": len(hets),
        "genomewide": dump(genomewide),
        "same_gene_coding": dump(same_gene),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--ref", default="data/reference/calb.fa")
    parser.add_argument("--run", default=None, help="label stored in the JSON")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--max-distance", type=int, default=MAX_DISTANCE_DEFAULT)
    parser.add_argument("--max-steps", type=int, default=MAX_STEPS_DEFAULT)
    parser.add_argument("--min-reads", type=int, default=5)
    parser.add_argument("--min-majority", type=float, default=0.8)
    args = parser.parse_args(argv)

    result = measure(
        args.bam,
        args.vcf,
        args.ref,
        max_distance=args.max_distance,
        max_steps=args.max_steps,
        min_reads=args.min_reads,
        min_majority=args.min_majority,
    )
    result["run"] = args.run or Path(args.bam).stem
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    for label in ("genomewide", "same_gene_coding"):
        by_steps: dict[int, Counter] = defaultdict(Counter)
        for row in result[label]:
            by_steps[row["steps"]].update(
                {k: row[k] for k in ("cis", "trans", "ambiguous", "insufficient")}
            )
        print(f"{result['run']} {label}:")
        for steps in sorted(by_steps):
            c = by_steps[steps]
            tot = c["cis"] + c["trans"]
            frac = c["trans"] / tot if tot else 0.0
            print(
                f"  steps={steps}: cis={c['cis']} trans={c['trans']} "
                f"frac={frac:.3f} ambiguous={c['ambiguous']} "
                f"insufficient={c['insufficient']}"
            )
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Measure P(trans | both heterozygous) against distance and het-site steps.

    python examples/measure_trans_prior.py \
        --bam data/batch4/bam/SRR1542425.bam \
        --vcf data/batch4/vcf/SRR1542425.csq.vcf.gz \
        --ref data/reference/calb.fa \
        --run SRR1542425 --out data/validation/trans_prior_SRR1542425.json \
        [--max-distance 600] [--max-steps 8] \
        [--min-base-qual 20] [--min-map-qual 20]

This is the measurement behind the distance/step-aware trans prior in
``mycoamr.zygosity.buffering`` and the executable half of
``docs/LONGREAD_VALIDATION_PLAN.md``: pairs of heterozygous sites are
phased by co-occurrence on individual reads/fragments (samtools mpileup
read names, the same logic as ``examples/readbacked_phase.py``), one
mpileup pass per chromosome. Short-read BAMs reach ~one fragment length;
a long-read BAM (minimap2-mapped ONT/PacBio, SC5314 in the plan) reaches
kilobases with ``--max-distance 20000`` — the script does not care which.
ONT R9.4.1 bases run at lower qualities than Illumina (median ≈Q19 in
the SC5314 pilot), so long-read runs should relax the pileup quality
filters (e.g. ``--min-base-qual 10``); the defaults preserve the
short-read measurement exactly. Chromosomes are independent, so
``--jobs N`` measures them concurrently and the counts are identical
to the sequential run — but each concurrent worker holds one
chromosome's phasing dict in RAM, so on a 16 GB machine keep
``--jobs 1`` (or 2) for deep long-read BAMs: higher values
swap-thrash the machine (observed 2026-12-15, ONT SC5314 at 184x).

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


def _pairs_for_chrom(payload):
    """Resolved-pair counters for one chromosome (mpileup + phasing).

    ``payload`` is ``(chrom, sites, bam, ref, max_distance, max_steps,
    min_reads, min_majority, min_base_qual, min_map_qual, no_baq,
    max_depth)`` with
    ``sites`` a position-sorted list of ``(pos, alt, gene)`` tuples.
    Returns ``(chrom, genomewide_items, same_gene_items)`` where each
    items list is ``[((distance_bp, steps), {verdict: count}), ...]``.
    Top-level so chromosomes can be measured in worker processes
    (``--jobs``): per-chromosome mpileup at long-read depth dominates
    the runtime, and chromosomes are independent.
    """
    (
        chrom,
        sites,
        bam,
        ref,
        max_distance,
        max_steps,
        min_reads,
        min_majority,
        min_base_qual,
        min_map_qual,
        no_baq,
        max_depth,
    ) = payload
    with tempfile.NamedTemporaryFile("w", suffix=".pos", delete=False) as fh:
        for pos, _alt, _gene in sites:
            fh.write(f"{chrom}\t{pos}\n")
        posfile = fh.name
    # position -> {read name: base}; a name whose two mates disagree
    # at a site is dropped at that site (same rule as readbacked_phase).
    at: dict[int, dict[str, str]] = defaultdict(dict)
    conflict: dict[int, set[str]] = defaultdict(set)

    # Stream mpileup line-by-line instead of capture_output=True: the
    # latter materialises a whole chromosome's pileup in RAM (hundreds
    # of MB at long-read depth, before parsing starts), and splitlines()
    # copies it again. stderr goes to a scratch file so a chatty
    # samtools cannot deadlock on a full pipe while stdout drains.
    with tempfile.TemporaryFile("w+") as err:
        # -B/--no-BAQ matters on long reads: BAQ's per-read HMM over
        # multi-kb reads is catastrophically slow and memory-hungry
        # (single-position ONT mpileup: >120 s with BAQ, 0.09 s with -B,
        # measured 2026-12-15). Short-read runs keep BAQ (the default) so
        # the shipped short-read measurement is unchanged.
        mpileup_cmd = [
            "samtools", "mpileup",
            *(["-B"] if no_baq else []),
            "-f", ref, "-l", posfile,
            "--output-QNAME", "-Q", str(min_base_qual),
            "-q", str(min_map_qual),
            *(["-d", str(max_depth)] if max_depth else []),
            "-A", bam,
        ]
        proc = subprocess.Popen(
            mpileup_cmd,
            stdout=subprocess.PIPE,
            stderr=err,
            text=True,
        )
        assert proc.stdout is not None
        for line in proc.stdout:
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

        returncode = proc.wait()
        Path(posfile).unlink(missing_ok=True)
        if returncode != 0:
            err.seek(0)
            raise RuntimeError(
                f"samtools mpileup failed for {chrom}: {err.read()[:500]}"
            )

    genomewide: dict[tuple[int, int], Counter] = defaultdict(Counter)
    same_gene: dict[tuple[int, int], Counter] = defaultdict(Counter)
    for steps in range(1, max_steps + 1):
        for i in range(len(sites) - steps):
            a_pos, a_alt, a_gene = sites[i]
            b_pos, b_alt, b_gene = sites[i + steps]
            dist = b_pos - a_pos
            if dist <= 0 or dist > max_distance:
                continue
            da, db = at.get(a_pos, {}), at.get(b_pos, {})
            cis = trans = 0
            for name, ba in da.items():
                bb = db.get(name)
                if bb is None or ba == "-" or bb == "-":
                    continue
                if (ba == a_alt) == (bb == b_alt):
                    cis += 1
                else:
                    trans += 1
            verdict = _classify(cis, trans, min_reads, min_majority)
            genomewide[(dist, steps)][verdict] += 1
            if a_gene is not None and a_gene == b_gene:
                same_gene[(dist, steps)][verdict] += 1
    return (
        chrom,
        [(key, dict(counts)) for key, counts in genomewide.items()],
        [(key, dict(counts)) for key, counts in same_gene.items()],
    )


def measure(
    bam: str,
    vcf: str,
    ref: str,
    *,
    max_distance: int = MAX_DISTANCE_DEFAULT,
    max_steps: int = MAX_STEPS_DEFAULT,
    min_reads: int = 5,
    min_majority: float = 0.8,
    min_base_qual: int = 20,
    min_map_qual: int = 20,
    jobs: int = 1,
    no_baq: bool = False,
    max_depth: int = 0,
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

    payloads = []
    for chrom, group in sorted(by_chrom.items()):
        group.sort(key=lambda v: v.pos)
        sites = [
            (
                v.pos,
                v.alt.upper(),
                gene_by_pos.get((v.chrom, v.pos)),
            )
            for v in group
        ]
        payloads.append(
            (
                chrom,
                sites,
                bam,
                ref,
                max_distance,
                max_steps,
                min_reads,
                min_majority,
                min_base_qual,
                min_map_qual,
                no_baq,
                max_depth,
            )
        )

    def absorb(result) -> None:
        chrom_done, gw_items, sg_items = result
        for key, counts in gw_items:
            genomewide[key].update(counts)
        for key, counts in sg_items:
            same_gene[key].update(counts)
        print(f"{chrom_done}: done", file=sys.stderr)

    if jobs and jobs > 1:
        if jobs > 2:
            print(
                f"warning: --jobs {jobs}: each worker holds a full "
                "chromosome's phasing dict in RAM; on a 16 GB machine "
                "this can swap-thrash (see module docstring) — "
                "--jobs 1 or 2 is safer for deep BAMs",
                file=sys.stderr,
            )
        from concurrent.futures import ProcessPoolExecutor

        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for result in pool.map(_pairs_for_chrom, payloads):
                absorb(result)
    else:
        for payload in payloads:
            absorb(_pairs_for_chrom(payload))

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
        "min_base_qual": min_base_qual,
        "min_map_qual": min_map_qual,
        "jobs": jobs,
        "no_baq": no_baq,
        "max_depth": max_depth,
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
    parser.add_argument("--min-base-qual", type=int, default=20)
    parser.add_argument("--min-map-qual", type=int, default=20)
    parser.add_argument(
        "--no-baq", action="store_true",
        help="pass -B to samtools mpileup (required for long reads; "
        "BAQ over multi-kb reads is extremely slow/memory-hungry)",
    )
    parser.add_argument(
        "--max-depth", type=int, default=0,
        help="samtools mpileup -d depth cap (0 = samtools default 8000)",
    )
    parser.add_argument(
        "--jobs", type=int, default=1,
        help="chromosomes measured concurrently; each worker holds a "
        "full chromosome in RAM — keep 1-2 on 16 GB machines",
    )
    args = parser.parse_args(argv)

    result = measure(
        args.bam,
        args.vcf,
        args.ref,
        max_distance=args.max_distance,
        max_steps=args.max_steps,
        min_reads=args.min_reads,
        min_majority=args.min_majority,
        min_base_qual=args.min_base_qual,
        min_map_qual=args.min_map_qual,
        jobs=args.jobs,
        no_baq=args.no_baq,
        max_depth=args.max_depth,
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

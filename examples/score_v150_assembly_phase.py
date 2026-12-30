"""Score ANALYSIS_PLAN.md v1.50: phase against a long-read phased assembly.

One pair set, two verdicts. The pairs are the ones mycoamr itself would
consider -- heterozygous calls from the short-read VCF, within the same
600 bp and 8 het-site-step window the library uses everywhere -- and each pair
is judged twice: once from the reads, by the library's own classifier, and
once from the two haplotype assemblies.

Building the pair set from the *called* sites matters. A set built from the
assembly's own heterozygous sites with no step cap is a different population
and its trans fraction is not comparable to the numbers in Section 3.3; mixing
the two would compare a method against a different question.

Read-backed verdicts come from ``mycoamr.zygosity.calibrate``'s own
``_parse_bases`` and ``_classify``, imported rather than reimplemented, so
"what mycoamr says" is what the shipped library says.

The thresholds are fixed by the registration and are not arguments:

* NOT EVALUABLE below 10,000 assembly-resolved pairs, or below 60% of the
  reference covered once by both haplotypes;
* primary -- agreement at least 0.90 where both the assembly and the reads
  resolve a pair;
* secondary -- where the assembly resolves and the reads cannot, the trans
  fraction's 95% CI upper bound is below 0.25;
* tertiary -- that fraction falls inside [0.070, 0.130].
"""

from __future__ import annotations

import argparse
import json
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from v150_assembly_phase_truth import (
    covered_once,
    in_any,
    parse_paf,
    read_reference,
)

from mycoamr.zygosity.calibrate import (
    MAX_DISTANCE_DEFAULT,
    MAX_STEPS_DEFAULT,
    _classify,
    _parse_bases,
)

MIN_READS = 2
MIN_MAJORITY = 0.8
MIN_PAIRS = 10_000          # registered evaluability floor
MIN_COVERAGE = 0.60         # registered evaluability floor
AGREEMENT = 0.90            # primary, registered
CI_UPPER_BOUND = 0.25       # secondary, registered
WINDOW = (0.070, 0.130)     # tertiary, registered


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    p = k / n
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return centre - half, centre + half


def het_sites(vcf: pathlib.Path) -> dict[str, list[tuple[int, str]]]:
    """Biallelic heterozygous SNV calls, as ``chrom -> [(pos, alt), ...]``."""
    out: dict[str, list[tuple[int, str]]] = defaultdict(list)
    cmd = ["bcftools", "query", "-i",
           'GT="het" && N_ALT=1 && TYPE="snp"',
           "-f", "%CHROM\t%POS\t%ALT\n", str(vcf)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    for line in res.stdout.splitlines():
        chrom, pos, alt = line.split("\t")
        if len(alt) == 1:
            out[chrom].append((int(pos), alt.upper()))
    for v in out.values():
        v.sort()
    return out


def read_verdicts(chrom: str, sites: list[tuple[int, str]],
                  bam: pathlib.Path, ref: pathlib.Path,
                  ) -> dict[tuple[int, int], str]:
    """``(a_pos, b_pos) -> verdict`` from the reads, by the library's rules."""
    with tempfile.NamedTemporaryFile("w", suffix=".pos", delete=False) as fh:
        for pos, _alt in sites:
            fh.write(f"{chrom}\t{pos}\n")
        posfile = fh.name
    at: dict[int, dict[str, str]] = defaultdict(dict)
    conflict: dict[int, set[str]] = defaultdict(set)
    cmd = ["samtools", "mpileup", "-f", str(ref), "-l", posfile,
           "--output-QNAME", "-Q", "20", "-q", "20",
           "-d", "300", "-A", str(bam)]
    with tempfile.TemporaryFile("w+") as err:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err,
                                text=True)
        assert proc.stdout is not None
        for line in proc.stdout:
            f = line.split("\t")
            if len(f) < 7:
                continue
            pos = int(f[1])
            calls = _parse_bases(f[4], f[2].upper())
            names = f[6].rstrip("\n").split(",")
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
        if proc.wait() != 0:
            err.seek(0)
            raise RuntimeError(f"mpileup failed on {chrom}: {err.read()[:400]}")
    pathlib.Path(posfile).unlink(missing_ok=True)

    verdicts: dict[tuple[int, int], str] = {}
    for steps in range(1, MAX_STEPS_DEFAULT + 1):
        for i in range(len(sites) - steps):
            a_pos, a_alt = sites[i]
            b_pos, b_alt = sites[i + steps]
            dist = b_pos - a_pos
            if dist <= 0 or dist > MAX_DISTANCE_DEFAULT:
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
            verdicts[(a_pos, b_pos)] = _classify(
                cis, trans, MIN_READS, MIN_MAJORITY)
    return verdicts


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--hap-a", type=pathlib.Path, required=True)
    ap.add_argument("--hap-b", type=pathlib.Path, required=True)
    ap.add_argument("--ref", type=pathlib.Path, required=True)
    ap.add_argument("--bam", type=pathlib.Path, required=True)
    ap.add_argument("--vcf", type=pathlib.Path, required=True)
    ap.add_argument("--out", type=pathlib.Path, required=True)
    args = ap.parse_args()

    ref = read_reference(args.ref)
    ref_bases = sum(len(s) for s in ref.values())
    subs_a, cov_a = parse_paf(args.hap_a)
    subs_b, cov_b = parse_paf(args.hap_b)
    once_a = {c: covered_once(v) for c, v in cov_a.items()}
    once_b = {c: covered_once(v) for c, v in cov_b.items()}

    both_bp = 0
    for chrom in ref:
        ia, ib = once_a.get(chrom, []), once_b.get(chrom, [])
        for a, b in ia:
            for c, d in ib:
                both_bp += max(0, min(b, d) - max(a, c))
    coverage = both_bp / ref_bases if ref_bases else 0.0

    calls = het_sites(args.vcf)
    agree = disagree = 0
    unresolved: Counter[str] = Counter()
    pair_states: Counter[str] = Counter()

    for chrom, sites in calls.items():
        if chrom not in ref:
            continue
        ia, ib = once_a.get(chrom, []), once_b.get(chrom, [])
        if not ia or not ib:
            continue
        seq = ref[chrom]
        # Which homologue carries the non-reference allele, where the
        # assemblies say anything unambiguous at all.
        hap: dict[int, str] = {}
        for pos, alt in sites:
            p0 = pos - 1
            if p0 >= len(seq) or not (in_any(ia, p0) and in_any(ib, p0)):
                continue
            rb = seq[p0].upper()
            ba = subs_a.get(chrom, {}).get(p0, rb)
            bb = subs_b.get(chrom, {}).get(p0, rb)
            if ba == bb or rb not in (ba, bb):
                continue
            carrier = "A" if bb == rb else "B"
            if (ba if carrier == "A" else bb) != alt:
                continue      # assemblies carry a different allele than called
            hap[pos] = carrier

        reads = read_verdicts(chrom, sites, args.bam, args.ref)
        for (a_pos, b_pos), verdict in reads.items():
            if a_pos not in hap or b_pos not in hap:
                pair_states["assembly_unresolved"] += 1
                continue
            truth = "cis" if hap[a_pos] == hap[b_pos] else "trans"
            if verdict in ("cis", "trans"):
                pair_states["both_resolved"] += 1
                if verdict == truth:
                    agree += 1
                else:
                    disagree += 1
            else:
                pair_states[f"reads_{verdict}"] += 1
                unresolved[truth] += 1

    both = agree + disagree
    n_un = unresolved["cis"] + unresolved["trans"]
    result: dict = {
        "endpoint": "v1.50",
        "criteria": {
            "min_pairs": MIN_PAIRS, "min_coverage": MIN_COVERAGE,
            "agreement": AGREEMENT, "ci_upper_bound": CI_UPPER_BOUND,
            "window": list(WINDOW),
        },
        "reference_bases": ref_bases,
        "bases_covered_once_by_both": both_bp,
        "fraction_covered": coverage,
        "pair_states": dict(pair_states),
        "pairs_both_resolved": both,
        "pairs_assembly_only": n_un,
    }
    resolved_total = both + n_un
    if resolved_total < MIN_PAIRS or coverage < MIN_COVERAGE:
        result["evaluable"] = False
        result["verdict"] = "NOT EVALUABLE"
    else:
        acc = agree / both if both else 0.0
        primary = acc >= AGREEMENT
        lo = hi = point = None
        secondary = tertiary = False
        if n_un:
            point = unresolved["trans"] / n_un
            lo, hi = wilson(unresolved["trans"], n_un)
            secondary = hi < CI_UPPER_BOUND
            tertiary = WINDOW[0] <= point <= WINDOW[1]
        result.update({
            "evaluable": True,
            "agreement": acc, "agree": agree, "disagree": disagree,
            "primary_met": primary,
            "unresolved_cis": unresolved["cis"],
            "unresolved_trans": unresolved["trans"],
            "unresolved_p_trans": point,
            "unresolved_ci95": [lo, hi],
            "secondary_met": secondary,
            "tertiary_met": tertiary,
            "verdict": (
                "all three met" if primary and secondary and tertiary
                else "primary and secondary met, tertiary failed"
                if primary and secondary
                else "primary met, secondary failed" if primary
                else "primary failed"),
        })

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(f"coverage {100 * coverage:.1f}%  pair states {dict(pair_states)}")
    if result.get("evaluable"):
        print(f"both resolve: {both:,}  agreement {result['agreement']:.4f} "
              f"(primary {result['primary_met']})")
        if n_un:
            print(f"assembly only: {n_un:,}  p_trans "
                  f"{result['unresolved_p_trans']:.4f} "
                  f"[{lo:.4f}, {hi:.4f}]  secondary {result['secondary_met']} "
                  f"tertiary {result['tertiary_met']}")
        print("verdict:", result["verdict"])
    else:
        print("NOT EVALUABLE")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

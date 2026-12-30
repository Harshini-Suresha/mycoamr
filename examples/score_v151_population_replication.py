"""Score ANALYSIS_PLAN.md v1.51: does v1.50's population difference replicate?

v1.50 found, on one strain, that the *trans* fraction among pairs the short
reads cannot resolve (0.3808) is far above the fraction among pairs they can
(~0.10) -- so the asymptote this paper measures on resolved pairs is applied to
a population that does not share its value. v1.51 asks whether that is a
property of *C. albicans* or of NCYC 4144's assemblies, on genomes v1.50 did
not use.

The primary registered here is NOT v1.50's. v1.50 asked whether the unresolved
fraction clears a fixed 0.25 bar; v1.51 asks whether, *within each genome*, the
unresolved fraction's 95% Wilson lower bound sits strictly above that same
genome's own resolved fraction. That is a within-genome comparison with no
external constant, so it cannot be met by a strain whose assemblies are simply
noisy, and it is conjunctive: it is met only if every qualifying genome shows
it. Running v1.50's scorer on new genomes would replicate v1.50, which is a
different and weaker question, so this file exists rather than reusing that
verdict.

Both populations are judged against the SAME truth source -- the two haplotype
assemblies -- so the comparison is between two populations of pairs, not
between two methods. Read-side verdicts come from the shipped library's own
``_classify`` and ``_parse_bases``, imported rather than reimplemented.

Usage (one --genome per qualifying genome, all scored in one run because the
primary is conjunctive):

    python examples/score_v151_population_replication.py \
        --genome NCYC4145:hapA.paf:hapB.paf:reads.bam:calls.vcf.gz \
        --genome NCYC4146:hapA.paf:hapB.paf:reads.bam:calls.vcf.gz \
        --ref data/reference/calb.fa --out v151.json
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys
from collections import Counter, defaultdict

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

from score_v150_assembly_phase import het_sites, read_verdicts, wilson
from v150_assembly_phase_truth import (
    covered_once,
    in_any,
    parse_paf,
    read_reference,
)

MIN_PAIRS = 10_000      # registered evaluability floor, per genome
MIN_COVERAGE = 0.60     # registered evaluability floor, per genome
MIN_GENOMES = 2         # registered evaluability floor


def score_one(name: str, hap_a: pathlib.Path, hap_b: pathlib.Path,
               bam: pathlib.Path, vcf: pathlib.Path,
               ref: dict[str, str], ref_path: pathlib.Path) -> dict:
    """Trans fraction in both populations of one genome, same truth source."""
    subs_a, iv_a = parse_paf(hap_a)
    subs_b, iv_b = parse_paf(hap_b)

    both_bp = 0
    cov: dict[str, list[tuple[int, int]]] = {}
    for chrom in ref:
        a = covered_once(iv_a.get(chrom, []))
        b = covered_once(iv_b.get(chrom, []))
        merged = []
        for s, e in a:
            for s2, e2 in b:
                lo, hi = max(s, s2), min(e, e2)
                if lo < hi:
                    merged.append((lo, hi))
        merged.sort()
        cov[chrom] = merged
        both_bp += sum(e - s for s, e in merged)
    ref_bases = sum(len(s) for s in ref.values())
    coverage = both_bp / ref_bases if ref_bases else 0.0

    resolved: Counter[str] = Counter()
    unresolved: Counter[str] = Counter()
    states: dict[str, int] = defaultdict(int)

    sites_by_chrom = het_sites(vcf)
    for chrom, sites in sites_by_chrom.items():
        seq = ref.get(chrom)
        if seq is None:
            continue
        hap: dict[int, str] = {}
        for pos, alt in sites:
            p0 = pos - 1
            if not in_any(cov[chrom], p0):
                continue
            rb = seq[p0].upper()
            ba = subs_a.get(chrom, {}).get(p0, rb)
            bb = subs_b.get(chrom, {}).get(p0, rb)
            if ba == bb or rb not in (ba, bb):
                continue
            carrier = "A" if bb == rb else "B"
            if (ba if carrier == "A" else bb) != alt:
                continue
            hap[pos] = carrier

        # read_verdicts takes the reference PATH (it shells out to samtools),
        # not the parsed sequences; passing the dict sends the whole genome as
        # an argv entry and fails with "Argument list too long".
        for (a_pos, b_pos), verdict in read_verdicts(chrom, sites, bam, ref_path).items():
            if a_pos not in hap or b_pos not in hap:
                states["assembly_unresolved"] += 1
                continue
            truth = "cis" if hap[a_pos] == hap[b_pos] else "trans"
            if verdict in ("cis", "trans"):
                states["both_resolved"] += 1
                resolved[truth] += 1          # the tally v1.50 does not keep
            else:
                states[f"reads_{verdict}"] += 1
                unresolved[truth] += 1

    n_res = resolved["cis"] + resolved["trans"]
    n_un = unresolved["cis"] + unresolved["trans"]
    p_res = resolved["trans"] / n_res if n_res else float("nan")
    p_un = unresolved["trans"] / n_un if n_un else float("nan")
    lo, hi = wilson(unresolved["trans"], n_un) if n_un else (float("nan"),) * 2

    evaluable = n_un >= MIN_PAIRS and coverage >= MIN_COVERAGE
    return {
        "genome": name,
        "fraction_covered": coverage,
        "bases_covered_once_by_both": both_bp,
        "pair_states": dict(states),
        "resolved": {"n": n_res, "trans": resolved["trans"], "p_trans": p_res},
        "unresolved": {"n": n_un, "trans": unresolved["trans"], "p_trans": p_un,
                       "ci95": [lo, hi]},
        "evaluable": evaluable,
        "primary_met": bool(evaluable and n_res and lo > p_res),
        "margin": (lo - p_res) if (n_un and n_res) else float("nan"),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", action="append", required=True,
                    metavar="NAME:HAPA.paf:HAPB.paf:READS.bam:CALLS.vcf")
    ap.add_argument("--ref", type=pathlib.Path, required=True)
    ap.add_argument("--out", type=pathlib.Path, required=True)
    args = ap.parse_args()

    ref = read_reference(args.ref)
    per: list[dict] = []
    for spec in args.genome:
        name, hap_a, hap_b, bam, vcf = spec.split(":")
        r = score_one(name, pathlib.Path(hap_a), pathlib.Path(hap_b),
                      pathlib.Path(bam), pathlib.Path(vcf), ref, args.ref)
        per.append(r)
        print(f"=== {r['genome']}  coverage {r['fraction_covered']:.1%}")
        print(f"    resolved   n={r['resolved']['n']:,}  p_trans={r['resolved']['p_trans']:.4f}")
        print(f"    unresolved n={r['unresolved']['n']:,}  p_trans={r['unresolved']['p_trans']:.4f}"
              f"  95% CI [{r['unresolved']['ci95'][0]:.4f}, {r['unresolved']['ci95'][1]:.4f}]")
        print(f"    primary {'MET' if r['primary_met'] else 'FAILED'}"
              f"  (lower bound exceeds resolved fraction by {r['margin']:+.4f})")

    n_ok = sum(1 for r in per if r["evaluable"])
    evaluable = n_ok >= MIN_GENOMES
    primary = bool(evaluable and all(r["primary_met"] for r in per if r["evaluable"]))

    out = {
        "endpoint": "v1.51",
        "criteria": {"min_pairs": MIN_PAIRS, "min_coverage": MIN_COVERAGE,
                     "min_genomes": MIN_GENOMES,
                     "primary": "per-genome unresolved 95% Wilson lower bound "
                                "strictly above that genome's resolved fraction, "
                                "in every qualifying genome (conjunctive)"},
        "genomes": per,
        "n_evaluable": n_ok,
        "evaluable": evaluable,
        "primary_met": primary,
        "verdict": ("NOT EVALUABLE, no replication available" if not evaluable
                    else f"primary {'met' if primary else 'failed'}"),
    }
    args.out.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n{out['verdict']}  ({n_ok} evaluable genomes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

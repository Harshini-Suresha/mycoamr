"""How often the unresolved-trans prior is actually load-bearing.

The manuscript states that the unresolved-trans prior is load-bearing for
het-het pairs, and the prior itself is measured (q = 0.0271 over 46,641
read-backed resolved same-gene pairs; see
``mycoamr.zygosity.buffering.DEFAULT_TRANS_SWITCH_Q``). What was never
counted is how often it is invoked: the per-isolate prevalence of compound
heterozygosity in the curated resistance panel.

This is a POST HOC DESCRIPTIVE count, not a registered endpoint and not a
hypothesis test. It is reported whatever it shows, including zero.

Usage:
    python examples/compound_het_prevalence.py
    python examples/compound_het_prevalence.py --json out.json
"""

from __future__ import annotations

import argparse
import collections
import json
import pathlib
import re
import sys

sys.path.insert(0, "src")

from mycoamr.panels import canonical_gene, get_panel
from mycoamr.variants.vcf import read_vcf
from mycoamr.zygosity import analyse as phase_analyse

RUN_RE = re.compile(r"([SE]RR\d+)")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=pathlib.Path, default=pathlib.Path("data"))
    ap.add_argument("--species", default="Candida albicans")
    ap.add_argument("--exclude", default="ctropicalis")
    ap.add_argument("--json", type=pathlib.Path)
    args = ap.parse_args()

    vcfs = [
        p for p in sorted(args.root.rglob("*.vcf.gz"))
        if args.exclude not in str(p)
    ]
    panel = get_panel(args.species)
    names = {g.name for g in panel.genes}

    # One record per run accession; several directories can hold the same run.
    best: dict[str, list] = {}
    failed: list[str] = []
    for p in vcfs:
        m = RUN_RE.search(p.name)
        if not m:
            continue
        try:
            variants, _read_report = read_vcf(str(p))
            report = phase_analyse(
                variants, names, lambda n: canonical_gene(n, args.species)
            )
        except Exception as exc:  # recorded, never silently dropped
            failed.append(f"{p.name}: {type(exc).__name__}: {exc}")
            continue
        groups = list(report.compound_genes)
        prev = best.get(m.group(1))
        if prev is None or len(groups) > len(prev):
            best[m.group(1)] = groups

    per_gene: collections.Counter[str] = collections.Counter()
    per_phase: collections.Counter[str] = collections.Counter()
    n_variants: collections.Counter[int] = collections.Counter()
    for groups in best.values():
        for g in groups:
            per_gene[g.gene] += 1
            per_phase[g.phase.name.lower()] += 1
            n_variants[g.n_variants] += 1

    n = len(best)
    with_any = sum(1 for g in best.values() if g)
    out = {
        "analysis": "compound-heterozygosity prevalence (post hoc, descriptive)",
        "species": args.species,
        "vcfs_read": len(vcfs),
        "run_accessions": n,
        "isolates_with_compound_het": with_any,
        "fraction_with_compound_het": (with_any / n) if n else None,
        "gene_instances": int(sum(per_gene.values())),
        "by_gene": dict(per_gene.most_common()),
        "by_phase": dict(per_phase),
        "variants_per_gene": {str(k): v for k, v in sorted(n_variants.items())},
        "failed": failed,
        "note": (
            "phase is unresolved wherever the input VCF carries no phase set; "
            "short-read bcftools output carries none, so every instance here "
            "falls to the measured unresolved-trans prior rather than to a "
            "resolved cis/trans verdict"
        ),
    }
    text = json.dumps(out, indent=1, sort_keys=True)
    if args.json:
        args.json.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())

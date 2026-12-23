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

from mycoamr.annotate import ResistanceIndex, annotate
from mycoamr.databases import fungamr
from mycoamr.model import Zygosity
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
    records, _release = fungamr.load()
    index = ResistanceIndex(records, args.species)

    # One record per run accession; several directories can hold the same run.
    best: dict[str, list] = {}
    trans: dict[str, tuple[float, int, collections.Counter, list]] = {}
    strict: dict[str, tuple[float, int]] = {}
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

        # The expected number of these instances in which compound
        # heterozygosity removes the last wild-type copy. trans_component is
        # P(heterozygous AND a same-gene partner on the opposite haplotype),
        # evaluated by the measured block-switch prior at the real
        # heterozygous-site separations -- annotate(buffering=True) builds
        # het_positions from every het variant in the VCF, so these are the
        # genuine step counts, not the flat 0.5 asymptote.
        # The expected number of these instances in which compound
        # heterozygosity removes the last wild-type copy. For a heterozygous
        # call, p_no_wild_type_copy is driven by the chance a same-gene
        # partner sits on the opposite haplotype, evaluated by the measured
        # block-switch prior at the real heterozygous-site separations:
        # annotate(buffering=True) builds het_positions from every het
        # variant in the VCF, so these are genuine step counts rather than
        # the flat 0.5 asymptote.
        trans_sum = 0.0
        trans_n = 0
        strict_sum = 0.0
        strict_n = 0
        values: list[float] = []
        caveats: collections.Counter[str] = collections.Counter()
        try:
            compound_names = {g.gene for g in groups}
            calls, _ = annotate(variants, index, buffering=True)

            # Strict pass: partners restricted to FungAMR resistance-directed
            # calls. The shipped default admits any protein-altering call in
            # the gene as a partner, which is literally "no reference-identical
            # copy"; restricting to evidenced resistance variants is the
            # narrower "no copy free of a known resistance substitution".
            # Both are reported, because they answer different questions and
            # the gap between them is the point.
            from mycoamr.zygosity.buffering import buffering_estimates
            directed = [c for c in calls if c.best_evidence is not None]
            if directed:
                for c, est in zip(
                    directed,
                    buffering_estimates(directed, None, partner_calls=directed),
                    strict=True,
                ):
                    if est.probability is None:
                        continue
                    if c.variant.zygosity is not Zygosity.HETEROZYGOUS:
                        continue
                    strict_sum += float(est.probability)
                    strict_n += 1

            for c in calls:
                prob = c.p_no_wild_type_copy
                if prob is None:
                    continue
                if c.variant.zygosity is not Zygosity.HETEROZYGOUS:
                    continue
                if (c.canonical_gene or "") not in compound_names:
                    continue
                trans_sum += float(prob)
                trans_n += 1
                values.append(round(float(prob), 4))
                for cv in c.caveats:
                    caveats[str(getattr(cv, "value", cv))] += 1
        except Exception as exc:
            failed.append(f"{p.name}: buffering: {type(exc).__name__}: {exc}")

        prev = best.get(m.group(1))
        if prev is None or len(groups) > len(prev):
            best[m.group(1)] = groups
            trans[m.group(1)] = (trans_sum, trans_n, caveats, values)
            strict[m.group(1)] = (strict_sum, strict_n)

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
    exp_trans = sum(v[0] for v in trans.values())
    exp_strict = sum(v[0] for v in strict.values())
    n_strict = sum(v[1] for v in strict.values())
    n_het_calls = sum(v[1] for v in trans.values())
    all_caveats: collections.Counter[str] = collections.Counter()
    all_values: list[float] = []
    for v in trans.values():
        all_caveats.update(v[2])
        all_values.extend(v[3])
    all_values.sort()

    def _q(frac: float) -> float | None:
        if not all_values:
            return None
        return all_values[min(int(frac * len(all_values)), len(all_values) - 1)]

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
        "heterozygous_calls_in_compound_genes": n_het_calls,
        "expected_instances_with_no_wild_type_copy": round(exp_trans, 3),
        "expected_fraction_of_heterozygous_calls": (
            round(exp_trans / n_het_calls, 5) if n_het_calls else None
        ),
        "p_no_wild_type_copy_quartiles": {
            "min": all_values[0] if all_values else None,
            "q25": _q(0.25),
            "median": _q(0.50),
            "q75": _q(0.75),
            "max": all_values[-1] if all_values else None,
        },
        "strict_resistance_directed": {
            "heterozygous_calls": n_strict,
            "expected_with_no_wild_type_copy": round(exp_strict, 3),
            "expected_fraction": (
                round(exp_strict / n_strict, 5) if n_strict else None
            ),
            "partner_definition": "FungAMR resistance-directed calls only",
        },
        "buffering_caveats": dict(all_caveats.most_common()),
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

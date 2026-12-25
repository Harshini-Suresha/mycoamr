"""Count what hard genotype calls collapse: the missed-calls benchmark.

    python examples/missed_calls_benchmark.py \
        [--batch-dir data/batch4/vcf] [--fungar data/validation/fungar/comparison.json] \
        [--outdir data/validation]

For the four batch4 isolates, compares the caller GT hard call against
what the read counts actually support, and counts the interpretive
states a hard-call pipeline cannot express:

- GT genotype vs posterior MAP genotype disagreements, and confident
  vs uncertain hard calls (max posterior < 0.9);
- panel-gene heterozygous variants with a same-gene partner whose
  joint ``P(no wild-type copy) >= 0.5`` — trans/invisible-unbuffered
  candidates that read as ordinary hets;
- ERG251 variants worked end to end (the tolerance case: heterozygous
  loss that hard calls report as an unremarkable het);
- FUNGAR-called loci resolved by mycoamr into het/hom/buffering
  states (FUNGAR reports presence; it does not resolve zygosity).

Writes ``missed_calls_benchmark.{json,md}`` under ``--outdir``. This is
the opening-figure data for the manuscript
(``manuscript/bioinformatics_draft.md``, Figure 2): a measured count
of collapsed states, not a feature list.
"""

from __future__ import annotations

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

from mycoamr.model import Zygosity
from mycoamr.panels import canonical_gene, get_panel
from mycoamr.variants import Variant, load_coverage, read_vcf, zygosity_from_genotype
from mycoamr.zygosity import scan_hmm
from mycoamr.zygosity.buffering import (
    joint_genotype_posterior,
    p_no_wild_type_copy,
    partner_from_phase,
)
from mycoamr.zygosity.posterior import ZygosityPosterior, posterior_from_counts

ISOLATES = ("SRR1542425", "SRR1544598", "SRR1544616", "SRR1544621")
INDEX_ZYGOSITY = (Zygosity.HOMOZYGOUS_REF, Zygosity.HETEROZYGOUS, Zygosity.HOMOZYGOUS_ALT)


def _gene_of(variant, species: str) -> str | None:
    for consequence in variant.consequences:
        gene = getattr(consequence, "gene", None)
        if gene:
            return canonical_gene(gene, species)
    return None


def _substitution_of(variant) -> str | None:
    for consequence in variant.consequences:
        if consequence.substitution is not None:
            return str(consequence.substitution)
    return None


def _buffering_for(group, posteriors, hmm, p_trans: float = 0.5):
    """P(no WT) per variant in a same-gene group (unresolved partners)."""
    results: dict[int, float | None] = {}
    joints: dict[int, ZygosityPosterior | None] = {}
    for variant in group:
        posterior = posteriors.get(id(variant))
        p_loh = hmm.loh_probability(variant.chrom, variant.pos)
        joints[id(variant)] = (
            joint_genotype_posterior(posterior, p_loh) if posterior else None
        )
    for focal in group:
        posterior = posteriors.get(id(focal))
        if posterior is None:
            results[id(focal)] = None
            continue
        partners = []
        for other in group:
            if other is focal:
                continue
            joint = joints[id(other)]
            if joint is not None:
                partners.append(
                    partner_from_phase(
                        joint.het, None, p_trans_unresolved=p_trans, trans_q=None
                    )
                )
            if len(partners) >= 3:
                break
        estimate = p_no_wild_type_copy(
            posterior,
            hmm.loh_probability(focal.chrom, focal.pos),
            partners=tuple(partners),
        )
        results[id(focal)] = estimate.probability
    return results


def benchmark_isolate(
    name: str,
    batch_dir: Path,
    species: str,
    fungar_loci: dict,
    p_trans: float = 0.5,
) -> dict:
    variants, report = read_vcf(batch_dir / f"{name}.csq.vcf.gz")
    cov, _fmt = load_coverage(
        (batch_dir / f"{name}.cov.bed").read_text(encoding="utf-8").splitlines(),
        fmt="bed",
        contig_lengths=report.contig_lengths or None,
    )
    hmm = scan_hmm(
        variants,
        species,
        contig_lengths=report.contig_lengths or None,
        covered_regions=cov,
    )
    panel = get_panel(species)
    panel_genes = {g.name for g in panel.genes} if panel else None

    confusion: Counter = Counter()
    uncertain_het = uncertain_hom = 0
    posteriors: dict[int, ZygosityPosterior] = {}
    for variant in variants:
        if getattr(variant, "ref_depth", None) is None or variant.ref_depth is None:
            continue
        posterior = posterior_from_counts(variant.ref_depth, variant.alt_depth)
        posteriors[id(variant)] = posterior
        gt_zygosity = zygosity_from_genotype(variant.genotype)
        map_zygosity = INDEX_ZYGOSITY[posterior.as_tuple().index(max(posterior.as_tuple()))]
        confusion[(gt_zygosity.value, map_zygosity.value)] += 1
        if max(posterior.as_tuple()) < 0.9:
            if gt_zygosity is Zygosity.HETEROZYGOUS:
                uncertain_het += 1
            elif gt_zygosity in (Zygosity.HOMOZYGOUS_REF, Zygosity.HOMOZYGOUS_ALT):
                uncertain_hom += 1

    by_gene: dict[str, list] = defaultdict(list)
    erg251: list[dict] = []
    for variant in variants:
        gene = _gene_of(variant, species)
        if gene is None:
            continue
        if panel_genes is None or gene in panel_genes:
            by_gene[gene].append(variant)
        if gene == "ERG251":
            posterior = posteriors.get(id(variant))
            erg251.append(
                {
                    "chrom": variant.chrom,
                    "pos": variant.pos,
                    "substitution": _substitution_of(variant),
                    "gt": variant.genotype,
                    "ref_depth": variant.ref_depth,
                    "alt_depth": variant.alt_depth,
                    "posterior": posterior.as_dict() if posterior else None,
                    "p_loh": hmm.loh_probability(variant.chrom, variant.pos),
                }
            )

    invisible_unbuffered = 0
    panel_expected_unbuffered = 0.0
    panel_het_with_partner = 0
    buffering_by_variant: dict[int, float | None] = {}
    for group in by_gene.values():
        values = _buffering_for(group, posteriors, hmm, p_trans)
        buffering_by_variant.update(values)
        for variant in group:
            probability = values.get(id(variant))
            if probability is None:
                continue
            panel_expected_unbuffered += probability
            gt_zygosity = zygosity_from_genotype(variant.genotype)
            if gt_zygosity is Zygosity.HETEROZYGOUS and len(group) > 1:
                panel_het_with_partner += 1
                if probability >= 0.5:
                    invisible_unbuffered += 1

    # FUNGAR loci resolved by mycoamr state.
    by_locus: dict[tuple[str, str], Variant] = {}
    for variant in variants:
        gene = _gene_of(variant, species)
        sub = _substitution_of(variant)
        if gene and sub:
            by_locus.setdefault((gene, sub), variant)
    fungar_resolved: list[dict] = []
    for locus in fungar_loci:
        gene_name, _, sub = locus.partition(" ")
        variant = by_locus.get((gene_name, sub))
        if variant is None:
            fungar_resolved.append({"locus": locus, "matched": False})
            continue
        posterior = posteriors.get(id(variant))
        fungar_resolved.append(
            {
                "locus": locus,
                "matched": True,
                "gt": variant.genotype,
                "posterior_map": (
                    INDEX_ZYGOSITY[
                        posterior.as_tuple().index(max(posterior.as_tuple()))
                    ].value
                    if posterior
                    else None
                ),
                "p_no_wild_type_copy": buffering_by_variant.get(id(variant)),
            }
        )

    gt_vs_map_disagree = sum(
        count
        for (gt_label, map_label), count in confusion.items()
        if gt_label != "unknown" and gt_label != map_label
    )
    return {
        "isolate": name,
        "n_measured": sum(confusion.values()),
        "confusion_gt_x_map": {
            f"{gt_label}->{map_label}": count
            for (gt_label, map_label), count in sorted(confusion.items())
        },
        "gt_vs_map_disagreements": gt_vs_map_disagree,
        "uncertain_het_gt": uncertain_het,
        "uncertain_hom_gt": uncertain_hom,
        "panel_variants": sum(len(g) for g in by_gene.values()),
        "panel_het_with_partner": panel_het_with_partner,
        "invisible_unbuffered_candidates": invisible_unbuffered,
        "panel_expected_unbuffered": panel_expected_unbuffered,
        "erg251": erg251,
        "fungar_loci": fungar_resolved,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch-dir", type=Path, default=Path("data/batch4/vcf"))
    parser.add_argument(
        "--fungar",
        type=Path,
        default=Path("data/validation/fungar/comparison.json"),
    )
    parser.add_argument("--outdir", type=Path, default=Path("data/validation"))
    parser.add_argument(
        "--manifest",
        type=Path,
        default=None,
        help=(
            "JSON mapping isolate name to the directory holding its "
            "<name>.csq.vcf.gz and <name>.cov.bed. When given, this replaces "
            "the four default isolates and --batch-dir, and the report is "
            "written under --stem instead of overwriting the four-isolate "
            "artifact."
        ),
    )
    parser.add_argument(
        "--stem",
        default="missed_calls_benchmark",
        help="Output basename; change it when using --manifest.",
    )
    parser.add_argument("--species", default="Candida albicans")
    parser.add_argument(
        "--p-trans-unresolved",
        type=float,
        default=0.5,
        help=(
            "Asymptote for the unresolved-phase trans prior. The default 0.5 "
            "is the literature assumption; pass 0.097 for the value measured "
            "in data/validation/phase_law."
        ),
    )
    args = parser.parse_args(argv)

    fungar_by_isolate: dict[str, dict] = {}
    if args.fungar.exists():
        payload = json.loads(args.fungar.read_text(encoding="utf-8"))
        fungar_by_isolate = payload.get("samples", {})

    if args.manifest is not None:
        manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
        targets = [(n, Path(d)) for n, d in sorted(manifest.items())]
    else:
        targets = [(n, args.batch_dir) for n in ISOLATES]

    per_isolate = []
    for name, vcf_dir in targets:
        loci = {}
        if name in fungar_by_isolate:
            loci = fungar_by_isolate[name].get("fungar", {})
        try:
            per_isolate.append(
                benchmark_isolate(
                    name, vcf_dir, args.species, loci, args.p_trans_unresolved
                )
            )
        except Exception as exc:
            print(f"  SKIP {name}: {type(exc).__name__}: {exc}")

    totals = {
        "n_measured": sum(r["n_measured"] for r in per_isolate),
        "gt_vs_map_disagreements": sum(r["gt_vs_map_disagreements"] for r in per_isolate),
        "uncertain_het_gt": sum(r["uncertain_het_gt"] for r in per_isolate),
        "uncertain_hom_gt": sum(r["uncertain_hom_gt"] for r in per_isolate),
        "invisible_unbuffered_candidates": sum(
            r["invisible_unbuffered_candidates"] for r in per_isolate
        ),
        "panel_expected_unbuffered": sum(
            r["panel_expected_unbuffered"] for r in per_isolate
        ),
    }
    report = {"totals": totals, "per_isolate": per_isolate}

    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / f"{args.stem}.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    lines = [
        "# Missed-calls benchmark (batch4 isolates)",
        "",
        ("Generated by `examples/missed_calls_benchmark.py`. Hard-call "
        "collapses are properties of the GT threshold call vs read-count "
        "posteriors; invisible-unbuffered candidates are heterozygous "
        "panel-gene variants with P(no wild-type copy) >= 0.5 through a "
        "same-gene partner (unresolved phase at the 0.5 prior)."),
        "",
        f"- Measured variant sites: {totals['n_measured']:,}",
        f"- GT vs posterior-MAP disagreements: {totals['gt_vs_map_disagreements']:,}",
        f"- Het GT calls with max posterior < 0.9: {totals['uncertain_het_gt']:,}",
        f"- Hom GT calls with max posterior < 0.9: {totals['uncertain_hom_gt']:,}",
        (f"- Invisible unbuffered candidates (panel, het GT, P(no WT) >= 0.5): "
        f"{totals['invisible_unbuffered_candidates']}"),
        (f"- Panel expected unbuffered (sum of P(no WT)): "
        f"{totals['panel_expected_unbuffered']:.3f}"),
        "",
        ("| isolate | measured | GT/MAP disagree | uncertain het | "
        "invisible unbuffered | panel expected unbuffered |"),
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in per_isolate:
        lines.append(
            f"| {row['isolate']} | {row['n_measured']:,} | "
            f"{row['gt_vs_map_disagreements']:,} | {row['uncertain_het_gt']:,} | "
            f"{row['invisible_unbuffered_candidates']} | "
            f"{row['panel_expected_unbuffered']:.3f} |"
        )
    lines += ["", "## ERG251 variants", ""]
    for row in per_isolate:
        for hit in row["erg251"]:
            post = hit["posterior"] or {}
            lines.append(
                f"- {row['isolate']} {hit['chrom']}:{hit['pos']} "
                f"{hit['substitution']} GT={hit['gt']} AD={hit['ref_depth']},{hit['alt_depth']} "
                f"posterior Aa={post.get('Aa')} P(LOH)={hit['p_loh']}"
            )
    if not any(r["erg251"] for r in per_isolate):
        lines.append("- none with measured counts in these isolates")
    lines += ["", "## FUNGAR loci resolved by mycoamr", ""]
    for row in per_isolate:
        for locus in row["fungar_loci"]:
            if locus["matched"]:
                lines.append(
                    f"- {row['isolate']} {locus['locus']}: GT={locus['gt']} "
                    f"MAP={locus['posterior_map']} "
                    f"P(no WT)={locus['p_no_wild_type_copy']}"
                )
            else:
                lines.append(f"- {row['isolate']} {locus['locus']}: not matched in mycoamr calls")
    lines += [
        "",
        (
            "_P(no WT) is computed for panel-gene variants; None means the "
            "locus is outside the panel set used for same-gene grouping._"
        ),
        "",
    ]
    (args.outdir / f"{args.stem}.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(f"measured={totals['n_measured']:,} disagreements={totals['gt_vs_map_disagreements']:,}")
    print(f"invisible unbuffered candidates={totals['invisible_unbuffered_candidates']}")
    print(f"wrote {args.outdir / 'missed_calls_benchmark.json'} and .md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

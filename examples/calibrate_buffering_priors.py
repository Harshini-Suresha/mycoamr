"""Calibrate the buffering priors: residual-het and unresolved-trans.

    python examples/calibrate_buffering_priors.py \
        [--batch-dir data/batch4/vcf] [--phased-dir data/validation/phased] \
        [--outdir data/validation] [--reps 4000]

Two parameters in :mod:`mycoamr.zygosity.buffering` were assumptions:
``DEFAULT_LOH_RESIDUAL_HET`` (0.02) and ``DEFAULT_P_TRANS_UNRESOLVED``
(0.5). This script measures what it can and bounds the rest:

1. **Residual het, empirically** on the four batch4 isolates: the
   heterozygous-site density ratio inside HMM-called tracts vs
   outside (the estimator matching the parameter's meaning), plus
   the posterior-weighted het fraction among called sites (reported
   with its upward bias stated, not hidden).
2. **Trans fraction, empirically**, from read-backed phased VCFs:
   resolved cis/trans pairs within 500 bp in the same gene, with a
   Wilson interval. The counts are small; the interval is the result.
3. **Synthetic calibration** with known truth
   (:mod:`mycoamr.benchmark.buffering_calibration`): reliability of
   P(no wild-type copy) when the true residual rate / trans fraction
   differ from the assumed defaults.
4. **Sensitivity on real sites**: P(no wild-type copy) for panel-gene
   variants recomputed across the plausible parameter box.

Writes ``buffering_calibration.{json,md,svg}`` under ``--outdir``.
The SVG is the synthetic reliability plot (predicted vs observed,
per true-residual-rate scenario).
"""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from typing import Any

from mycoamr.benchmark.buffering_calibration import (
    density_ratio_residual_het,
    posterior_weighted_het_fraction,
    sensitivity_range,
    synthetic_loh_calibration,
    synthetic_trans_calibration,
    trans_fraction,
)
from mycoamr.model import Zygosity
from mycoamr.panels import canonical_gene, get_panel
from mycoamr.variants import load_coverage, read_vcf
from mycoamr.zygosity.buffering import (
    DEFAULT_LOH_RESIDUAL_HET,
    DEFAULT_P_TRANS_UNRESOLVED,
    p_no_wild_type_copy,
    partner_from_phase,
)
from mycoamr.zygosity.phase import phase_of
from mycoamr.zygosity.posterior import posterior_from_counts

ISOLATES = ("SRR1542425", "SRR1544598", "SRR1544616", "SRR1544621")
EPS_EXTREMES = (0.0, 0.20)


def _gene_of(variant, species: str) -> str | None:
    for consequence in variant.consequences:
        gene = getattr(consequence, "gene", None)
        if gene:
            return canonical_gene(gene, species)
    return None


def _posterior_of(variant):
    if getattr(variant, "ref_depth", None) is None:
        return None
    return posterior_from_counts(variant.ref_depth, variant.alt_depth)


def empirical_residual_het(batch_dir: Path, species: str) -> dict:
    """Density-ratio and posterior-weighted residual-het estimates."""
    from mycoamr.zygosity import scan_hmm

    per_isolate: dict[str, object] = {}
    pooled = {"het_in": 0, "bp_in": 0, "het_out": 0, "bp_out": 0}
    weighted_num = weighted_den = 0.0
    for name in ISOLATES:
        vcf = batch_dir / f"{name}.csq.vcf.gz"
        if not vcf.exists():
            continue
        variants, report = read_vcf(vcf)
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
        tract_bp = sum(c.bp for c in hmm.candidates)
        total_bp = sum((report.contig_lengths or {}).values())
        het_in = het_out = 0
        weighted_sites: list[tuple[bool, float]] = []
        for variant in variants:
            if not variant.af_source.is_measured:
                continue
            p_loh = hmm.loh_probability(variant.chrom, variant.pos)
            if p_loh is None:
                continue
            is_het = variant.zygosity is Zygosity.HETEROZYGOUS
            weighted_sites.append((is_het, p_loh))
            if is_het and p_loh >= 0.8:
                het_in += 1
            elif is_het and p_loh < 0.2:
                het_out += 1
        ratio = density_ratio_residual_het(
            het_in, tract_bp, het_out, total_bp - tract_bp
        )
        weighted = posterior_weighted_het_fraction(weighted_sites)
        per_isolate[name] = {
            "tract_bp": tract_bp,
            "het_in_tracts": het_in,
            "density_ratio": ratio,
            "posterior_weighted_het_fraction": weighted,
        }
        pooled["het_in"] += het_in
        pooled["bp_in"] += tract_bp
        pooled["het_out"] += het_out
        pooled["bp_out"] += total_bp - tract_bp
        weighted_num += weighted * sum(p for _h, p in weighted_sites)
        weighted_den += sum(p for _h, p in weighted_sites)
    pooled_ratio = density_ratio_residual_het(
        pooled["het_in"], pooled["bp_in"], pooled["het_out"], pooled["bp_out"]
    )
    return {
        "per_isolate": per_isolate,
        "pooled_density_ratio": pooled_ratio,
        "pooled_posterior_weighted_het_fraction": (
            weighted_num / weighted_den if weighted_den else None
        ),
    }


def empirical_trans_fraction(phased_dir: Path, species: str) -> dict:
    """Resolved cis/trans pair counts from read-backed phased VCFs."""
    cis = trans = 0
    per_isolate: dict[str, object] = {}
    for name in ISOLATES:
        vcf = phased_dir / f"{name}.phased.vcf"
        if not vcf.exists():
            continue
        variants, _report = read_vcf(vcf)
        by_gene: dict[str, list] = defaultdict(list)
        for variant in variants:
            if variant.zygosity is not Zygosity.HETEROZYGOUS:
                continue
            if variant.genotype is None or "|" not in variant.genotype:
                continue
            gene = _gene_of(variant, species)
            if gene:
                by_gene[gene].append(variant)
        iso_cis = iso_trans = 0
        for group in by_gene.values():
            for first, second in combinations(group, 2):
                if abs(first.pos - second.pos) > 500 or first.chrom != second.chrom:
                    continue
                phase = phase_of(first.genotype, second.genotype)
                if phase.value == "cis":
                    iso_cis += 1
                elif phase.value == "trans":
                    iso_trans += 1
        per_isolate[name] = {"cis": iso_cis, "trans": iso_trans}
        cis += iso_cis
        trans += iso_trans
    return {"per_isolate": per_isolate, **trans_fraction(cis, trans)}


def sensitivity_on_real_sites(batch_dir: Path, species: str, pooled_eps: float) -> dict:
    """P(no WT) movement over the parameter box, panel-gene variants."""
    from mycoamr.zygosity import scan_hmm

    panel = get_panel(species)
    panel_genes = {g.name for g in panel.genes} if panel else None
    eps_values_default: list[float] = []
    eps_values_extremes: dict[str, list[float]] = {"eps_0": [], "eps_0.20": [], "eps_pooled": []}
    trans_default: list[float] = []
    trans_extremes: dict[str, list[float]] = {"trans_0": [], "trans_1": []}
    for name in ISOLATES:
        vcf = batch_dir / f"{name}.csq.vcf.gz"
        if not vcf.exists():
            continue
        variants, report = read_vcf(vcf)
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
        by_gene: dict[str, list] = defaultdict(list)
        for variant in variants:
            gene = _gene_of(variant, species)
            if gene and (panel_genes is None or gene in panel_genes):
                by_gene[gene].append(variant)
        for group in by_gene.values():
            posteriors = {id(v): _posterior_of(v) for v in group}
            for focal in group:
                posterior = posteriors[id(focal)]
                if posterior is None:
                    continue
                p_loh = hmm.loh_probability(focal.chrom, focal.pos)
                base = p_no_wild_type_copy(posterior, p_loh).probability
                if base is None:
                    continue
                eps_values_default.append(base)
                for label, eps in (
                    ("eps_0", 0.0),
                    ("eps_0.20", 0.20),
                    ("eps_pooled", pooled_eps),
                ):
                    value = p_no_wild_type_copy(
                        posterior, p_loh, loh_residual_het=eps
                    ).probability
                    if value is not None:
                        eps_values_extremes[label].append(value)
                # Trans sensitivity: one unresolved partner at a time.
                if len(group) > 1:
                    partner = next(v for v in group if v is not focal)
                    partner_post = posteriors[id(partner)]
                    if partner_post is not None:
                        partner_p_loh = hmm.loh_probability(partner.chrom, partner.pos)
                        from mycoamr.zygosity.buffering import joint_genotype_posterior

                        joint_partner = joint_genotype_posterior(partner_post, partner_p_loh)
                        if joint_partner is not None:
                            default_partner = partner_from_phase(
                                joint_partner.het,
                                None,
                                p_trans_unresolved=DEFAULT_P_TRANS_UNRESOLVED,
                            )
                            default_value = p_no_wild_type_copy(
                                posterior, p_loh, partners=(default_partner,)
                            ).probability
                            if default_value is None:
                                continue
                            trans_default.append(default_value)
                            for label, p_trans in (("trans_0", 0.0), ("trans_1", 1.0)):
                                partner_obj = partner_from_phase(
                                    joint_partner.het, None, p_trans_unresolved=p_trans
                                )
                                value = p_no_wild_type_copy(
                                    posterior, p_loh, partners=(partner_obj,)
                                ).probability
                                if value is not None:
                                    trans_extremes[label].append(value)
    return {
        "n_panel_variants": len(eps_values_default),
        "eps_sensitivity": {
            label: sensitivity_range(eps_values_default, values)
            for label, values in eps_values_extremes.items()
        },
        "n_with_partner": len(trans_default),
        "trans_sensitivity": {
            label: sensitivity_range(trans_default, values)
            for label, values in trans_extremes.items()
        },
    }


def reliability_svg(synthetic: dict) -> str:
    """Predicted-vs-observed reliability scatter as a dependency-free SVG."""
    width, height, margin = 520, 400, 48
    plot_w, plot_h = width - 2 * margin, height - 2 * margin
    points: list[str] = []
    colors = {"eps_true=0.0": "#888888", "eps_true=0.02": "#1a7f37", "eps_true=0.08": "#0969da", "eps_true=0.2": "#cf222e"}
    legend: list[str] = []
    for index, (scenario, metrics) in enumerate(synthetic.items()):
        if not isinstance(metrics, dict) or "reliability" not in metrics:
            continue
        color = colors.get(scenario, "#333333")
        legend.append(
            f'<circle cx="{margin + 10}" cy="{margin + index * 18}" r="4" fill="{color}"/>'
            f'<text x="{margin + 20}" y="{margin + index * 18 + 4}" font-size="11">{scenario}</text>'
        )
        for row in metrics["reliability"]:
            if row["n"] < 20:
                continue
            x = margin + float(row["mean_predicted"]) * plot_w
            y = height - margin - float(row["observed_frequency"]) * plot_h
            points.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{color}" fill-opacity="0.75"/>')
    diagonal = (
        f'<line x1="{margin}" y1="{height - margin}" x2="{width - margin}" y2="{margin}" '
        'stroke="#999" stroke-dasharray="4 3"/>'
    )
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'font-family="sans-serif">'
        f'<rect x="{margin}" y="{margin}" width="{plot_w}" height="{plot_h}" fill="none" stroke="#333"/>'
        f"{diagonal}{''.join(points)}{''.join(legend)}"
        f'<text x="{width // 2 - 90}" y="{height - 12}" font-size="12">mean predicted P(no WT)</text>'
        f'<text x="14" y="{height // 2}" font-size="12" transform="rotate(-90 14 {height // 2})">observed frequency</text>'
        f'<text x="{width // 2 - 120}" y="20" font-size="13">Buffering calibration (synthetic, P(LOH)=1)</text>'
        "</svg>\n"
    )


def render_markdown(report: dict) -> str:
    emp = report["empirical_residual_het"]
    pooled = emp["pooled_density_ratio"]
    trans = report["empirical_trans"]
    lines = [
        "# Buffering prior calibration",
        "",
        ("Generated by `examples/calibrate_buffering_priors.py`. The two "
        "buffering defaults are `loh_residual_het=0.02` and "
        "`p_trans_unresolved=0.5`; this report measures both and bounds "
        "what their uncertainty does to P(no wild-type copy)."),
        "",
        "## Residual het (empirical, batch4)",
        "",
        (f"- Pooled density ratio (het sites/bp in tracts vs outside): "
        f"**{pooled['ratio']:.3f}** "
        f"({pooled['density_in_per_mb']:.0f} vs {pooled['density_out_per_mb']:.0f} per Mb)"),
        (f"- Pooled posterior-weighted het fraction among called sites: "
        f"{emp['pooled_posterior_weighted_het_fraction']:.3f} "
        "(upper-bound-flavoured: variant-only ascertainment + tract edges, "
        "see module docstring)"),
        "",
        "| isolate | density ratio | posterior-weighted het frac | tract bp |",
        "|---|---:|---:|---:|",
    ]
    for name, fit in emp["per_isolate"].items():
        lines.append(
            f"| {name} | {fit['density_ratio']['ratio']:.3f} | "
            f"{fit['posterior_weighted_het_fraction']:.3f} | {fit['tract_bp']:,} |"
        )
    lines += [
        "",
        "## Trans fraction (empirical, read-backed phased pairs ≤500 bp)",
        "",
        (f"- Resolved pairs: {trans['cis']} cis, {trans['trans']} trans "
        f"(n={trans['n']}); trans fraction {trans['fraction']:.3f} "
        f"(Wilson 95% CI {trans['wilson_lo']:.3f}–{trans['wilson_hi']:.3f})."),
        ("- Resolved pairs are short-range by construction (fragment-linked "
        "phasing). They are also cis-dominated for a structural reason: "
        "against a haploid reference, het alt alleles sit predominantly "
        "on the non-reference haplotype within any reference-matching "
        "block, so short-range pairs are cis unless the matching block "
        "switches between the two sites. The unresolved population is "
        "longer-range, where such switches accumulate toward the "
        "independence value; the 0.5 prior stands on that argument, "
        "with the interval above as the measured bound for resolved "
        "pairs, not as an estimate for unresolved ones."),
        "",
        "## Synthetic calibration (known truth)",
        "",
        "| true residual-het | mean predicted | observed | Brier |",
        "|---:|---:|---:|---:|",
    ]
    for scenario, metrics in report["synthetic_loh"].items():
        lines.append(
            f"| {scenario} | {metrics['mean_predicted']:.3f} | "
            f"{metrics['observed_frequency']:.3f} | {metrics['brier']:.4f} |"
        )
    lines += [
        "",
        "| true trans fraction | assumed | observed | calibration gap |",
        "|---:|---:|---:|---:|",
    ]
    for scenario, metrics in report["synthetic_trans"].items():
        lines.append(
            f"| {scenario} | {metrics['assumed']:.2f} | "
            f"{metrics['observed_fraction']:.3f} | {metrics['calibration_gap']:.3f} |"
        )
    sens = report["sensitivity"]
    lines += [
        "",
        "## Sensitivity on real panel-gene variants (batch4)",
        "",
        (f"- Sites: {sens['n_panel_variants']} panel-gene variants with "
        f"measured counts ({sens['n_with_partner']} with a same-gene partner)."),
    ]
    for label, values in sens["eps_sensitivity"].items():
        lines.append(
            f"- {label}: median |ΔP(no WT)| vs default "
            f"{values['median_abs_delta']:.4f}, mean {values['mean_abs_delta']:.4f}, "
            f"max {values['max_abs_delta']:.3f}"
        )
    for label, values in sens["trans_sensitivity"].items():
        lines.append(
            f"- {label}: median |ΔP(no WT)| vs default "
            f"{values['median_abs_delta']:.4f}, mean {values['mean_abs_delta']:.4f}, "
            f"max {values['max_abs_delta']:.3f}"
        )
    lines += [
        "",
        "See `buffering_calibration.svg` for the synthetic reliability plot.",
        "",
    ]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch-dir", type=Path, default=Path("data/batch4/vcf"))
    parser.add_argument(
        "--phased-dir", type=Path, default=Path("data/validation/phased")
    )
    parser.add_argument("--outdir", type=Path, default=Path("data/validation"))
    parser.add_argument("--reps", type=int, default=4000)
    parser.add_argument("--seed", type=int, default=20261215)
    parser.add_argument("--species", default="Candida albicans")
    args = parser.parse_args(argv)

    print("empirical residual het...")
    empirical = empirical_residual_het(args.batch_dir, args.species)
    pooled_eps = empirical["pooled_density_ratio"]["ratio"]
    print("empirical trans fraction...")
    trans = empirical_trans_fraction(args.phased_dir, args.species)
    print("synthetic calibration...")
    synthetic_loh: dict[str, Any] = synthetic_loh_calibration(reps=args.reps, seed=args.seed)
    synthetic_trans = synthetic_trans_calibration(reps=args.reps, seed=args.seed)
    print("sensitivity on real sites...")
    sensitivity = sensitivity_on_real_sites(args.batch_dir, args.species, pooled_eps)

    report = {
        "defaults": {
            "loh_residual_het": DEFAULT_LOH_RESIDUAL_HET,
            "p_trans_unresolved": DEFAULT_P_TRANS_UNRESOLVED,
        },
        "empirical_residual_het": empirical,
        "empirical_trans": trans,
        "synthetic_loh": synthetic_loh,
        "synthetic_trans": synthetic_trans,
        "sensitivity": sensitivity,
    }
    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "buffering_calibration.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    (args.outdir / "buffering_calibration.md").write_text(
        render_markdown(report), encoding="utf-8"
    )
    (args.outdir / "buffering_calibration.svg").write_text(
        reliability_svg(synthetic_loh), encoding="utf-8"
    )
    print(f"pooled density-ratio residual het: {pooled_eps:.3f} (default {DEFAULT_LOH_RESIDUAL_HET})")
    print(
        f"resolved trans fraction: {trans['fraction']:.3f} "
        f"(Wilson {trans['wilson_lo']:.3f}-{trans['wilson_hi']:.3f}, n={trans['n']})"
    )
    for scenario, metrics in synthetic_loh.items():
        print(f"{scenario}: Brier={metrics['brier']:.4f}")
    print(f"wrote {args.outdir / 'buffering_calibration.json'}")
    print(f"wrote {args.outdir / 'buffering_calibration.md'}")
    print(f"wrote {args.outdir / 'buffering_calibration.svg'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

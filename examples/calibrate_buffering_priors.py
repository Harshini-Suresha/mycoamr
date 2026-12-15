"""Calibrate the buffering priors: residual-het and unresolved-trans.

    python examples/calibrate_buffering_priors.py \
        [--batch-dir data/batch4/vcf] [--phased-dir data/validation/phased] \
        [--trans-prior-dir data/validation/trans_prior] \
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
5. **Measured trans prior (v1.3)**: the het-step block-switch model
   fitted to the genome-wide read-backed pair counts in
   ``--trans-prior-dir`` (written by ``examples/measure_trans_prior.py``),
   pooled over isolates for the genome-wide and same-coding-gene
   subsets buffering actually consumes. The shipped default
   (:data:`mycoamr.zygosity.buffering.DEFAULT_TRANS_SWITCH_Q`) is the
   same-gene step-only fit; the flat 0.5 asymptote is recovered
   with ``trans_q=None``.
6. **Long-read validation**: the same pair counts from long-read BAMs
   in ``--longread-trans-prior-dir`` (``trans_prior_*.json``), assessed
   against the short-read step fit by distance bin under the decision
   criteria in ``docs/LONGREAD_VALIDATION_PLAN.md`` — consistent bins
   promote the prior from extrapolation to long-range measurement;
   systematically off bins trigger the per-bp refit reported alongside.

Writes ``buffering_calibration.{json,md,svg}`` under ``--outdir``.
The SVG is the synthetic reliability plot (predicted vs observed,
per true-residual-rate scenario).
"""

from __future__ import annotations

import argparse
import json
from bisect import bisect_left, bisect_right
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from typing import Any

from mycoamr.benchmark.buffering_calibration import (
    assess_trans_prior_longrange,
    density_ratio_residual_het,
    fit_trans_switch_models,
    posterior_weighted_het_fraction,
    sensitivity_range,
    synthetic_loh_calibration,
    synthetic_trans_calibration,
    trans_fraction,
    trans_probability_model,
)
from mycoamr.model import Zygosity
from mycoamr.panels import canonical_gene, get_panel
from mycoamr.variants import load_coverage, read_vcf
from mycoamr.zygosity.buffering import (
    DEFAULT_LOH_RESIDUAL_HET,
    DEFAULT_P_TRANS_UNRESOLVED,
    DEFAULT_TRANS_MEASURED_MAX_DISTANCE_BP,
    DEFAULT_TRANS_MEASURED_MAX_STEPS,
    DEFAULT_TRANS_SWITCH_Q,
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


def _by_steps(records: list) -> list[dict]:
    """Pooled cis/trans counts and fractions by het-site steps."""
    counts: dict[int, dict[str, int]] = defaultdict(lambda: {"cis": 0, "trans": 0})
    for record in records:
        steps = int(record["steps"])
        counts[steps]["cis"] += int(record["cis"])
        counts[steps]["trans"] += int(record["trans"])
    rows = []
    for steps in sorted(counts):
        cis = counts[steps]["cis"]
        trans = counts[steps]["trans"]
        n = cis + trans
        rows.append(
            {
                "steps": steps,
                "cis": cis,
                "trans": trans,
                "n_resolved": n,
                "trans_fraction": trans / n if n else 0.0,
            }
        )
    return rows


def measured_trans_prior(trans_prior_dir: Path) -> dict:
    """Fit the het-step block-switch model to the measured pair counts.

    Loads every ``*.json`` written by ``examples/measure_trans_prior.py``
    under ``trans_prior_dir``, pools genome-wide and same-coding-gene
    records across isolates, and fits flat/step/bp/both models to each
    pool (:func:`fit_trans_switch_models`). Missing directory/files
    degrade to ``available=False`` rather than failing regeneration of
    the older sections.
    """
    files = sorted(trans_prior_dir.glob("*.json")) if trans_prior_dir.exists() else []
    if not files:
        return {"available": False, "files": [], "per_isolate": {}}
    per_isolate: dict[str, object] = {}
    pooled: dict[str, list] = {"genomewide": [], "same_gene_coding": []}
    for path in files:
        data = json.loads(path.read_text(encoding="utf-8"))
        run = str(data.get("run") or path.stem)
        entry: dict[str, object] = {
            "file": path.name,
            "n_het_sites": data.get("n_het_sites"),
            "max_distance": data.get("max_distance"),
            "max_steps": data.get("max_steps"),
        }
        for label in pooled:
            records = data.get(label) or []
            pooled[label].extend(records)
            entry[label] = {
                "n_resolved_pairs": sum(int(r["cis"]) + int(r["trans"]) for r in records),
                "n_ambiguous_pairs": sum(int(r.get("ambiguous", 0)) for r in records),
                "n_insufficient_pairs": sum(
                    int(r.get("insufficient", 0)) for r in records
                ),
            }
        per_isolate[run] = entry
    result: dict[str, object] = {
        "available": True,
        "files": [p.name for p in files],
        "per_isolate": per_isolate,
    }
    for label, records in pooled.items():
        if not any(int(r["cis"]) + int(r["trans"]) > 0 for r in records):
            result[label] = None
            continue
        result[label] = {
            **fit_trans_switch_models(records),
            "by_steps": _by_steps(records),
        }
    return result


def longread_trans_prior(longread_dir: Path, *, q_short: float) -> dict:
    """Assess long-read pair counts against the short-read step fit.

    Loads every ``trans_prior_*.json`` written by
    ``examples/measure_trans_prior.py`` on a long-read BAM under
    ``longread_dir``, pools genome-wide and same-coding-gene records,
    and assesses each pool by distance bin against the short-read
    step-only fit (``q_short``) via
    :func:`assess_trans_prior_longrange`. A missing directory degrades
    to ``available=False`` (the short-read sections still regenerate).
    """
    files = (
        sorted(longread_dir.glob("trans_prior_*.json"))
        if longread_dir.exists()
        else []
    )
    if not files:
        return {"available": False, "files": [], "per_isolate": {}, "q_short_read": q_short}
    per_isolate: dict[str, object] = {}
    pooled: dict[str, list] = {"genomewide": [], "same_gene_coding": []}
    for path in files:
        data = json.loads(path.read_text(encoding="utf-8"))
        run = str(data.get("run") or path.stem)
        entry: dict[str, object] = {
            "file": path.name,
            "bam": data.get("bam"),
            "vcf": data.get("vcf"),
            "n_het_sites": data.get("n_het_sites"),
            "max_distance": data.get("max_distance"),
            "max_steps": data.get("max_steps"),
            "min_base_qual": data.get("min_base_qual"),
            "min_map_qual": data.get("min_map_qual"),
        }
        for label in pooled:
            records = data.get(label) or []
            pooled[label].extend(records)
            entry[label] = {
                "n_resolved_pairs": sum(int(r["cis"]) + int(r["trans"]) for r in records),
                "n_ambiguous_pairs": sum(int(r.get("ambiguous", 0)) for r in records),
                "n_insufficient_pairs": sum(
                    int(r.get("insufficient", 0)) for r in records
                ),
            }
        per_isolate[run] = entry
    result: dict[str, object] = {
        "available": True,
        "files": [p.name for p in files],
        "per_isolate": per_isolate,
        "q_short_read": q_short,
    }
    for label, records in pooled.items():
        result[label] = assess_trans_prior_longrange(records, q_short=q_short)
    return result


def sensitivity_on_real_sites(batch_dir: Path, species: str, pooled_eps: float) -> dict:
    """P(no WT) movement over the parameter box, panel-gene variants."""
    from mycoamr.zygosity import scan_hmm

    panel = get_panel(species)
    panel_genes = {g.name for g in panel.genes} if panel else None
    eps_values_default: list[float] = []
    eps_values_extremes: dict[str, list[float]] = {"eps_0": [], "eps_0.20": [], "eps_pooled": []}
    trans_default: list[float] = []
    trans_measured: list[float] = []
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
        # Het-site positions for the v1.3 measured trans model: steps
        # between focal and unresolved partner are counted from this
        # isolate's own heterozygous sites, as in cohort analysis.
        het_positions: dict[str, list[int]] = defaultdict(list)
        for variant in variants:
            if variant.zygosity is Zygosity.HETEROZYGOUS:
                het_positions[variant.chrom].append(variant.pos)
        for positions in het_positions.values():
            positions.sort()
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
                            # Flat (v1.2) default, kept explicit so the
                            # trans_0/trans_1 bounds below remain comparable
                            # to the pre-v1.3 calibration.
                            default_partner = partner_from_phase(
                                joint_partner.het,
                                None,
                                p_trans_unresolved=DEFAULT_P_TRANS_UNRESOLVED,
                                trans_q=None,
                            )
                            default_value = p_no_wild_type_copy(
                                posterior, p_loh, partners=(default_partner,)
                            ).probability
                            if default_value is None:
                                continue
                            trans_default.append(default_value)
                            # Measured (v1.3) default: het steps counted
                            # from this isolate's own het sites when the
                            # pair shares a chromosome, else flat.
                            het_steps: int | None = None
                            distance_bp: int | None = None
                            if focal.chrom == partner.chrom:
                                distance_bp = abs(focal.pos - partner.pos)
                                positions = het_positions.get(focal.chrom) or []
                                if positions:
                                    lo = min(focal.pos, partner.pos)
                                    hi = max(focal.pos, partner.pos)
                                    between = bisect_left(positions, hi) - bisect_right(
                                        positions, lo
                                    )
                                    het_steps = max(0, between) + 1
                            measured_partner = partner_from_phase(
                                joint_partner.het,
                                None,
                                p_trans_unresolved=DEFAULT_P_TRANS_UNRESOLVED,
                                distance_bp=distance_bp,
                                het_steps=het_steps,
                                trans_q=DEFAULT_TRANS_SWITCH_Q,
                            )
                            measured_value = p_no_wild_type_copy(
                                posterior, p_loh, partners=(measured_partner,)
                            ).probability
                            if measured_value is not None:
                                trans_measured.append(measured_value)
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
        "trans_measured_vs_flat": (
            sensitivity_range(trans_default, trans_measured)
            if len(trans_measured) == len(trans_default)
            else {"n": 0.0, "mean_abs_delta": 0.0, "max_abs_delta": 0.0}
        ),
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


def _measured_trans_lines(measured: dict) -> list[str]:
    """Markdown for the v1.3 measured trans-prior section."""
    lines = [
        "## Measured trans prior (het-step block-switch, v1.3)",
        "",
        ("Source: `data/validation/trans_prior/*.json` "
        "(`examples/measure_trans_prior.py`, read-backed pairs by "
        "co-occurrence on individual reads/fragments in the four "
        "BAM-retained isolates, "
        f"{', '.join(measured.get('files', []))}). "
        "Pooled across isolates; only resolved cis/trans verdicts enter "
        "the fits."),
        "",
    ]
    for label, title in (
        ("same_gene_coding", "Same-coding-gene pairs (buffering population)"),
        ("genomewide", "Genome-wide pairs"),
    ):
        fit = measured.get(label)
        if not fit:
            continue
        models = fit["models"]
        step = models["step"]
        both = models["both"]
        lines += [
            f"### {title}",
            "",
            (f"- Resolved pairs: {fit['n_resolved_pairs']:,} "
             f"({fit['n_ambiguous_pairs']:,} ambiguous, "
             f"{fit['n_insufficient_pairs']:,} insufficient excluded from fits)."),
            (f"- Step-only fit: q = {step['q_per_step']:.4f} per het-site step "
             f"(AIC {step['aic']:.1f}); flat fit p_trans = "
             f"{models['flat']['p_trans']:.3f} (AIC {models['flat']['aic']:.1f}); "
             f"per-bp-only block = {models['bp']['block_bp']:.0f} bp "
             f"(AIC {models['bp']['aic']:.1f}); joint step+bp q = "
             f"{both['q_per_step']:.4f}, block = {both['block_bp']:.0f} bp "
             f"(AIC {both['aic']:.1f})."),
            "",
            "| steps | cis | trans | trans fraction | step-model P(trans) |",
            "|---:|---:|---:|---:|---:|",
        ]
        for row in fit.get("by_steps", []):
            predicted = trans_probability_model(
                0, int(row["steps"]), q=float(step["q_per_step"])
            )
            lines.append(
                f"| {row['steps']} | {row['cis']:,} | {row['trans']:,} | "
                f"{row['trans_fraction']:.3f} | {predicted:.3f} |"
            )
        lines.append("")
    same_gene = measured.get("same_gene_coding") or {}
    shipped_q = (same_gene.get("models", {}).get("step", {}) or {}).get(
        "q_per_step", DEFAULT_TRANS_SWITCH_Q
    )
    lines += [
        ("- Shipped default (v1.3): the same-gene step-only fit "
         f"(q = {shipped_q:.4f}, shipped as "
         f"`DEFAULT_TRANS_SWITCH_Q = {DEFAULT_TRANS_SWITCH_Q}` in "
         "`mycoamr.zygosity.buffering`), block_bp off. The joint per-bp "
         "component is weak within the ≤600 bp short-read reach and "
         "extrapolates strongly beyond it, so it stays off unless long "
         "reads measure it (`docs/LONGREAD_VALIDATION_PLAN.md`; assessed "
         "in the long-read section below when pilot counts are present). "
         f"P(trans) = 0.5 × (1 − (1 − 2q)^steps): ≈{0.5 * 2 * DEFAULT_TRANS_SWITCH_Q:.3f} for adjacent "
         "het sites, rising toward the 0.5 asymptote as steps "
         "accumulate. The model is a direct measurement to "
         f"≤{DEFAULT_TRANS_MEASURED_MAX_DISTANCE_BP} bp / "
         f"≤{DEFAULT_TRANS_MEASURED_MAX_STEPS} het steps "
         "(`DEFAULT_TRANS_MEASURED_*` in `mycoamr.zygosity.buffering`); "
         "separations beyond that keep the modelled probability but "
         "carry an explicit extrapolation caveat per estimate. With no "
         "het positions supplied, or with "
         "`trans_q=None`, unresolved partners ride on the flat 0.5 — "
         "the pre-v1.3 behaviour, recoverable explicitly."),
        "",
    ]
    return lines


def _longread_trans_lines(longread: dict) -> list[str]:
    """Markdown for the long-read validation section of the trans prior."""
    verdict_text = {
        "consistent_with_short_read_step_model": (
            "every populated distance bin's Wilson interval includes the "
            "short-read step-model prediction, so the shipped prior "
            "stands — now as a long-range measurement, not an "
            "extrapolation"
        ),
        "systematically_below_step_model": (
            "long-range trans fractions fall systematically below the "
            "short-read step-model prediction; the per-bp refit below "
            "is the candidate replacement shipped default"
        ),
        "systematically_above_step_model": (
            "long-range trans fractions rise systematically above the "
            "short-read step-model prediction; the refit below is the "
            "candidate replacement shipped default"
        ),
        "no_resolved_pairs": "no resolved long-read pairs to assess",
        "inconsistent": (
            "bins disagree with the short-read step model in mixed "
            "directions; neither the shipped prior nor a blanket refit "
            "is endorsed by this pilot alone"
        ),
    }
    lines = [
        "## Long-read validation of the trans prior (SC5314 ONT pilot)",
        "",
        ("Source: `data/validation/longread/trans_prior_*.json` "
         "(`examples/measure_trans_prior.py` on the minimap2-mapped ONT "
         "SC5314 BAM, het sites ascertained from the matched Illumina "
         f"SC5314 build; files: {', '.join(longread.get('files', []))}). "
         "Assessed against the short-read same-gene step fit "
         f"(q = {float(longread.get('q_short_read', DEFAULT_TRANS_SWITCH_Q)):.4f}) "
         "by distance bin under the decision criteria in "
         "`docs/LONGREAD_VALIDATION_PLAN.md`."),
        "",
    ]
    for label, title in (
        ("same_gene_coding", "Same-coding-gene pairs (buffering population)"),
        ("genomewide", "Genome-wide pairs"),
    ):
        assessment = longread.get(label) or {}
        if not assessment:
            continue
        lines += [
            f"### {title}",
            "",
            "| distance bin | cis | trans | observed trans fraction (Wilson 95%) | short-read step-model prediction | CI includes model | mean steps |",
            "|---|---:|---:|---:|---:|---|---:|",
        ]
        for row in assessment.get("by_distance_bin", []):
            predicted = row.get("predicted_trans_fraction")
            lines.append(
                f"| {row['distance_bin']} | {row['cis']:,} | {row['trans']:,} | "
                f"{row['trans_fraction']:.3f} ({row['wilson_lo']:.3f}–{row['wilson_hi']:.3f}) | "
                f"{'—' if predicted is None else f'{predicted:.3f}'} | "
                f"{'—' if row.get('ci_includes_prediction') is None else ('yes' if row['ci_includes_prediction'] else 'no')} | "
                f"{row.get('mean_steps', 0):.1f} |"
            )
        lines.append("")
        refit = assessment.get("refit") or {}
        models = refit.get("models") or {}
        if models:
            step = models.get("step", {})
            bp = models.get("bp", {})
            both = models.get("both", {})
            lines.append(
                f"- Long-read refits on the same records: step-only q = "
                f"{step.get('q_per_step', float('nan')):.4f} "
                f"(AIC {step.get('aic', float('nan')):.1f}); per-bp-only block = "
                f"{bp.get('block_bp', float('nan')):.0f} bp "
                f"(AIC {bp.get('aic', float('nan')):.1f}); joint q = "
                f"{both.get('q_per_step', float('nan')):.4f}, block = "
                f"{both.get('block_bp', float('nan')):.0f} bp "
                f"(AIC {both.get('aic', float('nan')):.1f}); "
                f"resolved pairs {refit.get('n_resolved_pairs', 0):,}."
            )
        verdict = str(assessment.get("verdict", ""))
        lines.append(
            f"- Verdict ({label}): **{verdict}** — "
            f"{verdict_text.get(verdict, 'see docs/LONGREAD_VALIDATION_PLAN.md')}."
        )
        lines.append("")
    return lines


def render_markdown(report: dict) -> str:
    emp = report["empirical_residual_het"]
    pooled = emp["pooled_density_ratio"]
    trans = report["empirical_trans"]
    lines = [
        "# Buffering prior calibration",
        "",
        ("Generated by `examples/calibrate_buffering_priors.py`. The "
        "buffering defaults are `loh_residual_het=0.02`, "
        "`p_trans_unresolved=0.5` (the large-separation asymptote), and "
        f"`trans_switch_q={DEFAULT_TRANS_SWITCH_Q}` per het-site step "
        "(v1.3 measured model, used when het-site steps between focal "
        "and partner are counted; "
        "`trans_q=None` recovers the flat 0.5 of v1.2). This report "
        "measures all three and bounds what their uncertainty does to "
        "P(no wild-type copy)."),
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
        "independence value. The interval above is the measured bound "
        "for resolved short-range pairs; the next section measures how "
        "fast the trans probability actually rises with het-site steps "
        "genome-wide (the v1.3 model), rather than assuming flat 0.5."),
        "",
    ]
    measured = report.get("measured_trans_prior") or {}
    if measured.get("available"):
        lines += _measured_trans_lines(measured)
    longread = report.get("longread_trans_prior") or {}
    if longread.get("available"):
        lines += _longread_trans_lines(longread)
    lines += [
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
    measured_vs_flat = sens.get("trans_measured_vs_flat")
    if measured_vs_flat:
        lines.append(
            "- trans_measured_vs_flat (v1.3 het-step model vs flat 0.5, "
            "one unresolved partner, steps counted from each isolate's "
            f"het sites): median |ΔP(no WT)| "
            f"{measured_vs_flat['median_abs_delta']:.4f}, mean "
            f"{measured_vs_flat['mean_abs_delta']:.4f}, max "
            f"{measured_vs_flat['max_abs_delta']:.3f} "
            f"(n={int(measured_vs_flat['n'])})"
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
    parser.add_argument(
        "--trans-prior-dir",
        type=Path,
        default=Path("data/validation/trans_prior"),
    )
    parser.add_argument(
        "--longread-trans-prior-dir",
        type=Path,
        default=Path("data/validation/longread"),
        help="long-read trans_prior_*.json counts (SC5314 ONT pilot)",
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
    print("measured trans prior (trans_prior JSONs)...")
    measured_trans = measured_trans_prior(args.trans_prior_dir)
    same_gene_step = (
        ((measured_trans.get("same_gene_coding") or {}).get("models", {}) or {}).get(
            "step", {}
        )
    )
    q_short = float(same_gene_step.get("q_per_step", DEFAULT_TRANS_SWITCH_Q))
    print("long-read trans prior assessment...")
    longread_trans = longread_trans_prior(
        args.longread_trans_prior_dir, q_short=q_short
    )
    print("synthetic calibration...")
    synthetic_loh: dict[str, Any] = synthetic_loh_calibration(reps=args.reps, seed=args.seed)
    synthetic_trans = synthetic_trans_calibration(reps=args.reps, seed=args.seed)
    print("sensitivity on real sites...")
    sensitivity = sensitivity_on_real_sites(args.batch_dir, args.species, pooled_eps)

    report = {
        "defaults": {
            "loh_residual_het": DEFAULT_LOH_RESIDUAL_HET,
            "p_trans_unresolved": DEFAULT_P_TRANS_UNRESOLVED,
            "trans_switch_q": DEFAULT_TRANS_SWITCH_Q,
            "trans_block_bp": None,
            "trans_measured_max_distance_bp": DEFAULT_TRANS_MEASURED_MAX_DISTANCE_BP,
            "trans_measured_max_steps": DEFAULT_TRANS_MEASURED_MAX_STEPS,
        },
        "empirical_residual_het": empirical,
        "empirical_trans": trans,
        "measured_trans_prior": measured_trans,
        "longread_trans_prior": longread_trans,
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
    if measured_trans.get("available"):
        same_gene_fit = measured_trans.get("same_gene_coding") or {}
        step_model = (same_gene_fit.get("models", {}) or {}).get("step", {})
        if step_model:
            print(
                "measured trans prior (same-gene, step-only): "
                f"q={step_model['q_per_step']:.4f} "
                f"(shipped {DEFAULT_TRANS_SWITCH_Q}, "
                f"n={same_gene_fit.get('n_resolved_pairs')})"
            )
    if longread_trans.get("available"):
        for label in ("same_gene_coding", "genomewide"):
            assessment = longread_trans.get(label) or {}
            if assessment:
                print(
                    f"long-read trans prior ({label}): verdict "
                    f"{assessment.get('verdict')} "
                    f"(n={assessment.get('n_resolved_pairs')}, "
                    f"vs short-read q={q_short:.4f})"
                )
    for scenario, metrics in synthetic_loh.items():
        print(f"{scenario}: Brier={metrics['brier']:.4f}")
    print(f"wrote {args.outdir / 'buffering_calibration.json'}")
    print(f"wrote {args.outdir / 'buffering_calibration.md'}")
    print(f"wrote {args.outdir / 'buffering_calibration.svg'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

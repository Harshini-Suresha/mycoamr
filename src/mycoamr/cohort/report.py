"""Assemble the pre-registered cohort analysis from called VCFs.

This module does not decide what to test after seeing the data. It executes
``ANALYSIS_PLAN.md``: series endpoints, the coverage exclusion, the primary
Spearman test, the secondary endpoints, and the mixed-effects model. Missing
inputs are counted and named, never imputed.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
from collections.abc import Sequence
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from mycoamr.annotate import ResistanceIndex
from mycoamr.cohort.enrichment import enrichment
from mycoamr.cohort.manifest import Isolate, Series, load_manifest, series
from mycoamr.cohort.metrics import (
    GENOME_BP,
    MIN_COVERED,
    SPECIES,
    SampleAnalysis,
    analyse,
    resistance_calls,
)
from mycoamr.cohort.stats import (
    benjamini_hochberg,
    bootstrap_ci,
    mixed_effects,
    permutation_p,
    spearman,
)
from mycoamr.zygosity import compare

VCF_SUFFIXES = (".csq.vcf.gz", ".csq.vcf", ".vcf.gz", ".vcf")


def _dirs(results: Path | str | Sequence[Path | str]) -> list[Path]:
    if isinstance(results, (str, Path)):
        return [Path(results)]
    return [Path(p) for p in results]


def find_vcf(results: Path | str | Sequence[Path | str], run: str) -> Path | None:
    for directory in _dirs(results):
        for suffix in VCF_SUFFIXES:
            path = directory / f"{run}{suffix}"
            if path.exists():
                return path
    return None


def find_coverage(
    results: Path | str | Sequence[Path | str], run: str
) -> Path | None:
    for directory in _dirs(results):
        path = directory / f"{run}.cov.bed"
        if path.exists():
            return path
    return None


def read_depths(
    paths: Path | str | Sequence[Path | str] | None,
) -> dict[str, float]:
    """Mean depth per run from one or more ``depths.tsv`` files.

    Later files do not overwrite an existing run: each run belongs to one
    batch, so a duplicate would be a copy, and the first reading is kept.
    """
    if paths is None:
        return {}
    if isinstance(paths, (str, Path)):
        paths = [paths]
    out: dict[str, float] = {}
    for path in paths:
        path = Path(path)
        if not path.exists():
            continue
        with path.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                run = row.get("run", "")
                if run in out:
                    continue
                try:
                    out[run] = float(row.get("mean_depth", ""))
                except (TypeError, ValueError):
                    continue
    return out


def collect(
    results: Path | str | Sequence[Path | str],
    isolates: list[Isolate],
    index: ResistanceIndex,
    depths: dict[str, float] | None = None,
    min_coverage: float = MIN_COVERED,
) -> tuple[dict[str, SampleAnalysis], list[dict[str, str]]]:
    """Analyse every isolate whose VCF exists; name everything missing."""
    analyses: dict[str, SampleAnalysis] = {}
    missing: list[dict[str, str]] = []
    depths = depths or {}
    for isolate in isolates:
        vcf = find_vcf(results, isolate.run)
        if vcf is None:
            missing.append({"run": isolate.run, "reason": "no VCF in results"})
            continue
        try:
            analyses[isolate.run] = analyse(
                isolate.run,
                vcf,
                index,
                coverage_path=find_coverage(results, isolate.run),
                min_coverage=min_coverage,
                mean_depth=depths.get(isolate.run),
            )
        except Exception as exc:
            missing.append(
                {"run": isolate.run, "reason": f"{type(exc).__name__}: {exc}"}
            )
    return analyses, missing


def _series_row(member: Series, analyses: dict[str, SampleAnalysis]) -> dict[str, Any]:
    baseline, endpoint = member.baseline, member.endpoint
    if baseline is None or endpoint is None:
        raise ValueError(f"patient {member.patient} has no usable endpoints")
    before = analyses.get(baseline.run)
    after = analyses.get(endpoint.run)
    row: dict[str, Any] = {
        "patient": member.patient,
        "baseline_run": baseline.run,
        "baseline_isolate": baseline.isolate,
        "baseline_mic": baseline.mic,
        "endpoint_run": endpoint.run,
        "endpoint_isolate": endpoint.isolate,
        "endpoint_mic": endpoint.mic,
        "mic_fold_change": member.mic_fold_change,
        "complete": before is not None and after is not None,
    }
    if before is None or after is None:
        row["exclusion"] = "baseline or endpoint VCF missing"
        return row
    bm, em = before.metrics, after.metrics
    row.update(
        {
            "baseline_unbuffered": bm.unbuffered,
            "endpoint_unbuffered": em.unbuffered,
            "unbuffered_delta": em.unbuffered - bm.unbuffered,
            "baseline_expected_unbuffered": bm.expected_unbuffered,
            "endpoint_expected_unbuffered": em.expected_unbuffered,
            "expected_unbuffered_delta": (
                em.expected_unbuffered - bm.expected_unbuffered
                if bm.expected_unbuffered is not None
                and em.expected_unbuffered is not None
                else None
            ),
            "baseline_buffering_n_assessed": bm.buffering_n_assessed,
            "endpoint_buffering_n_assessed": em.buffering_n_assessed,
            "baseline_loh_bp": bm.loh_bp,
            "endpoint_loh_bp": em.loh_bp,
            "loh_delta_bp": (
                em.loh_bp - bm.loh_bp
                if bm.loh_bp is not None and em.loh_bp is not None
                else None
            ),
            "loh_exclusion": (
                ""
                if bm.loh_bp is not None and em.loh_bp is not None
                else "LOH missing (coverage rule)"
            ),
            "baseline_loh_hmm_bp": bm.loh_bp_hmm,
            "endpoint_loh_hmm_bp": em.loh_bp_hmm,
            "loh_hmm_delta_bp": (
                em.loh_bp_hmm - bm.loh_bp_hmm
                if bm.loh_bp_hmm is not None and em.loh_bp_hmm is not None
                else None
            ),
            "loh_hmm_usable": bm.loh_hmm_usable and em.loh_hmm_usable,
            "endpoint_loh_hmm_false_bp": em.loh_hmm_expected_false_bp,
            "baseline_coverage": bm.coverage_fraction,
            "endpoint_coverage": em.coverage_fraction,
            "buffer_losses": compare(
                resistance_calls(before.calls),
                resistance_calls(after.calls),
                loh_before=before.loh_map,
                loh_after=after.loh_map,
                phase_before=before.phase,
                phase_after=after.phase,
            ).buffer_losses,
        }
    )
    b_cov = bm.coverage_fraction
    e_cov = em.coverage_fraction
    row["baseline_het_per_mb"] = (
        bm.heterozygous / (b_cov * GENOME_BP / 1_000_000)
        if b_cov
        else None
    )
    row["endpoint_het_per_mb"] = (
        em.heterozygous / (e_cov * GENOME_BP / 1_000_000)
        if e_cov
        else None
    )
    row["het_density_delta"] = (
        row["endpoint_het_per_mb"] - row["baseline_het_per_mb"]
        if row["baseline_het_per_mb"] is not None
        and row["endpoint_het_per_mb"] is not None
        else None
    )
    return row


def _correlate(
    pairs: list[tuple[float, float]],
) -> dict[str, Any]:
    """Spearman with the pre-registered interval and permutation test."""
    x = [p[0] for p in pairs]
    y = [p[1] for p in pairs]
    if len(pairs) < 3:
        return {
            "n": len(pairs),
            "rho": None,
            "p": None,
            "ci": None,
            "note": "fewer than 3 pairs; no test",
        }
    rho = spearman(x, y)
    return {
        "n": len(pairs),
        "rho": None if math.isnan(rho) else rho,
        "p": permutation_p(x, y),
        "ci": bootstrap_ci(x, y),
        "note": "",
    }


def build_report(
    manifest_path: Path | str,
    results: Path | str | Sequence[Path | str],
    index: ResistanceIndex,
    depths_path: Path | str | Sequence[Path | str] | None = None,
    min_coverage: float = MIN_COVERED,
    plan_path: Path | str | None = None,
) -> dict[str, Any]:
    """Run the analysis and return a JSON-serialisable report."""
    manifest_path = Path(manifest_path)
    results_dirs = _dirs(results)
    isolates = load_manifest(manifest_path)
    members = series(isolates)
    depths = read_depths(depths_path)
    analyses, missing = collect(
        results_dirs, isolates, index, depths, min_coverage=min_coverage
    )

    rows = [_series_row(m, analyses) for m in members]
    complete = [r for r in rows if r.get("complete")]

    primary_pairs = [
        (math.log2(r["mic_fold_change"]), r["unbuffered_delta"])
        for r in complete
        if r["mic_fold_change"] and r["mic_fold_change"] > 0
    ]
    primary = _correlate(primary_pairs)

    secondary_pairs = {
        "endpoint_unbuffered_vs_log2_mic": [
            (math.log2(i.mic), analyses[i.run].metrics.unbuffered)
            for i in isolates
            if i.mic and i.run in analyses
        ],
        "buffer_losses_vs_log2_fold": [
            (math.log2(r["mic_fold_change"]), r["buffer_losses"])
            for r in complete
            if r["mic_fold_change"] and r["mic_fold_change"] > 0
        ],
        "loh_bp_vs_log2_fold": [
            (math.log2(r["mic_fold_change"]), r["loh_delta_bp"])
            for r in complete
            if r["mic_fold_change"]
            and r["mic_fold_change"] > 0
            and r["loh_delta_bp"] is not None
        ],
        "het_density_vs_log2_fold": [
            (math.log2(r["mic_fold_change"]), r["het_density_delta"])
            for r in complete
            if r["mic_fold_change"]
            and r["mic_fold_change"] > 0
            and r["het_density_delta"] is not None
        ],
    }
    sensitivity_pairs = [
        (math.log2(r["mic_fold_change"]), r["unbuffered_delta"])
        for r in complete
        if r["mic_fold_change"]
        and r["mic_fold_change"] > 0
        and (r.get("baseline_coverage") or 0) >= min_coverage
        and (r.get("endpoint_coverage") or 0) >= min_coverage
    ]
    # Probabilistic sensitivity (ANALYSIS_PLAN.md v1.2): expected
    # unbuffered delta from the joint P(no wild-type copy), beside the
    # pre-registered hard-count primary. Not in the BH family.
    expected_pairs = [
        (math.log2(r["mic_fold_change"]), r["expected_unbuffered_delta"])
        for r in complete
        if r["mic_fold_change"]
        and r["mic_fold_change"] > 0
        and r.get("expected_unbuffered_delta") is not None
    ]
    expected_delta_by_series = {
        row["patient"]: row["expected_unbuffered_delta"]
        for row in complete
        if row.get("expected_unbuffered_delta") is not None
    }
    secondary = {name: _correlate(pairs) for name, pairs in secondary_pairs.items()}
    hmm_delta = {
        row["patient"]: row["loh_hmm_delta_bp"]
        for row in complete
        if row.get("loh_hmm_delta_bp") is not None
    }
    hmm_usable = [
        row["patient"] for row in complete if row.get("loh_hmm_usable")
    ]
    adjusted = benjamini_hochberg(
        [stats["p"] for stats in secondary.values()]
    )
    for name, adjusted_p in zip(secondary, adjusted, strict=False):
        secondary[name]["p_bh"] = adjusted_p

    model_rows: list[dict[str, object]] = []
    by_patient = {m.patient: m for m in members}
    for isolate in isolates:
        analysis = analyses.get(isolate.run)
        member = by_patient.get(isolate.patient)
        if analysis is None or isolate.mic is None or member is None:
            continue
        model_rows.append(
            {
                "run": isolate.run,
                "patient": isolate.patient,
                "unbuffered": analysis.metrics.unbuffered,
                "log2_mic": math.log2(isolate.mic),
                "timepoint": member.mic_rank(isolate),
            }
        )

    plan_hash = None
    if plan_path is not None and Path(plan_path).exists():
        plan_hash = hashlib.sha256(Path(plan_path).read_bytes()).hexdigest()

    return {
        "generated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "plan_sha256": plan_hash,
        "manifest": str(manifest_path),
        "results": [str(directory) for directory in results_dirs],
        "min_coverage": min_coverage,
        "genome_bp": GENOME_BP,
        "isolates_expected": len(isolates),
        "isolates_analysed": len(analyses),
        "missing": missing,
        "series": rows,
        "primary": {
            "endpoint": "unbuffered_delta vs log2(MIC fold change)",
            **primary,
        },
        "secondary": secondary,
        "sensitivity": {
            "primary_excluding_low_coverage": _correlate(sensitivity_pairs),
            "buffering_probabilistic": {
                "label": "not pre-registered (ANALYSIS_PLAN.md v1.2)",
                "endpoint": (
                    "expected_unbuffered_delta vs log2(MIC fold change)"
                ),
                **_correlate(expected_pairs),
                "series": expected_delta_by_series,
                "note": (
                    "Per-variant P(no wild-type copy) from "
                    "mycoamr.zygosity.buffering, summed per isolate. "
                    "Reported beside the pre-registered hard unbuffered "
                    "count; it does not replace the primary endpoint and "
                    "is not part of the BH family."
                ),
            },
            "loh_hmm": {
                "label": "not pre-registered",
                "note": (
                    "The coverage-aware HMM separates windows that were "
                    "sequenced from windows that merely held no heterozygous "
                    "calls. These values are reported beside the counting scan "
                    "as descriptive context; no hypothesis test is run on them "
                    "and no registered endpoint is substituted."
                ),
                "series_with_delta": hmm_delta,
                "series_usable_both_ends": hmm_usable,
            },
        },
        "prediction3": enrichment(analyses, isolates),
        "mixed_model": mixed_effects(
            model_rows, random_slope=True, n_bootstrap=1000
        ),
        "note": (
            "BH is applied across the four secondary endpoints, not across "
            "series; one pair per series has no within-series test."
        ),
    }


def _fmt(value: object, digits: int = 3) -> str:
    if value is None:
        return "—"
    if isinstance(value, float):
        if math.isnan(value):
            return "—"
        return f"{value:.{digits}f}"
    return str(value)


def render_markdown(report: dict[str, Any]) -> str:
    """A human-readable rendering of the same report, nulls included."""
    lines = [
        "# Cohort analysis",
        "",
        f"- Generated: {report['generated']}",
        (f"- Isolates expected/analysed: "
        f"{report['isolates_expected']}/{report['isolates_analysed']}"),
        (f"- Coverage rule: >= {report['min_coverage']:.0%} of "
        f"{report['genome_bp']:,} bp"),
        f"- Analysis plan SHA-256: {report['plan_sha256'] or 'not supplied'}",
        "",
        "## Series (pre-registered endpoints)",
        "",
        ("| patient | baseline | MIC | endpoint | MIC | fold | Δunbuffered | "
        "ΔLOH bp | buffer losses | exclusion |"),
        "|---|---|---:|---|---:|---:|---:|---:|---:|---|",
    ]
    for row in report["series"]:
        lines.append(
            "| {patient} | {baseline_run} ({baseline_isolate}) | {baseline_mic} | "
            "{endpoint_run} ({endpoint_isolate}) | {endpoint_mic} | {fold} | "
            "{du} | {dloh} | {bl} | {ex} |".format(
                patient=row["patient"],
                baseline_run=row["baseline_run"],
                baseline_isolate=row["baseline_isolate"],
                baseline_mic=_fmt(row["baseline_mic"]),
                endpoint_run=row["endpoint_run"],
                endpoint_isolate=row["endpoint_isolate"],
                endpoint_mic=_fmt(row["endpoint_mic"]),
                fold=_fmt(row.get("mic_fold_change"), 2),
                du=_fmt(row.get("unbuffered_delta")),
                dloh=_fmt(row.get("loh_delta_bp")),
                bl=_fmt(row.get("buffer_losses")),
                ex=row.get("exclusion") or row.get("loh_exclusion") or "",
            )
        )

    primary = report["primary"]
    lines += [
        "",
        "## Primary endpoint",
        "",
        f"**{primary['endpoint']}**",
        "",
        f"- n = {primary['n']}",
        f"- Spearman rho = {_fmt(primary['rho'])}",
        f"- 95% bootstrap CI = {primary['ci'] or '—'}",
        f"- permutation p = {_fmt(primary['p'], 4)}",
    ]
    if primary["note"]:
        lines.append(f"- {primary['note']}")

    lines += [
        "",
        "## Secondary endpoints",
        "",
        "| endpoint | n | rho | 95% CI | p | BH-adjusted p |",
        "|---|---:|---:|---|---:|---:|",
    ]
    for name, stats in report["secondary"].items():
        lines.append(
            f"| {name} | {stats['n']} | {_fmt(stats['rho'])} | "
            f"{stats['ci'] or '—'} | {_fmt(stats['p'], 4)} | "
            f"{_fmt(stats['p_bh'], 4)} |"
        )

    sensitivity = report["sensitivity"]["primary_excluding_low_coverage"]
    lines += [
        "",
        "## Sensitivity: low-coverage isolates excluded",
        "",
        (f"- n = {sensitivity['n']}, rho = {_fmt(sensitivity['rho'])}, "
        f"p = {_fmt(sensitivity['p'], 4)}, CI = {sensitivity['ci'] or '—'}"),
    ]

    buffering = report["sensitivity"].get("buffering_probabilistic")
    if buffering is not None:
        lines += [
            "",
            "## Sensitivity: probabilistic buffering (not pre-registered)",
            "",
            (
                f"- n = {buffering['n']}, rho = {_fmt(buffering['rho'])}, "
                f"p = {_fmt(buffering['p'], 4)}, "
                f"CI = {buffering['ci'] or '—'}"
            ),
        ]
        for patient, delta in buffering.get("series", {}).items():
            lines.append(f"- {patient}: Δexpected unbuffered = {_fmt(delta)}")
        lines += ["", f"_{buffering['note']}_"]

    hmm = report["sensitivity"].get("loh_hmm")
    if hmm is not None:
        lines += [
            "",
            "## Sensitivity: coverage-aware HMM LOH (not pre-registered)",
            "",
            (f"- series with both endpoints assessed: "
            f"{len(hmm['series_with_delta'])}"),
            (f"- series usable at both ends: "
            f"{len(hmm['series_usable_both_ends'])}"),
        ]
        for patient, delta in hmm["series_with_delta"].items():
            lines.append(f"- {patient}: ΔLOH (HMM) = {_fmt(delta)} bp")
        lines += ["", f"_{hmm['note']}_"]

    prediction3 = report.get("prediction3", {})
    lines += [
        "",
        "## Prediction 3: LOH at resistance loci (pre-registered extension)",
        "",
    ]
    if not prediction3.get("available"):
        lines.append(
            f"Not testable: {prediction3.get('reason') or 'no assayable loci'}"
        )
    else:
        lines += [
            (f"- Assayable isolates: {prediction3['isolates_with_loci']}; "
            f"resistance loci: {prediction3['loci']}"),
            (f"- Loci in LOH: {prediction3['observed']}; "
            f"matched-null expected: {_fmt(prediction3['expected'])}; "
            f"ratio: {_fmt(prediction3['ratio'])}"),
            (f"- One-sided permutation p = {_fmt(prediction3['p'], 4)} "
            f"({prediction3['permutations']:,} permutations, "
            f"seed {prediction3['seed']})"),
        ]
        if prediction3.get("skipped"):
            lines.append(
                f"- Loci skipped (no covered bases): {prediction3['skipped']}"
            )
        if prediction3.get("note"):
            lines.append(f"- {prediction3['note']}")
        lines += [
            "",
            "| run | patient | loci | in LOH | expected | ratio | skipped |",
            "|---|---|---:|---:|---:|---:|---:|",
        ]
        for row in prediction3["rows"]:
            lines.append(
                f"| {row['run']} | {row['patient']} | {row['loci']} | "
                f"{row['in_loh']} | {_fmt(row['expected'])} | "
                f"{_fmt(row['ratio'])} | {row['skipped']} |"
            )
        lines += [
            "",
            (f"_Null: {prediction3['null']}. "
            f"Limitation: {prediction3['limitation']}. "
            "Not part of the BH family; one pre-specified test._"),
        ]

    model = report["mixed_model"]
    lines += ["", "## Mixed-effects model", ""]
    if not model.get("available"):
        lines.append(f"Not fitted: {model.get('reason')}")
    else:
        lines.append(
            f"- {model['n_isolates']} isolates, {model['n_patients']} patients, "
            f"converged: {model['converged']}"
        )
        lines.append(
            f"- random intercept variance: "
            f"{_fmt(model['random_intercept_variance'])}"
        )
        lines.append("")
        lines.append("| term | estimate | SE | 95% CI | p |")
        lines.append("|---|---:|---:|---|---:|")
        for term, coef in model["coefficients"].items():
            lines.append(
                f"| {term} | {_fmt(coef['estimate'])} | {_fmt(coef['se'])} | "
                f"({_fmt(coef['ci_low'])}, {_fmt(coef['ci_high'])}) | "
                f"{_fmt(coef['p'], 4)} |"
            )
        slope = model.get("random_slope")
        if slope is not None:
            if slope.get("available"):
                lines.append(
                    f"\nRandom slope on timepoint (per patient): converged "
                    f"{slope['converged']}, log-likelihood "
                    f"{_fmt(slope.get('loglik'))} vs intercept-only "
                    f"{_fmt(model.get('loglik'))}; random slope variance "
                    f"{_fmt(slope.get('random_slope_variance'))}."
                )
            else:
                lines.append(
                    f"\nRandom-slope model not fitted: {slope.get('reason')}"
                )
        bootstrap = model.get("bootstrap")
        if bootstrap is not None and bootstrap.get("n_successful"):
            lines.append(
                f"\nCluster bootstrap ({bootstrap['unit']}, "
                f"{bootstrap['n_successful']}/{bootstrap['n_requested']} "
                f"fits, seed {bootstrap['seed']}): log2(MIC) estimate "
                f"median {_fmt(bootstrap.get('log2_mic_median'))}, "
                f"95% CI ({_fmt(bootstrap.get('log2_mic_ci_low'))}, "
                f"{_fmt(bootstrap.get('log2_mic_ci_high'))})."
            )
        lines.append(f"\n{model['note']}")

    if report["missing"]:
        lines += ["", "## Missing VCFs", ""]
        for item in report["missing"]:
            lines.append(f"- {item['run']}: {item['reason']}")

    lines += [
        "",
        f"_{report['note']}_",
        "",
    ]
    return "\n".join(lines)


def write_report(report: dict[str, Any], markdown: Path, js: Path) -> None:
    markdown.parent.mkdir(parents=True, exist_ok=True)
    js.parent.mkdir(parents=True, exist_ok=True)
    markdown.write_text(render_markdown(report), encoding="utf-8")
    js.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


def analysis_from_args(
    results: Path | str | Sequence[Path | str],
    manifest: Path,
    records_path: Path | None = None,
    depths: Path | str | Sequence[Path | str] | None = None,
    species: str = SPECIES,
    min_coverage: float = MIN_COVERED,
    plan: Path | None = None,
) -> dict[str, Any]:
    """Load FungAMR, build the index, and run the whole report."""
    from mycoamr.databases import fungamr

    records, _ = fungamr.load(records_path)
    index = ResistanceIndex(records, species)
    return build_report(
        manifest,
        results,
        index,
        depths_path=depths,
        min_coverage=min_coverage,
        plan_path=plan,
    )


__all__ = [
    "analysis_from_args",
    "build_report",
    "collect",
    "find_coverage",
    "find_vcf",
    "read_depths",
    "render_markdown",
    "write_report",
]

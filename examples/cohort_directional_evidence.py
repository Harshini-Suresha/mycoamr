"""Report the cohort primary endpoint's directional evidence, honestly.

Supplementary, post hoc analysis (2026-12-15): the bootstrap proportion
``P*(rho* > 0)`` for the pre-registered primary endpoint, beside the
existing 80%-power minimum-detectable-effect framing from
``examples/cohort_power_sensitivity.py``. Strengthened the same day
with a bias-corrected-and-accelerated (BCa) interval, a refined
high-resample run beside the primary-aligned one, and
leave-one-series-out stability — all resummaries of the same ten
series, none of them a new test or independent replication.

This script computes no new test. The pre-registered two-sided
permutation p is copied through unchanged; the bootstrap proportion is
a descriptive summary of the same resamples behind the primary 95% CI.
It is not a posterior probability that rho is positive, it is not a
one-sided p-value, and ``1 - P*(rho* > 0)`` must not be read as one.
Switching to a one-sided test after seeing the sign of the estimate
would be exactly the post hoc move this labelling exists to prevent.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

from mycoamr.cohort.stats import (
    SEED,
    bootstrap_bca_ci,
    bootstrap_directional,
    spearman,
)

LABEL = "post hoc supplementary — not pre-registered"
#: Resample count behind the primary percentile CI (ANALYSIS_PLAN.md).
PRIMARY_RESAMPLES = 10_000


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _primary_pairs(source: dict) -> list[dict[str, object]]:
    """The primary endpoint's pairs, exactly as ``build_report`` selects them."""
    pairs = []
    for row in source.get("series", []):
        fold = row.get("mic_fold_change")
        delta = row.get("unbuffered_delta")
        if not row.get("complete") or not fold or fold <= 0 or delta is None:
            continue
        pairs.append(
            {
                "patient": row.get("patient"),
                "log2_mic_fold_change": math.log2(float(fold)),
                "unbuffered_delta": float(delta),
            }
        )
    return pairs


def _mde_section(mde_path: Path, *, n: int, observed_rho: float, report_sha256: str) -> dict:
    source = json.loads(mde_path.read_text(encoding="utf-8"))
    if source.get("n") != n:
        raise ValueError(
            f"MDE n={source.get('n')} does not match primary n={n}"
        )
    recorded_rho = source.get("observed_spearman")
    if recorded_rho is None or abs(float(recorded_rho) - observed_rho) > 1e-6:
        raise ValueError(
            "MDE observed Spearman "
            f"{recorded_rho} does not match recomputed rho {observed_rho}"
        )
    recorded_input_sha = source.get("input_sha256")
    return {
        "source": mde_path.as_posix(),
        "source_sha256": _sha256(mde_path),
        "input_report_sha256_recorded": recorded_input_sha,
        # Recorded, not enforced: the cohort report may have been
        # regenerated since the (expensive) MDE simulation ran. The n
        # and observed-rho checks above are the substantive match.
        "input_report_sha256_matches_current_report": (
            recorded_input_sha == report_sha256
        ),
        "alpha_two_sided": source.get("alpha_two_sided"),
        "target_power": source.get("target_power"),
        "critical_absolute_spearman": source.get("critical_absolute_spearman"),
        "mde": source.get("mde"),
        "alternative_model": source.get("alternative_model"),
    }


def _leave_one_out(
    pairs: list[dict[str, object]],
    x: list[float],
    y: list[float],
    *,
    loo_resamples: int,
    seed: int,
) -> tuple[list[dict[str, object]], dict[str, object]]:
    """Directional summary with each series dropped in turn.

    Stability diagnostic, not cross-validation and not independent
    replication: it asks whether the sign of the estimate (and the
    bootstrap share above zero) is carried by any single series.
    """
    entries: list[dict[str, object]] = []
    for i, pair in enumerate(pairs):
        x_loo = x[:i] + x[i + 1 :]
        y_loo = y[:i] + y[i + 1 :]
        rho_loo = spearman(x_loo, y_loo)
        directional = bootstrap_directional(
            x_loo, y_loo, resamples=loo_resamples, seed=seed
        )
        entries.append(
            {
                "dropped_patient": pair.get("patient"),
                "rho_without": None if math.isnan(rho_loo) else rho_loo,
                "p_rho_gt_0_without": (
                    None if directional is None else directional["p_rho_gt_0"]
                ),
                "n_valid_without": (
                    None if directional is None else directional["n_valid"]
                ),
            }
        )
    rhos = [e["rho_without"] for e in entries if e["rho_without"] is not None]
    props = [
        e["p_rho_gt_0_without"]
        for e in entries
        if e["p_rho_gt_0_without"] is not None
    ]
    def _worst(key: str, values: list) -> object:
        if not values:
            return None
        target = min(values)  # type: ignore[arg-type]
        return next(e["dropped_patient"] for e in entries if e[key] == target)

    summary: dict[str, object] = {
        "n_dropped": len(entries),
        "loo_resamples": loo_resamples,
        "seed": seed,
        "rho_min": min(rhos) if rhos else None,
        "rho_max": max(rhos) if rhos else None,
        "p_rho_gt_0_min": min(props) if props else None,
        "p_rho_gt_0_max": max(props) if props else None,
        "weakest_patient_by_rho": _worst("rho_without", rhos),
        "weakest_patient_by_p": _worst("p_rho_gt_0_without", props),
    }
    return entries, summary


def analyze(
    report_path: Path,
    *,
    mde_path: Path | None = None,
    resamples: int = 100_000,
    primary_resamples: int = PRIMARY_RESAMPLES,
    loo_resamples: int = 20_000,
    seed: int = SEED,
) -> dict[str, object]:
    if min(resamples, primary_resamples, loo_resamples) < 1:
        raise ValueError("resamples counts must be positive")
    source = json.loads(report_path.read_text(encoding="utf-8"))
    primary = source["primary"]
    pairs = _primary_pairs(source)
    if len(pairs) != primary["n"]:
        raise ValueError(
            f"Primary n={primary['n']} does not match "
            f"{len(pairs)} complete series with usable pairs"
        )
    x = [float(p["log2_mic_fold_change"]) for p in pairs]
    y = [float(p["unbuffered_delta"]) for p in pairs]
    observed_rho = spearman(x, y)
    if not math.isfinite(observed_rho):
        raise ValueError("The primary endpoint has no estimable Spearman correlation")
    if primary.get("rho") is not None and abs(float(primary["rho"]) - observed_rho) > 1e-6:
        raise ValueError(
            "Stored primary rho "
            f"{primary['rho']} does not match recomputed rho {observed_rho}"
        )
    directional = bootstrap_directional(x, y, resamples=resamples, seed=seed)
    if directional is None:
        raise ValueError("Too few valid bootstrap resamples for a directional summary")
    if resamples == primary_resamples:
        directional_primary = directional
    else:
        directional_primary = bootstrap_directional(
            x, y, resamples=primary_resamples, seed=seed
        )
    bca = bootstrap_bca_ci(x, y, resamples=primary_resamples, seed=seed)
    loo_entries, loo_summary = _leave_one_out(
        pairs, x, y, loo_resamples=loo_resamples, seed=seed
    )

    report_sha256 = _sha256(report_path)
    mde = None
    if mde_path is not None:
        mde = _mde_section(
            mde_path, n=int(primary["n"]), observed_rho=observed_rho,
            report_sha256=report_sha256,
        )
    ci = primary.get("ci")
    return {
        "label": LABEL,
        "input_report": report_path.as_posix(),
        "input_sha256": report_sha256,
        "analysis_plan_sha256": source.get("plan_sha256"),
        "n": int(primary["n"]),
        "pairs": pairs,
        "observed_spearman": observed_rho,
        # Copied through verbatim: the pre-registered two-sided test.
        "observed_permutation_p_two_sided": primary.get("p"),
        "observed_bootstrap_ci_95": list(ci) if ci is not None else None,
        "primary_test": (
            "pre-registered two-sided permutation test, unchanged; "
            "no one-sided test is computed here"
        ),
        "directional_bootstrap": directional,
        "directional_primary_aligned": directional_primary,
        "bca_ci95": list(bca) if bca is not None else None,
        "leave_one_out": loo_entries,
        "leave_one_out_summary": loo_summary,
        "mde_80pct": mde,
        "limitations": [
            "Post hoc supplementary summary, added after the primary result was seen; descriptive only.",
            "P*(rho* > 0) is a bootstrap resampling proportion, not a posterior probability that rho > 0.",
            "1 - P*(rho* > 0) is not a one-sided p-value and must not be reported as one.",
            "The pre-registered two-sided primary test is unchanged; the direction of the estimate does not re-sign it.",
            "Not part of the Benjamini-Hochberg secondary family and not a new endpoint.",
            "BCa, the refined resample run, and leave-one-out are resummaries of the same ten series: robustness to resampling or to dropping one series is not independent replication (more series are the only real strengthening).",
            "The MDE section reuses the existing Gaussian-copula design-sensitivity simulation; it is model-based, not observed power.",
        ],
    }


def _fmt(value: object, digits: int = 3) -> str:
    if value is None:
        return "—"
    if isinstance(value, float):
        return f"{value:.{digits}f}"
    return str(value)


def render_markdown(report: dict) -> str:
    d = report["directional_bootstrap"]
    lines = f"""# Cohort primary endpoint: directional evidence (supplementary)

{report['label']}. This page summarises the *direction* of the
pre-registered primary estimate without changing its test.

## Pre-registered primary test (unchanged)

- Series: {report['n']}
- Spearman rho: {_fmt(report['observed_spearman'])}
- Permutation p (two-sided): {_fmt(report['observed_permutation_p_two_sided'], 4)}
- 95% bootstrap CI: {report['observed_bootstrap_ci_95'] or '—'}
- Test: {report['primary_test']}

## Supplementary directional bootstrap

- Bootstrap P*(rho* > 0) = {_fmt(d['p_rho_gt_0'], 4)} ({d['n_positive']}/{d['n_valid']} valid resamples)
- Bootstrap P*(rho* < 0) = {_fmt(d['p_rho_lt_0'], 4)}; P*(rho* = 0) = {_fmt(d['p_rho_eq_0'], 4)} ({d['n_zero']} resample(s) exactly zero)
- Bootstrap median rho: {_fmt(d['bootstrap_median_rho'])}
- Resamples: {d['n_valid']} valid + {d['n_degenerate']} degenerate dropped of {d['n_requested']} requested; seed {d['seed']}; unit: {d['unit']}
- Monte Carlo 95% CI for the proportion (Wilson): {d['p_rho_gt_0_mc_ci95'] or '—'}

"""
    aligned = report.get("directional_primary_aligned")
    if aligned:
        lines += (
            f"Primary-aligned run ({aligned['n_requested']:,} resamples, "
            f"the count behind the primary percentile CI, same seed): "
            f"P*(rho* > 0) = {_fmt(aligned['p_rho_gt_0'], 4)} "
            f"({aligned['n_positive']}/{aligned['n_valid']} valid). The "
            f"headlined run above is a refined {d['n_requested']:,}-resample "
            "estimate of the same proportion (same seed, so its first "
            "primary-count resamples coincide with the aligned run); "
            "refinement shrinks Monte Carlo error only.\n"
        )
    lines += (
        f"\n- BCa 95% CI for rho: {report.get('bca_ci95') or '—'} "
        "(bias-corrected and accelerated, primary-aligned resamples; "
        "beside the primary percentile CI, not a replacement)\n"
    )

    loo = report.get("leave_one_out") or []
    loo_summary = report.get("leave_one_out_summary") or {}
    if loo:
        lines += f"""
## Leave-one-series-out stability

Dropping any single series (diagnostic on the same data, not replication):

- rho without the dropped series: [{_fmt(loo_summary.get('rho_min'))}, {_fmt(loo_summary.get('rho_max'))}]
- Bootstrap P*(rho* > 0) without the dropped series: [{_fmt(loo_summary.get('p_rho_gt_0_min'), 4)}, {_fmt(loo_summary.get('p_rho_gt_0_max'), 4)}] ({loo_summary.get('loo_resamples')} resamples per drop, seed {loo_summary.get('seed')})
- Weakest single drop: patient {loo_summary.get('weakest_patient_by_p')} by proportion, patient {loo_summary.get('weakest_patient_by_rho')} by rho

| dropped patient | rho without | P*(rho* > 0) without | valid resamples |
|---|---:|---:|---:|
"""
        for entry in loo:
            lines += (
                f"| {entry['dropped_patient']} | {_fmt(entry['rho_without'])} | "
                f"{_fmt(entry['p_rho_gt_0_without'], 4)} | {entry['n_valid_without'] or '—'} |\n"
            )
        lines += """
The sign of the estimate is not carried by any one series if every
leave-one-out rho keeps its sign; that is stability to deletion, not
additional data.

"""

    lines += "## Minimum detectable effect (80% power)\n\n"
    mde_section = report.get("mde_80pct")
    if mde_section is None:
        lines += "No MDE input was supplied (--without-mde); none is reported.\n"
    else:
        mde = mde_section.get("mde") or {}
        if mde.get("mean_sample_spearman") is None:
            lines += "80% power was not reached over the simulated effect grid.\n"
        else:
            lines += (
                f"At n = {report['n']}, 80% power would require a mean "
                f"sample Spearman rho of approximately "
                f"{_fmt(mde['mean_sample_spearman'])} "
                f"(latent Gaussian correlation "
                f"{_fmt(mde.get('latent_gaussian_correlation'))}; estimated "
                f"power {_fmt(mde.get('power'))}, Monte Carlo 95% CI "
                f"{mde.get('power_ci_95') or '—'}; estimated critical "
                f"|rho| = {_fmt(mde_section.get('critical_absolute_spearman'))} "
                f"at two-sided alpha = {_fmt(mde_section.get('alpha_two_sided'), 2)}). "
                f"The observed rho ({_fmt(report['observed_spearman'])}) is "
                f"below that detectable effect, so the non-significant "
                f"two-sided primary result does not rule out a moderate "
                f"positive association — and, symmetrically, the bootstrap "
                f"proportion above does not establish one.\n"
            )
        lines += (
            f"\nSource: `{mde_section['source']}` "
            f"(SHA-256 `{mde_section['source_sha256']}`), a post hoc "
            "Gaussian-copula design-sensitivity analysis, not observed power.\n"
        )
        if not mde_section.get("input_report_sha256_matches_current_report"):
            lines += (
                "The MDE simulation recorded an earlier cohort-report "
                "SHA-256; the report has since been regenerated. The "
                "series count and observed rho were re-checked against "
                "the current report and match (see the JSON output).\n"
            )

    limitations = "\n".join(f"- {item}" for item in report["limitations"])
    lines += f"""
## How to read this (and how not to)

{limitations}

Input report SHA-256: `{report['input_sha256']}`
"""
    return lines


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--report",
        type=Path,
        default=Path("data/validation/cohort_recovered_batches_1_to_3.json"),
    )
    parser.add_argument(
        "--mde",
        type=Path,
        default=Path("data/validation/cohort_power_sensitivity.json"),
        help="existing 80% MDE design-sensitivity JSON",
    )
    parser.add_argument(
        "--without-mde",
        action="store_true",
        help="report the bootstrap proportion without the MDE section",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/validation/cohort_directional_evidence.md"),
    )
    parser.add_argument(
        "--json",
        type=Path,
        default=Path("data/validation/cohort_directional_evidence.json"),
    )
    parser.add_argument(
        "--resamples", type=int, default=100_000,
        help="refined directional resample count",
    )
    parser.add_argument(
        "--primary-resamples", type=int, default=PRIMARY_RESAMPLES,
        help="primary-aligned resample count (CI stream and BCa)",
    )
    parser.add_argument(
        "--loo-resamples", type=int, default=20_000,
        help="bootstrap resamples per leave-one-out drop",
    )
    args = parser.parse_args()

    report = analyze(
        args.report,
        mde_path=None if args.without_mde else args.mde,
        resamples=args.resamples,
        primary_resamples=args.primary_resamples,
        loo_resamples=args.loo_resamples,
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(render_markdown(report), encoding="utf-8")
    args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(render_markdown(report))
    print(f"wrote {args.out} and {args.json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

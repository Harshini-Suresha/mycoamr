"""Scott et al. 2026 per-variant replication: buffering vs tolerance (SMG).

    python examples/scott_buffering_replication.py \
        [--results data/scott2026/calling/results] \
        [--manifest data/scott2026_cohort.tsv] [--outdir data/validation]

Executes the frozen protocol in
``data/validation/scott_replication_protocol.md`` (SHA-256 recorded in
the output): per-isolate cohort metrics (hard unbuffered, expected
unbuffered via the probabilistic buffering sum, counting-scan LOH bp,
het density) from callsets produced by
``examples/call_scott_serial.py``, then the protocol endpoints —
primary Δexpected-unbuffered vs ΔSMG across serial cases with numeric
SMG at first/last isolate, three BH-adjusted secondaries, and the
isolate-120 ERG251 W145* truth case. Tolerance (SMG) is analysed
separately from the Ford MIC analysis throughout; nothing is pooled.

Isolates without callsets are reported missing, and endpoints use the
cases actually available.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

from mycoamr.cohort.metrics import GENOME_BP, analyse
from mycoamr.cohort.report import find_coverage, find_vcf
from mycoamr.cohort.stats import (
    benjamini_hochberg,
    bootstrap_ci,
    permutation_p,
    spearman,
)
from mycoamr.databases import fungamr
from mycoamr.zygosity.buffering import buffering_estimates

TRUTH_RUN = "SRR33436583"
PROTOCOL = Path("data/validation/scott_replication_protocol.md")


def _smg(row: dict) -> float | None:
    try:
        return float(row["mean_flc_smg"])
    except (TypeError, ValueError):
        return None


def _endpoint(deltas_x: list[float], deltas_y: list[float]) -> dict:
    rho = spearman(deltas_x, deltas_y)
    return {
        "n": len(deltas_x),
        "rho": None if math.isnan(rho) else rho,
        "ci": bootstrap_ci(deltas_x, deltas_y),
        "p": permutation_p(deltas_x, deltas_y),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=Path("data/scott2026_cohort.tsv"))
    parser.add_argument(
        "--results",
        type=Path,
        action="append",
        default=None,
        help="results dir(s); repeatable. Default: data/scott2026/calling/results. "
        "An explicit value replaces (not extends) the default.",
    )
    parser.add_argument("--records", type=Path, default=None)
    parser.add_argument("--outdir", type=Path, default=Path("data/validation"))
    parser.add_argument("--species", default="Candida albicans")
    args = parser.parse_args(argv)
    if not args.results:
        args.results = [Path("data/scott2026/calling/results")]

    rows = list(csv.DictReader(args.manifest.open(encoding="utf-8"), delimiter="\t"))
    by_case: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_case[row["case"]].append(row)

    records, _report = fungamr.load(args.records)
    from mycoamr.annotate import ResistanceIndex

    index = ResistanceIndex(records, args.species)

    analyses: dict[str, object] = {}
    missing: list[str] = []

    def get_analysis(run: str):
        if run in analyses:
            return analyses[run]
        vcf = find_vcf(args.results, run)
        if vcf is None:
            missing.append(run)
            analyses[run] = None
            return None
        coverage = find_coverage(args.results, run)
        result = analyse(run, vcf, index, coverage_path=coverage, species=args.species)
        analyses[run] = result
        return result

    series: list[dict] = []
    for case in sorted(by_case, key=int):
        group = by_case[case]
        if len(group) < 2:
            continue
        first, last = group[0], group[-1]
        smg_first, smg_last = _smg(first), _smg(last)
        if smg_first is None or smg_last is None:
            continue
        a_first = get_analysis(first["run_accession"])
        a_last = get_analysis(last["run_accession"])
        if a_first is None or a_last is None:
            series.append(
                {
                    "case": case,
                    "first": first["run_accession"],
                    "last": last["run_accession"],
                    "complete": False,
                }
            )
            continue

        def _delta_het_density(first_a, last_a) -> float | None:
            first_d, last_d = het_density(first_a), het_density(last_a)
            if first_d is None or last_d is None:
                return None
            return last_d - first_d

        def het_density(analysis) -> float | None:
            metrics = analysis.metrics
            covered_bp = (
                metrics.coverage_fraction * GENOME_BP
                if metrics.coverage_fraction
                else GENOME_BP
            )
            return metrics.heterozygous / covered_bp * 1e6 if covered_bp else None

        series.append(
            {
                "case": case,
                "first": first["run_accession"],
                "last": last["run_accession"],
                "complete": True,
                "delta_smg": smg_last - smg_first,
                "delta_expected_unbuffered": (
                    a_last.metrics.expected_unbuffered - a_first.metrics.expected_unbuffered
                    if a_first.metrics.expected_unbuffered is not None
                    and a_last.metrics.expected_unbuffered is not None
                    else None
                ),
                "delta_hard_unbuffered": a_last.metrics.unbuffered - a_first.metrics.unbuffered,
                "delta_loh_bp": (
                    a_last.metrics.loh_bp - a_first.metrics.loh_bp
                    if a_first.metrics.loh_usable
                    and a_last.metrics.loh_usable
                    and a_first.metrics.loh_bp is not None
                    and a_last.metrics.loh_bp is not None
                    else None
                ),
                "delta_het_density_per_mb": _delta_het_density(a_first, a_last),
            }
        )

    def endpoint(key: str) -> dict:
        pairs = [
            (row[key], row["delta_smg"])
            for row in series
            if row.get("complete") and row.get(key) is not None
        ]
        if len(pairs) < 3:
            return {"n": len(pairs), "rho": None, "ci": None, "p": None}
        return _endpoint([p[0] for p in pairs], [p[1] for p in pairs])

    primary = endpoint("delta_expected_unbuffered")
    secondaries = {
        "hard_unbuffered": endpoint("delta_hard_unbuffered"),
        "loh_bp": endpoint("delta_loh_bp"),
        "het_density": endpoint("delta_het_density_per_mb"),
    }
    adjusted = benjamini_hochberg([v["p"] for v in secondaries.values()])
    for (_name, values), adj in zip(secondaries.items(), adjusted, strict=True):
        values["bh_p"] = adj

    # Truth case: isolate 120 ERG251 W145*.
    truth_case: dict = {"run": TRUTH_RUN, "found": False}
    truth_analysis = get_analysis(TRUTH_RUN)
    if truth_analysis is not None:
        erg_hits = [
            c for c in truth_analysis.calls if c.canonical_gene == "ERG251"
        ]
        if erg_hits:
            estimates = buffering_estimates(
                erg_hits, truth_analysis.loh_hmm, partner_calls=truth_analysis.calls
            )
            truth_case = {
                "run": TRUTH_RUN,
                "found": True,
                "calls": [
                    {
                        "mutation": str(c.call.mutation),
                        "zygosity": c.call.zygosity.value,
                        "n_matched_records": len(c.call.matched),
                        "p_no_wild_type_copy": est.probability,
                    }
                    for c, est in zip(erg_hits, estimates, strict=True)
                ],
            }

    protocol_sha = (
        hashlib.sha256(PROTOCOL.read_bytes()).hexdigest() if PROTOCOL.exists() else None
    )
    report = {
        "protocol_sha256": protocol_sha,
        "primary_expected_unbuffered_vs_delta_smg": primary,
        "secondaries_bh_adjusted": secondaries,
        "series": series,
        "missing_isolates": sorted(set(missing)),
        "truth_case_isolate_120": truth_case,
        "note": (
            "Tolerance (SMG) replication per frozen protocol; not pooled "
            "with the Ford MIC analysis. Spatially correlated windows and "
            "shared ancestry are not modelled; rho is descriptive."
        ),
    }

    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "scott_buffering_replication.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    lines = [
        "# Scott et al. 2026 per-variant replication (buffering vs SMG)",
        "",
        f"- Protocol SHA-256: `{protocol_sha}`",
        (f"- Serial cases analysed: "
        f"{sum(1 for r in series if r.get('complete'))}/"
        f"{sum(1 for r in series if r.get('complete') or not r.get('complete'))} "
        f"usable; missing isolates: {len(set(missing))}"),
        "",
        "## Primary endpoint: Δexpected unbuffered vs ΔSMG",
        "",
        (f"- n = {primary['n']}, rho = {primary['rho']}, "
        f"95% CI = {primary['ci']}, permutation p = {primary['p']}"),
        "",
        "## Secondary endpoints (BH-adjusted)",
        "",
        "| endpoint | n | rho | 95% CI | p | BH p |",
        "|---|---:|---|---|---|---|",
    ]
    for name, values in secondaries.items():
        lines.append(
            f"| {name} | {values['n']} | {values['rho']} | {values['ci']} | "
            f"{values['p']} | {values.get('bh_p')} |"
        )
    lines += ["", "## Truth case: isolate 120 (ERG251 W145*)", ""]
    if truth_case.get("found"):
        for call in truth_case["calls"]:
            lines.append(
                f"- {call['mutation']}: zygosity={call['zygosity']}, "
                f"matched records={call['n_matched_records']}, "
                f"P(no WT)={call['p_no_wild_type_copy']}"
            )
    else:
        lines.append("- ERG251 call not found (isolate missing or annotation absent)")
    lines += ["", f"_{report['note']}_", ""]
    (args.outdir / "scott_buffering_replication.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(f"primary n={primary['n']} rho={primary['rho']} p={primary['p']}")
    print(f"missing isolates: {sorted(set(missing))}")
    print(f"wrote {args.outdir / 'scott_buffering_replication.json'} and .md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

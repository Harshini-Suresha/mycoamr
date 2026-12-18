"""Comparative benchmark on the derived state tools can represent.

    python examples/comparative_benchmark.py [--outdir data/validation]

No compared tool emits zygosity, phase or LOH, so there is no like-for-like
accuracy race to run. This script instead measures, on shared inputs, the
one derived binary state every representation can be reduced to — *is any
wild-type copy left?* — in four panels:

A. **Synthetic truth.** Known AA/Aa/aa sites and het-het cis/trans pairs,
   scored for presence-only, hard-threshold, posterior-MAP and
   ``P(no wild-type copy)`` classifiers (``mycoamr.benchmark.comparative``).
B. **FUNGAR expansion loci.** The 8-isolate FUNGAR/mycoamr comparison
   (``data/validation/fungar_expansion/comparison.json``): how many
   FUNGAR presence calls mycoamr resolves into het vs hom-alt states.
   A presence-only tool reports both identically by construction.
C. **DeepVariant concordance.** The completed four-isolate batch4 run
   (the SRR1544616 smoke isolate plus SRR1542425/SRR1544598/SRR1544621,
   PASS sites only) vs the bcftools primary, posterior-vs-GT agreement
   and ECE per isolate. Caller agreement, not accuracy.
D. **Truth-set ablation.** mycoamr vs the drug-matched presence ablation
   on the 18 labelled variant combinations, parsed from
   ``data/validation/truth_set_report.md``.

Writes ``comparative_benchmark.{json,md}`` under ``--outdir``; the markdown
is the source for the manuscript's comparative-advantage section.
"""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

from mycoamr.benchmark.calibration import posterior_concordance, simulate_counts
from mycoamr.benchmark.comparative import (
    CLASSIFIERS,
    score_pairs,
    score_single_sites,
    simulate_het_pair_counts,
)
from mycoamr.benchmark.concordance import Site, normalise_gt
from mycoamr.variants import read_vcf
from mycoamr.zygosity.phase import Phase

REPS = 1500
DEPTHS = (10, 30, 60, 100)
SCENARIOS = ("well_specified", "overdispersed")


def _fmt(value: object, digits: int = 3) -> str:
    return "n/a" if value is None else f"{float(value):.{digits}f}"  # type: ignore[arg-type]


def synthetic_panel() -> dict:
    panel: dict = {"single_sites": {}, "pairs": {}}
    for scenario in SCENARIOS:
        panel["single_sites"][scenario] = {}
        for depth in DEPTHS:
            rows = simulate_counts(scenario, depth, REPS, seed=20261216 + depth)
            panel["single_sites"][scenario][str(depth)] = score_single_sites(rows)

    pairs = simulate_het_pair_counts(60, 1000, seed=20261216)
    panel["pairs"]["depth60_cis_truth"] = score_pairs(pairs, [False] * len(pairs), Phase.CIS)
    panel["pairs"]["depth60_trans_truth"] = score_pairs(pairs, [True] * len(pairs), Phase.TRANS)
    mixed_truth = [i % 2 == 0 for i in range(len(pairs))]
    panel["pairs"]["depth60_unresolved_mixed_truth"] = score_pairs(
        pairs, mixed_truth, Phase.UNRESOLVED
    )
    return panel


def fungar_panel(path: Path) -> dict:
    payload = json.loads(path.read_text(encoding="utf-8"))
    per_isolate = {}
    totals: Counter = Counter()
    for run, sample in sorted(payload.get("samples", {}).items()):
        comparison = sample.get("comparison", {})
        fungar_loci = comparison.get("fungar", {})
        mycoamr_loci = comparison.get("mycoamr", {})
        shared = sorted(set(fungar_loci) & set(mycoamr_loci))
        zygosity = Counter(
            str(mycoamr_loci[locus].get("zygosity", "unknown")) for locus in shared
        )
        matched = [
            locus
            for locus in shared
            if int(mycoamr_loci[locus].get("matched", 0) or 0) > 0
        ]
        matched_zygosity = Counter(
            str(mycoamr_loci[locus].get("zygosity", "unknown")) for locus in matched
        )
        per_isolate[run] = {
            "fungar_loci": len(fungar_loci),
            "shared": len(shared),
            "shared_zygosity": dict(sorted(zygosity.items())),
            "resistance_matched_shared": len(matched),
            "resistance_matched_zygosity": dict(sorted(matched_zygosity.items())),
        }
        totals["fungar_loci"] += len(fungar_loci)
        totals["shared"] += len(shared)
        totals["resistance_matched_shared"] += len(matched)
        for locus in matched:
            totals[f"matched_{mycoamr_loci[locus].get('zygosity', 'unknown')}"] += 1
    return {"per_isolate": per_isolate, "totals": dict(sorted(totals.items()))}


def _load_pass_sites(path: Path) -> dict[Site, tuple[str, int, int]]:
    variants, _report = read_vcf(path)
    out: dict[Site, tuple[str, int, int]] = {}
    for variant in variants:
        if not variant.passed_filters:
            continue
        if variant.ref_depth is None or variant.alt_depth is None:
            continue
        if len(variant.ref) != 1 or len(variant.alt) != 1:
            continue
        gt = normalise_gt(variant.genotype)
        if gt in ("0/0", "0/1", "1/1"):
            out[Site(variant.chrom, variant.pos, variant.ref, variant.alt)] = (
                gt,
                variant.ref_depth,
                variant.alt_depth,
            )
    return out


def deepvariant_panel(primary: Path, deepvariant: Path, isolate: str = "SRR1544616") -> dict:
    primary_sites = _load_pass_sites(primary)
    dv_sites = _load_pass_sites(deepvariant)
    concordance = posterior_concordance(dv_sites, primary_sites)
    keep = (
        "n_shared",
        "n_scored",
        "gt_agreement",
        "map_agreement",
        "map_vs_other_gt",
        "threshold_vs_other_gt",
        "mean_prob_on_other_gt",
        "ece_vs_other_gt",
    )
    return {
        "isolate": isolate,
        "primary_pass_sites": len(primary_sites),
        "deepvariant_pass_sites": len(dv_sites),
        "deepvariant_posterior_vs_bcftools_gt": {
            key: concordance.get(key) for key in keep
        },
    }


def truth_ablation_panel(path: Path) -> dict:
    text = path.read_text(encoding="utf-8")
    rows = {}
    for line in text.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if not cells or cells[0] not in ("mycoamr", "drug-matched record, conflicts ignored"):
            continue
        name = "mycoamr" if cells[0] == "mycoamr" else "presence_ablation"
        rows[name] = {
            "tp": int(cells[1]),
            "fp": int(cells[2]),
            "fn": int(cells[3]),
            "tn": int(cells[4]),
            "precision": float(cells[5]),
            "recall": float(cells[6]),
            "f1": float(cells[7]),
        }
    if set(rows) != {"mycoamr", "presence_ablation"}:
        raise ValueError(f"ablation table not found in {path}: {sorted(rows)}")
    return rows


def render_markdown(report: dict) -> str:
    lines = [
        "# Comparative benchmark (derived states)",
        "",
        (
            "Generated by `examples/comparative_benchmark.py`. Comparators "
            "that cannot emit zygosity/phase/LOH are scored on the derived "
            "state they can represent: is any wild-type copy left?"
        ),
        "",
        "## A. Synthetic truth — single sites (variant-carrying Aa/aa only)",
        "",
        "| scenario | depth | classifier | accuracy | sens. (aa) | spec. (Aa) |",
        "|---|---:|---|---:|---:|---:|",
    ]
    for scenario, by_depth in report["synthetic"]["single_sites"].items():
        for depth, scored in by_depth.items():
            for name in CLASSIFIERS:
                m = scored[name]
                lines.append(
                    f"| {scenario} | {depth} | {name} | {_fmt(m['accuracy'])} | "
                    f"{_fmt(m['sensitivity_unbuffered'])} | {_fmt(m['specificity_buffered'])} |"
                )
    pairs = report["synthetic"]["pairs"]
    lines += [
        "",
        "## A2. Synthetic truth — het-het pairs in one gene (depth 60)",
        "",
        "| truth / phase known | classifier | accuracy |",
        "|---|---|---:|",
    ]
    for key, scored in pairs.items():
        for name in CLASSIFIERS:
            lines.append(f"| {key} | {name} | {_fmt(scored[name]['accuracy'])} |")

    fungar = report["fungar_expansion"]
    totals = fungar["totals"]
    lines += [
        "",
        "## B. FUNGAR expansion loci resolved by zygosity state",
        "",
        (
            f"FUNGAR loci across 8 isolates: {totals['fungar_loci']}; shared with "
            f"mycoamr panel calls: {totals['shared']}; of the shared loci, "
            f"{totals['resistance_matched_shared']} carry a resistance-direction "
            f"match — {totals.get('matched_het', 0)} heterozygous vs "
            f"{totals.get('matched_hom_alt', 0)} homozygous-alt (plus "
            f"{totals.get('matched_unknown', 0)} unknown). A presence-only "
            "tool reports all of these identically; the heterozygous subset "
            "retains a wild-type copy unless a same-gene partner is in trans."
        ),
        "",
        "| isolate | FUNGAR loci | shared | resistance-matched shared | het | hom-alt |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for run, row in fungar["per_isolate"].items():
        mz = row["resistance_matched_zygosity"]
        lines.append(
            f"| {run} | {row['fungar_loci']} | {row['shared']} | "
            f"{row['resistance_matched_shared']} | {mz.get('het', 0)} | {mz.get('hom_alt', 0)} |"
        )

    dv = report["deepvariant_smoke_srr1544616"]
    conc = dv["deepvariant_posterior_vs_bcftools_gt"]
    lines += [
        "",
        "## C. DeepVariant concordance, four batch4 isolates (PASS sites)",
        "",
        (
            f"Smoke isolate SRR1544616 alone: shared PASS sites "
            f"{conc['n_scored']}. GT exact agreement "
            f"{_fmt(conc['gt_agreement'])}; DeepVariant posterior MAP vs "
            f"bcftools GT {_fmt(conc['map_vs_other_gt'])}; ECE vs bcftools GT "
            f"{_fmt(conc['ece_vs_other_gt'])}. Caller agreement on shared "
            "sites, not accuracy against truth."
        ),
        "",
        (
            "The completed four-isolate batch (`mycoamr-deepvariant-batch4-"
            "orthogonal-calling`, COMPLETE; its SRR1544616 VCF is "
            "byte-identical to the smoke run) scored the same way against "
            "the bcftools primary (`data/batch4/vcf/`):"
        ),
        "",
        "| isolate | shared PASS sites | GT agreement | posterior MAP vs bcftools GT | ECE |",
        "|---|---:|---:|---:|---:|",
    ]
    for run, panel in report["deepvariant_batch4"].items():
        c = panel["deepvariant_posterior_vs_bcftools_gt"]
        lines.append(
            f"| {run} | {c['n_scored']} | {_fmt(c['gt_agreement'])} | "
            f"{_fmt(c['map_vs_other_gt'])} | {_fmt(c['ece_vs_other_gt'])} |"
        )
    lines += [
        "",
        "## D. Truth-set ablation (18 labelled combinations)",
        "",
        "| method | TP | FP | FN | TN | precision | recall | F1 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for name, m in report["truth_ablation"].items():
        lines.append(
            f"| {name} | {m['tp']} | {m['fp']} | {m['fn']} | {m['tn']} | "
            f"{m['precision']:.3f} | {m['recall']:.3f} | {m['f1']:.3f} |"
        )
    lines.append(
        "\nThe methods differ on a handful of labels (see manuscript "
        "Discussion); panel D is reported so the reader can see the "
        "denominators, not as a validated margin.\n"
    )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path("data/validation"))
    parser.add_argument(
        "--fungar-expansion",
        type=Path,
        default=Path("data/validation/fungar_expansion/comparison.json"),
    )
    parser.add_argument(
        "--primary-vcf",
        type=Path,
        default=Path("data/batch4/vcf/SRR1544616.csq.vcf.gz"),
    )
    parser.add_argument(
        "--deepvariant-vcf",
        type=Path,
        default=Path("data/validation/deepvariant_smoke/SRR1544616.deepvariant.vcf.gz"),
    )
    parser.add_argument(
        "--truth-report",
        type=Path,
        default=Path("data/validation/truth_set_report.md"),
    )
    args = parser.parse_args(argv)

    batch4_runs = ("SRR1542425", "SRR1544598", "SRR1544616", "SRR1544621")
    report = {
        "reps_per_depth": REPS,
        "synthetic": synthetic_panel(),
        "fungar_expansion": fungar_panel(args.fungar_expansion),
        "deepvariant_smoke_srr1544616": deepvariant_panel(
            args.primary_vcf, args.deepvariant_vcf
        ),
        "deepvariant_batch4": {
            run: deepvariant_panel(
                Path(f"data/batch4/vcf/{run}.csq.vcf.gz"),
                Path(f"data/validation/orthogonal/{run}/deepvariant.vcf.gz"),
                isolate=run,
            )
            for run in batch4_runs
        },
        "truth_ablation": truth_ablation_panel(args.truth_report),
    }
    args.outdir.mkdir(parents=True, exist_ok=True)
    (args.outdir / "comparative_benchmark.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    (args.outdir / "comparative_benchmark.md").write_text(
        render_markdown(report), encoding="utf-8"
    )
    print(f"wrote {args.outdir / 'comparative_benchmark.json'} and .md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

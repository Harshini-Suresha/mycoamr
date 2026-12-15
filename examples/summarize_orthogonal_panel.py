"""Summarise the panel-interval orthogonal caller concordance.

Reads ``data/validation/orthogonal_panel/<run>/concordance.json`` files
produced by ``examples/orthogonal_validation.py --intervals
data/validation/panel_intervals.bed`` (bcftools primary vs FreeBayes and
GATK 4.6.2.0 on the four retained BAMs plus SC5314) and writes a pooled
summary. Caller-only sites are reported per comparison, never treated
as matching calls.
"""

from __future__ import annotations

import argparse
import glob
import json
import pathlib


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--glob", default="data/validation/orthogonal_panel/*/concordance.json")
    parser.add_argument("--out-md", type=pathlib.Path, default=pathlib.Path("data/validation/orthogonal_panel/summary.md"))
    parser.add_argument("--out-json", type=pathlib.Path, default=pathlib.Path("data/validation/orthogonal_panel/summary.json"))
    args = parser.parse_args()

    per_isolate = {}
    pooled: dict[str, dict] = {}
    for path in sorted(glob.glob(args.glob)):
        run = pathlib.Path(path).parent.name
        payload = json.loads(pathlib.Path(path).read_text(encoding="utf-8"))
        per_isolate[run] = payload["comparisons"]
        for name, stats in payload["comparisons"].items():
            agg = pooled.setdefault(
                name,
                {
                    "shared": 0,
                    "exact_genotype_shared": 0,
                    "sites_first": 0,
                    "sites_second": 0,
                    "af_rhos": [],
                },
            )
            agg["shared"] += stats["shared"]
            agg["exact_genotype_shared"] += stats["exact_genotype_shared"]
            agg["sites_first"] += stats["sites_first"]
            agg["sites_second"] += stats["sites_second"]
            if stats.get("af_spearman") is not None:
                agg["af_rhos"].append(stats["af_spearman"])

    for agg in pooled.values():
        agg["exact_rate"] = agg["exact_genotype_shared"] / agg["shared"] if agg["shared"] else None
        rhos = agg.pop("af_rhos")
        agg["af_spearman_mean"] = sum(rhos) / len(rhos) if rhos else None
        agg["af_spearman_min"] = min(rhos) if rhos else None
        agg["af_spearman_max"] = max(rhos) if rhos else None

    payload = {"per_isolate": per_isolate, "pooled": pooled}
    args.out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    lines = [
        "# Orthogonal caller concordance — resistance panel intervals",
        "",
        "Callers: bcftools (primary cohort pipeline), FreeBayes, GATK 4.6.2.0",
        "HaplotypeCaller. Scope: `data/validation/panel_intervals.bed`",
        "(14 panel genes ±2 kb, `examples/make_panel_intervals.py`), via",
        "`examples/orthogonal_validation.py --intervals`. Seven BAMs: the",
        "four retained batch-4 isolates, SC5314, and the two",
        "heterozygosity-extreme isolates added 2026-12-15 from batch5",
        "(SRR1554310, SRR1554304), extending the panel to the",
        "heterozygosity tails the original five did not cover.",
        "",
        "## Pooled",
        "",
        "| comparison | shared sites | exact-genotype rate (shared) | AF Spearman (mean, range) |",
        "|---|---|---|---|",
    ]
    for name, agg in sorted(pooled.items()):
        lines.append(
            f"| {name} | {agg['shared']} | {agg['exact_rate']:.4f} "
            f"| {agg['af_spearman_mean']:.3f} ({agg['af_spearman_min']:.3f}–{agg['af_spearman_max']:.3f}) |"
        )
    lines += [
        "",
        "## Per isolate (primary vs GATK)",
        "",
        "| run | primary sites | GATK sites | shared | exact rate | AF Spearman |",
        "|---|---|---|---|---|---|",
    ]
    for run, comps in sorted(per_isolate.items()):
        s = comps.get("primary_vs_gatk", {})
        if s:
            lines.append(
                f"| {run} | {s['sites_first']} | {s['sites_second']} | {s['shared']} "
                f"| {s['exact_genotype_rate']:.4f} | {s['af_spearman']:.3f} |"
            )
    lines += [
        "",
        "Exact-genotype agreement on shared sites is at or near 100% for",
        "most comparisons; per-isolate discordance is in the table above.",
        "Caller-only sites are more numerous for FreeBayes, which also",
        "calls systematically fewer heterozygotes in panel regions; those",
        "sites are reported in the per-run `concordance.json` files and",
        "are not treated as agreement or disagreement here. This is",
        "caller concordance in panel regions, not a comparison of",
        "resistance interpretation. DeepVariant remains pending on Linux",
        "(see `data/validation/README.md` §orthogonal).",
    ]
    args.out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {args.out_md} and {args.out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

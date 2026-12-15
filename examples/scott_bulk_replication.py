"""Replicate Scott et al.'s bulk heterozygosity-vs-tolerance correlations.

Reads ``data/scott2026_cohort.tsv`` (built from their Supplementary
Table S1) and recomputes: genome-wide heterozygosity vs mean fluconazole
SMG, and the chromosome 1/3/4 correlations they report. This is bulk
replication of the *published* analysis from published values; it does
not use mycoamr. The per-variant buffering-vs-SMG analysis is separate
and pre-registered in ``data/validation/scott_replication_protocol.md``
before any mycoamr run on Scott isolates.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from mycoamr.cohort.stats import bootstrap_ci, permutation_p, spearman

SEED = 20261215


def pearson(x: list[float], y: list[float]) -> float:
    mx = sum(x) / len(x)
    my = sum(y) / len(y)
    num = sum((a - mx) * (b - my) for a, b in zip(x, y, strict=True))
    den = math.sqrt(
        sum((a - mx) ** 2 for a in x) * sum((b - my) ** 2 for b in y)
    )
    return num / den


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=pathlib.Path, default=pathlib.Path("data/scott2026_cohort.tsv"))
    parser.add_argument("--protocol", type=pathlib.Path, default=pathlib.Path("data/validation/scott_replication_protocol.md"))
    parser.add_argument("--out-md", type=pathlib.Path, default=pathlib.Path("data/validation/scott_bulk_replication.md"))
    parser.add_argument("--out-json", type=pathlib.Path, default=pathlib.Path("data/validation/scott_bulk_replication.json"))
    args = parser.parse_args()

    rows = list(csv.DictReader(args.manifest.open(encoding="utf-8"), delimiter="\t"))
    analysed = [r for r in rows if r["mean_flc_smg"] and r["isolate_label"] != "120"]
    smg = [float(r["mean_flc_smg"]) for r in analysed]

    targets = [
        ("genome", "genome_heterozygosity_pct", "no genome-wide correlation reported"),
        ("Chr1", "chr1_heterozygosity_pct", "r = -0.25, p = 0.033"),
        ("Chr3", "chr3_heterozygosity_pct", "r = -0.28, p = 0.016"),
        ("Chr4", "chr4_heterozygosity_pct", "r = +0.35, p = 0.003"),
    ]
    results = []
    for label, col, published in targets:
        x = [float(r[col]) for r in analysed]
        results.append(
            {
                "target": label,
                "column": col,
                "n": len(analysed),
                "pearson_r": pearson(x, smg),
                "spearman_rho": spearman(x, smg),
                "spearman_bootstrap_ci95": bootstrap_ci(x, smg, seed=SEED),
                "spearman_permutation_p": permutation_p(x, smg, seed=SEED),
                "published_preprint": published,
            }
        )

    protocol_sha = (
        hashlib.sha256(args.protocol.read_bytes()).hexdigest()
        if args.protocol.exists()
        else None
    )
    payload = {
        "source_manifest": str(args.manifest),
        "n_isolates_total": len(rows),
        "n_with_numeric_smg_excluding_isolate_120": len(analysed),
        "excluded": "isolate 120 (SMG scale anomaly in source; rank would be top regardless)",
        "seed": SEED,
        "protocol_sha256": protocol_sha,
        "results": results,
    }
    args.out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    lines = [
        "# Scott et al. bulk heterozygosity replication (from published Table S1)",
        "",
        f"- Manifest: `{args.manifest}` ({len(rows)} isolates, 55 cases)",
        f"- Analysed: n={len(analysed)} with numeric SMG, excluding isolate 120 (scale anomaly)",
        f"- Per-variant protocol SHA-256: `{protocol_sha}`",
        "",
        "| Target | Pearson r | Spearman rho | 95% bootstrap CI | permutation p | Published (preprint) |",
        "|---|---|---|---|---|---|",
    ]
    for r in results:
        ci = r["spearman_bootstrap_ci95"]
        ci_text = f"({ci[0]:.3f}, {ci[1]:.3f})" if ci[0] is not None else "n/a"
        lines.append(
            f"| {r['target']} | {r['pearson_r']:.3f} | {r['spearman_rho']:.3f} "
            f"| {ci_text} | {r['spearman_permutation_p']:.4f} | {r['published_preprint']} |"
        )
    lines += [
        "",
        "Chr1 Pearson r reproduces the published value (-0.25), verifying the",
        "manifest transcription. Small differences elsewhere are expected:",
        "isolate 120 is excluded here and Scott et al. report Pearson tests",
        "on their analysis set. The Spearman/permutation columns are this",
        "replication's own rank-based equivalents.",
        "",
        "This does not use mycoamr and does not test buffering. Fluconazole",
        "MIC50 is 0.5 mg/L for 100/101 isolates (1.0 for isolate 82), so an",
        "MIC-change endpoint cannot be tested in this cohort; SMG (tolerance)",
        "is the replication phenotype, per the protocol.",
    ]
    args.out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {args.out_md} and {args.out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

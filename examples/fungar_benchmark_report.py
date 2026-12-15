"""Aggregate the saved FUNGAR comparison outputs under the v1 protocol.

Reads ``data/validation/fungar_expansion/comparison.json`` (eight
isolates) and the labelled-truth rows in
``data/validation/fungar/comparison.json``, and writes the benchmark
report defined by ``data/validation/fungar_benchmark_protocol.md``.
Concordance counts are descriptive; accuracy is reported only for the
labelled subset, with its size stated.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import pathlib


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expansion", type=pathlib.Path, default=pathlib.Path("data/validation/fungar_expansion/comparison.json"))
    parser.add_argument("--original", type=pathlib.Path, default=pathlib.Path("data/validation/fungar/comparison.json"))
    parser.add_argument("--protocol", type=pathlib.Path, default=pathlib.Path("data/validation/fungar_benchmark_protocol.md"))
    parser.add_argument("--out-md", type=pathlib.Path, default=pathlib.Path("data/validation/fungar_benchmark.md"))
    parser.add_argument("--out-json", type=pathlib.Path, default=pathlib.Path("data/validation/fungar_benchmark.json"))
    args = parser.parse_args()

    expansion = json.loads(args.expansion.read_text(encoding="utf-8"))
    original = json.loads(args.original.read_text(encoding="utf-8"))
    protocol_sha = hashlib.sha256(args.protocol.read_bytes()).hexdigest()

    per_sample = {}
    pooled = {"fungar_loci": 0, "shared": 0, "fungar_only": 0, "mycoamr_only_in_fungar_genes": 0}
    discordant = []
    for run, sample in sorted(expansion["samples"].items()):
        comp = sample["comparison"]
        counts = comp["counts"]
        per_sample[run] = {
            "patient": sample.get("patient"),
            "isolate": sample.get("isolate"),
            "mic": sample.get("mic"),
            "fungar_loci": counts["fungar_loci"],
            "shared": counts["shared"],
            "fungar_only": counts["fungar_only"],
            # In-FUNGAR-genes count is the length of that list, not the
            # total mycoamr-only substitution count in `counts`.
            "mycoamr_only_in_fungar_genes": len(comp["mycoamr_only_in_fungar_genes"]),
            "mycoamr_only_total": counts["mycoamr_only"],
            "mycoamr_substitutions_total": counts["mycoamr_substitutions"],
        }
        pooled["fungar_loci"] += counts["fungar_loci"]
        pooled["shared"] += counts["shared"]
        pooled["fungar_only"] += counts["fungar_only"]
        pooled["mycoamr_only_in_fungar_genes"] += len(comp["mycoamr_only_in_fungar_genes"])
        for locus in comp["fungar_only"]:
            info = comp["fungar"].get(locus, {})
            discordant.append(
                {
                    "run": run,
                    "locus": locus,
                    "direction": "fungar_only",
                    "support_reads": info.get("support_reads"),
                    "support_pairs": info.get("support_pairs"),
                }
            )
        for locus in comp["mycoamr_only_in_fungar_genes"]:
            info = comp["mycoamr"].get(locus, {})
            discordant.append(
                {
                    "run": run,
                    "locus": locus,
                    "direction": "mycoamr_only_in_fungar_genes",
                    "zygosity": info.get("zygosity"),
                    "allele_fraction": info.get("allele_fraction"),
                    "caveats": info.get("caveats"),
                }
            )

    # Labelled subset: recompute TP/FP/FN/TN per tool from the saved rows.
    labelled = {"FUNGAR": {"tp": 0, "fp": 0, "fn": 0, "tn": 0}, "mycoamr": {"tp": 0, "fp": 0, "fn": 0, "tn": 0}}
    truth_rows = original.get("truth", {}).get("rows", [])
    for row in truth_rows:
        for tool, key in (("FUNGAR", "fungar"), ("mycoamr", "mycoamr")):
            expected = bool(row["expected"])
            actual = bool(row[key])
            if expected and actual:
                labelled[tool]["tp"] += 1
            elif expected and not actual:
                labelled[tool]["fn"] += 1
            elif not expected and actual:
                labelled[tool]["fp"] += 1
            else:
                labelled[tool]["tn"] += 1

    payload = {
        "protocol": str(args.protocol),
        "protocol_sha256": protocol_sha,
        "expansion_source": str(args.expansion),
        "fungar_settings": expansion.get("settings"),
        "n_isolates": len(per_sample),
        "pooled": pooled,
        "per_sample": per_sample,
        "labelled_subset": {"n_rows": len(truth_rows), "counts": labelled},
        "discordant_loci": discordant,
    }
    args.out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    lines = [
        "# FUNGAR benchmark report (protocol v1)",
        "",
        f"- Protocol: `{args.protocol}` (SHA-256 `{protocol_sha}`)",
        f"- Isolates: {len(per_sample)} (patients 9, 42, 1, 14)",
        f"- Settings: {expansion.get('settings')}",
        "",
        "## Concordance (descriptive; neither output is truth)",
        "",
        "| run | patient | isolate | MIC | FUNGAR loci | shared | FUNGAR-only | mycoamr-only (FUNGAR genes) |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for run, s in per_sample.items():
        lines.append(
            f"| {run} | {s['patient']} | {s['isolate']} | {s['mic']} "
            f"| {s['fungar_loci']} | {s['shared']} | {s['fungar_only']} "
            f"| {s['mycoamr_only_in_fungar_genes']} |"
        )
    lines += [
        (
            f"| **pooled** | | | | **{pooled['fungar_loci']}** | **{pooled['shared']}** "
            f"| **{pooled['fungar_only']}** | **{pooled['mycoamr_only_in_fungar_genes']}** |"
        ),
        "",
        "## Labelled subset (the only accuracy numbers here)",
        "",
        (
            f"n = {len(truth_rows)} locus-isolate combinations "
            "(ERG11 K143R/F126L in SRR1542425/SRR1544621, labels from `data/truth_set.tsv`)."
        ),
        "",
        "| tool | TP | FP | FN | TN |",
        "|---|---|---|---|---|",
    ]
    for tool, c in labelled.items():
        lines.append(f"| {tool} | {c['tp']} | {c['fp']} | {c['fn']} | {c['tn']} |")
    lines += [
        "",
        "With four labels, precision/recall CIs span most of [0, 1]; no",
        "general accuracy claim is made for either tool from this subset.",
        "",
        "## Discordant loci",
        "",
    ]
    if discordant:
        lines += ["| run | locus | direction | support / zygosity |", "|---|---|---|---|"]
        for d in discordant:
            if d["direction"] == "fungar_only":
                detail = f"{d.get('support_reads')} reads / {d.get('support_pairs')} pairs"
            else:
                detail = f"{d.get('zygosity')}, AF={d.get('allele_fraction')}"
            lines.append(f"| {d['run']} | {d['locus']} | {d['direction']} | {detail} |")
    else:
        lines.append("None: every FUNGAR locus was shared, and no mycoamr call in a FUNGAR-reported gene was unshared.")
    lines += [
        "",
        "Note: MRR1 S171P (FUNGAR-only) and MRR1 L171P (mycoamr-only) occur",
        "in the same isolates at the same codon with different reference",
        "amino acids — a database/reference discrepancy at one locus, not",
        "two variants (see `data/validation/README.md` §fungar).",
        "",
        "Zygosity, phase and LOH are not scored: FUNGAR does not produce",
        "them (protocol §Explicitly not claimed).",
    ]
    args.out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {args.out_md} and {args.out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

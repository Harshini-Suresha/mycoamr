"""Extend the FUNGAR comparison to eight isolates across four patients.

    python examples/compare_fungar_expansion.py

The original four-isolate comparison is in
``data/validation/fungar/comparison.md``. This script adds the two additional
serial pairs pre-specified in
``data/validation/fungar_expansion/README.md`` and writes a descriptive
concordance report. The added pairs' ERG11 loci (R467K/V437I) carry
variant truth labels scored in the truth-set evaluation, but this
comparison itself estimates no accuracy.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

from mycoamr.annotate import ResistanceIndex
from mycoamr.databases import fungamr

SPECIES = "Candida albicans"
ROOT = Path(__file__).resolve().parent


def _load_compare_module():
    spec = importlib.util.spec_from_file_location(
        "compare_fungar", ROOT / "compare_fungar.py"
    )
    if spec is None or spec.loader is None:
        raise RuntimeError("could not load compare_fungar.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


CF = _load_compare_module()

ISOLATES = {
    "SRR1542425": {
        "patient": 9,
        "isolate": "1002",
        "mic": 0.125,
        "phenotype": "susceptible",
        "vcf": "data/batch4/vcf/SRR1542425.csq.vcf.gz",
        "fungar": "data/validation/fungar/summaries/SRR1542425_summary.csv",
        "cohort": "original",
    },
    "SRR1544621": {
        "patient": 9,
        "isolate": "3795",
        "mic": 128.0,
        "phenotype": "resistant",
        "vcf": "data/batch4/vcf/SRR1544621.csq.vcf.gz",
        "fungar": "data/validation/fungar/summaries/SRR1544621_summary.csv",
        "cohort": "original",
    },
    "SRR1544598": {
        "patient": 42,
        "isolate": "3731",
        "mic": 256.0,
        "phenotype": "resistant",
        "vcf": "data/batch4/vcf/SRR1544598.csq.vcf.gz",
        "fungar": "data/validation/fungar/summaries/SRR1544598_summary.csv",
        "cohort": "original",
    },
    "SRR1544616": {
        "patient": 42,
        "isolate": "3733",
        "mic": 256.0,
        "phenotype": "resistant",
        "vcf": "data/batch4/vcf/SRR1544616.csq.vcf.gz",
        "fungar": "data/validation/fungar/summaries/SRR1544616_summary.csv",
        "cohort": "original",
    },
    "SRR1548194": {
        "patient": 1,
        "isolate": "1",
        "mic": 0.25,
        "phenotype": "susceptible",
        "vcf": "data/validation/kaggle_batch1/vcf/SRR1548194.csq.vcf.gz",
        "fungar": "data/validation/fungar_expansion/SRR1548194/SRR1548194_summary.csv",
        "cohort": "expansion",
    },
    "SRR1554083": {
        "patient": 1,
        "isolate": "16",
        "mic": 96.0,
        "phenotype": "resistant",
        "vcf": "data/validation/kaggle_batch2/vcf/SRR1554083.csq.vcf.gz",
        "fungar": "data/validation/fungar_expansion/SRR1554083/SRR1554083_summary.csv",
        "cohort": "expansion",
    },
    "SRR1554184": {
        "patient": 14,
        "isolate": "580",
        "mic": 1.5,
        "phenotype": "susceptible",
        "vcf": "data/validation/kaggle_batch2/vcf/SRR1554184.csq.vcf.gz",
        "fungar": "data/validation/fungar_expansion/SRR1554184/SRR1554184_summary.csv",
        "cohort": "expansion",
    },
    "SRR1554289": {
        "patient": 14,
        "isolate": "2501",
        "mic": 96.0,
        "phenotype": "resistant",
        "vcf": "data/validation/kaggle_batch2/vcf/SRR1554289.csq.vcf.gz",
        "fungar": "data/validation/fungar_expansion/SRR1554289/SRR1554289_summary.csv",
        "cohort": "expansion",
    },
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/validation/fungar_expansion/comparison.md"),
    )
    parser.add_argument(
        "--json",
        type=Path,
        default=Path("data/validation/fungar_expansion/comparison.json"),
    )
    args = parser.parse_args()

    records, _ = fungamr.load()
    index = ResistanceIndex(records, SPECIES)
    samples = {}
    for run, meta in ISOLATES.items():
        fungar = CF.load_fungar(Path(meta["fungar"]))
        mycoamr = CF.load_mycoamr(Path(meta["vcf"]), index)
        samples[run] = {
            **meta,
            "comparison": CF.compare_sample(fungar, mycoamr),
        }

    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "species": SPECIES,
        "settings": {
            "fungar_version": "2.0.3",
            "min_support": 3,
            "genetic_code": 12,
            "effective_min_orf": 20,
            "effective_min_query_cover": 10,
            "min_pident": 95,
            "require_both_mates": True,
            "threads": 6,
        },
        "samples": samples,
        "note": (
            "Descriptive locus concordance, not accuracy. ERG11 R467K/V437I labels "
            "exist in the truth set (2026-12-15 expansion); other loci unlabelled. "
            "truth labels exist for the four expansion isolates."
        ),
    }
    args.json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# FUNGAR expansion: eight isolates, four patients",
        "",
        (
            "This extends the four-isolate comparison with two pre-specified "
            "serial pairs: patient 1 (1 vs 16; MIC 0.25 vs 96) and patient 14 "
            "(580 vs 2501; MIC 1.5 vs 96). The original pairs are patient 9 "
            "(1002 vs 3795) and patient 42 (3731 vs 3733)."
        ),
        "",
        (
            "FUNGAR v2.0.3 settings: `-code 12`, `--min-support 3`, effective "
            "`-orf 20`, query cover 10%, identity 95%, both mates required. "
            "The added FASTQs were downloaded from SRA, processed one isolate "
            "at a time, and deleted after the summary was written."
        ),
        "",
        "## Isolates",
        "",
        "| Run | Patient | Isolate | MIC | Phenotype | Cohort |",
        "|---|---:|---:|---:|---|---|",
    ]
    for run, sample in samples.items():
        lines.append(
            f"| {run} | {sample['patient']} | {sample['isolate']} | "
            f"{sample['mic']} | {sample['phenotype']} | {sample['cohort']} |"
        )

    lines += [
        "",
        "## Locus concordance",
        "",
        "| Run | FUNGAR loci | mycoamr substitutions | shared | FUNGAR-only | mycoamr-only in FUNGAR genes |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for run, sample in samples.items():
        c = sample["comparison"]["counts"]
        lines.append(
            f"| {run} | {c['fungar_loci']} | {c['mycoamr_substitutions']} | "
            f"{c['shared']} | {c['fungar_only']} | "
            f"{len(sample['comparison']['mycoamr_only_in_fungar_genes'])} |"
        )

    lines += [
        "",
        "## Resistance-gene calls",
        "",
        ("Shared loci are listed below. `matched` means mycoamr has at least one "
        "FungAMR record at that amino-acid substitution; it is not a resistance "
        "assertion for this isolate."),
        "",
        "| Run | Locus | FUNGAR reads/pairs | mycoamr zygosity | AF | matched |",
        "|---|---|---:|---|---:|---:|",
    ]
    for run, sample in samples.items():
        comparison = sample["comparison"]
        for locus in comparison["shared"]:
            f = comparison["fungar"][locus]
            m = comparison["mycoamr"][locus]
            af = "n/a" if m["allele_fraction"] is None else f"{m['allele_fraction']:.2f}"
            lines.append(
                f"| {run} | {locus} | {f['support_reads']}/{f['support_pairs']} | "
                f"{m['zygosity']} | {af} | {m['matched']} |"
            )

    lines += [
        "",
        "## Discordant loci",
        "",
        ("A locus in one output and not the other is a database/scope difference "
        "unless it is a labelled locus. Only the added pairs' ERG11 loci are "
            "labelled (2026-12-15 expansion); "
        "labels, so these rows are listed for review, not scored."),
    ]
    for run, sample in samples.items():
        comparison = sample["comparison"]
        if not comparison["fungar_only"] and not comparison[
            "mycoamr_only_in_fungar_genes"
        ]:
            continue
        lines += ["", f"### {run}", ""]
        if comparison["fungar_only"]:
            lines += [
                "| FUNGAR-only locus | reads | drugs |",
                "|---|---:|---|",
            ]
            for locus in comparison["fungar_only"]:
                f = comparison["fungar"][locus]
                lines.append(
                    f"| {locus} | {f['support_reads']} | {', '.join(f['drugs'])} |"
                )
        if comparison["mycoamr_only_in_fungar_genes"]:
            lines += [
                "",
                "| mycoamr-only locus in a FUNGAR gene | zygosity | AF | matched |",
                "|---|---|---:|---:|",
            ]
            for locus in comparison["mycoamr_only_in_fungar_genes"]:
                m = comparison["mycoamr"][locus]
                af = (
                    "n/a"
                    if m["allele_fraction"] is None
                    else f"{m['allele_fraction']:.2f}"
                )
                lines.append(
                    f"| {locus} | {m['zygosity']} | {af} | {m['matched']} |"
                )

    lines += [
        "",
        "## Limits",
        "",
        (
            "- Eight isolates from four patients; descriptive only. Only the "
            "added pairs' ERG11 loci (R467K/V437I) are labelled, in the "
            "truth-set evaluation; this comparison estimates no accuracy."
        ),
        (
            "- FUNGAR reports mutation presence, not zygosity, AF, LOH or phase. "
            "Shared loci therefore say nothing about the distinguishing states."
        ),
        (
            "- mycoamr substitutions are counted across all annotated genes, "
            "not only FUNGAR's database; raw counts are not comparable as "
            "false-positive rates."
        ),
        (
            "- The added pairs are not independent biological replicates; each "
            "patient contributes one susceptible and one resistant isolate."
        ),
        (
            "- ChroQueTas remains out of scope: it requires an assembly or "
            "proteome and cannot consume these reads."
        ),
        "",
    ]
    args.out.write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {args.json} and {args.out}")
    for run, sample in samples.items():
        c = sample["comparison"]["counts"]
        print(
            f"{run}: {c['fungar_loci']} FUNGAR loci, {c['shared']} shared, "
            f"{c['fungar_only']} FUNGAR-only"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

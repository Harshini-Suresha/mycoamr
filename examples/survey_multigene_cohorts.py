"""Can any public C. albicans cohort decide the LOH architecture test?

ANALYSIS_PLAN.md v1.16 registers an architecture test whose predictor is the
atlas LOH frequency of the window a resistance locus falls in. It is not
evaluable below three distinct windows or ten observations, because a
predictor with no variance records an empty comparison rather than a failed
prediction. That is exactly what happened on the serial cohorts, where every
resistance locus fell inside one 10 kb window spanning about 1 kb of ERG11,
and the C. tropicalis cohort has the same shape: all 18 of its matched calls
are ERG11.

The manuscript's Discussion states the requirement that would break the tie --
"a cohort carrying resistance variants in several genes and an atlas on that
cohort's assembly". The C. albicans atlas already exists at 130 runs, so the
open question is only whether the cohort does. This script answers it from
the FungAMR-ENA join already built by examples/build_fungamr_ena_cohort.py.

Distinct genes are counted per study and per isolate, with CNV and aneuploidy
records excluded: FungAMR carries those in the same gene column as point
mutations (as "Chr1", "Chr 6", mutation_type "CNVs"), and a whole-chromosome
duplication has no locus to place in a window.

FungAMR is CC BY-NC-ND 4.0. It is read from the user's own cache and never
redistributed; only join facts leave this script -- study accessions, run
counts and gene names.

Usage: python examples/survey_multigene_cohorts.py
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import pathlib

from mycoamr.databases import fungamr

REPO = pathlib.Path(__file__).resolve().parent.parent
JOIN = REPO / "data" / "fungamr_ena_cohort.tsv"
OUT_JSON = REPO / "data" / "validation" / "multigene_cohort_survey.json"
OUT_MD = REPO / "data" / "validation" / "multigene_cohort_survey.md"

#: plan v1.16: below these the architecture test is not evaluable.
MIN_WINDOWS = 3
MIN_OBSERVATIONS = 10


def gene_by_record(path: pathlib.Path) -> dict[str, str]:
    """record ID -> gene, for point mutations only."""
    genes: dict[str, str] = {}
    with open(path, newline="", encoding="utf-8", errors="replace") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rid = (row.get("ID") or "").strip()
            gene = (row.get("gene or protein name") or "").strip()
            if not rid or not gene:
                continue
            if (row.get("mutation_type") or "").strip() == "CNVs":
                continue
            if gene.startswith("Chr"):
                continue
            genes[rid] = gene
    return genes


def survey(join: pathlib.Path, genes: dict[str, str]) -> dict[str, object]:
    with open(join, newline="", encoding="utf-8") as handle:
        rows = [
            r
            for r in csv.DictReader(handle, delimiter="\t")
            # the mapping reference, not an isolate
            if r.get("classification") != "reference_sc5314"
        ]
    studies: dict[str, dict[str, set[str]]] = collections.defaultdict(
        lambda: {"genes": set(), "runs": set(), "mic_runs": set()}
    )
    per_isolate: dict[tuple[str, str], set[str]] = collections.defaultdict(set)
    for row in rows:
        entry = studies[row["study_accession"]]
        entry["runs"].add(row["run_accession"])
        if (row.get("mic_summary") or "").strip():
            entry["mic_runs"].add(row["run_accession"])
        for rid in (row.get("fungamr_record_ids") or "").split(";"):
            gene = genes.get(rid.strip())
            if not gene:
                continue
            # a few records name several genes in one field
            for part in (p.strip() for p in gene.split(",")):
                if part:
                    entry["genes"].add(part)
                    per_isolate[(row["study_accession"], row["strain_key"])].add(part)

    by_study = {
        st: {
            "runs": len(e["runs"]),
            "runs_with_mic": len(e["mic_runs"]),
            "genes": sorted(e["genes"]),
        }
        for st, e in studies.items()
    }
    pooled = sorted({g for e in studies.values() for g in e["genes"]})
    counts = collections.Counter(len(v) for v in per_isolate.values())
    best = max((len(e["genes"]) for e in studies.values()), default=0)
    return {
        "joined_runs": len(rows),
        "studies": dict(sorted(by_study.items(), key=lambda kv: -len(kv[1]["genes"]))),
        "max_genes_in_one_study": best,
        "genes_pooled_across_studies": pooled,
        "isolates_with_2_or_more_genes": sum(n for k, n in counts.items() if k >= 2),
        "isolates_with_3_or_more_genes": sum(n for k, n in counts.items() if k >= 3),
        "min_windows_required": MIN_WINDOWS,
        "verdict": (
            "evaluable"
            if best >= MIN_WINDOWS
            else "no public cohort reaches the registered minimum"
        ),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--join", type=pathlib.Path, default=JOIN)
    parser.add_argument("--json", type=pathlib.Path, default=OUT_JSON)
    parser.add_argument("--out", type=pathlib.Path, default=OUT_MD)
    args = parser.parse_args(argv)

    result = survey(args.join, gene_by_record(fungamr.cache_path()))
    args.json.parent.mkdir(parents=True, exist_ok=True)
    args.json.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")

    lines = [
        "# Can a public cohort decide the LOH architecture test?",
        "",
        f"FungAMR release `{fungamr.RELEASE}`, joined to ENA *C. albicans* WGS",
        "runs by `examples/build_fungamr_ena_cohort.py`. CNV and aneuploidy",
        "records are excluded: a whole-chromosome duplication has no locus to",
        "place in a 10 kb window.",
        "",
        f"- joined runs (SC5314 reference excluded): {result['joined_runs']}",
        f"- **most genes in any single study: {result['max_genes_in_one_study']}**",
        (
            f"- genes pooled across every study: "
            f"{len(result['genes_pooled_across_studies'])} "
            f"({', '.join(result['genes_pooled_across_studies'])})"
        ),
        f"- isolates carrying variants in >=2 genes: {result['isolates_with_2_or_more_genes']}",
        f"- isolates carrying variants in >=3 genes: **{result['isolates_with_3_or_more_genes']}**",
        "",
        (
            f"Plan v1.16 needs at least {MIN_WINDOWS} distinct windows and "
            f"{MIN_OBSERVATIONS} observations."
        ),
        f"**Verdict: {result['verdict']}.**",
        "",
        "| study | runs | runs with MIC | genes | gene list |",
        "|---|---:|---:|---:|---|",
    ]
    for st, e in result["studies"].items():
        lines.append(
            f"| {st} | {e['runs']} | {e['runs_with_mic']} | {len(e['genes'])} | "
            f"{', '.join(e['genes']) or '--'} |"
        )
    lines += [
        "",
        "**Scope.** This covers runs where FungAMR records a resistance variant",
        "*and* an ENA WGS run exists under a matchable strain label. A curated",
        "database's silence is not nature's: isolates may carry variants in more",
        "genes than FungAMR records for them, and runs whose strain labels do not",
        "match are invisible here. The survey bounds what is reachable from the",
        "public archive by this route, not what exists.",
        "",
        "## Reproduce",
        "",
        "```bash",
        "python examples/survey_multigene_cohorts.py",
        "```",
    ]
    args.out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines[:18]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

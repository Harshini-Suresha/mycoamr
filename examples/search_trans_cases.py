"""Search every local VCF for a natural trans compound heterozygote.

Prediction 2 (``STRATEGY.md`` §4a) needs a real trans case: two
heterozygous resistance-panel variants in one gene on opposite
haplotypes. The four read-backed phased BAMs resolved only cis pairs.
This script scans all locally available consequence-annotated VCFs —
the 42 Ford-cohort ``csq`` VCFs, the four read-backed phased VCFs and
SC5314 — through the library's own phase analysis, and reports per
isolate how many compound-heterozygous panel genes are cis, trans or
unresolved.

A VCF without phase information can only contribute unresolved genes;
that is reported as such, not as evidence of absence. Re-running this
script on long-read-derived VCFs is the intended path to a natural
trans case.

Usage:
    python examples/search_trans_cases.py --vcf-dir data/validation/kaggle_batch1/vcf ...
"""

from __future__ import annotations

import argparse
import gzip
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from mycoamr.panels import canonical_gene, get_panel
from mycoamr.variants import read_vcf
from mycoamr.zygosity.phase import analyse

SPECIES = "Candida albicans"


def phased_genotype_count(path: pathlib.Path) -> int:
    opener = gzip.open if path.suffix == ".gz" else open
    count = 0
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            gt = fields[9].split(":")[0]
            if "|" in gt:
                count += 1
    return count


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf-dir", type=pathlib.Path, action="append", required=True)
    parser.add_argument("--out-md", type=pathlib.Path, default=pathlib.Path("data/validation/trans_search.md"))
    parser.add_argument("--out-json", type=pathlib.Path, default=pathlib.Path("data/validation/trans_search.json"))
    args = parser.parse_args()

    panel = get_panel(SPECIES)
    genes = {g.name for g in panel.genes} if panel else None

    found: list[pathlib.Path] = []
    for directory in args.vcf_dir:
        found.extend(sorted(directory.glob("*.vcf")))
        found.extend(sorted(directory.glob("*.vcf.gz")))
    # The same run can appear in several batch directories (and again as
    # its phased rewrite). Count each run once, preferring the file with
    # the most phased genotypes, which is the phased rewrite when present.
    by_run: dict[str, pathlib.Path] = {}
    for path in found:
        run = path.name.split(".")[0]
        current = by_run.get(run)
        if current is None or phased_genotype_count(path) > phased_genotype_count(current):
            by_run[run] = path
    files = [by_run[run] for run in sorted(by_run)]

    per_isolate = []
    totals = {"cis": 0, "trans": 0, "unresolved": 0}
    trans_hits = []
    for path in files:
        run = path.name.split(".")[0]
        variants, _report = read_vcf(path)
        phase_report = analyse(
            variants, genes, lambda name: canonical_gene(name, SPECIES)
        )
        row = {
            "run": run,
            "vcf": str(path),
            "phased_genotypes": phased_genotype_count(path),
            "compound_genes": len(phase_report.compound_genes),
            "cis": len(phase_report.cis),
            "trans": len(phase_report.trans),
            "unresolved": len(phase_report.unresolved),
        }
        per_isolate.append(row)
        for key in totals:
            totals[key] += row[key]
        for compound in phase_report.trans:
            trans_hits.append(
                {
                    "run": run,
                    "gene": compound.gene,
                    "variants": [
                        str(c.substitution)
                        for v in compound.variants
                        for c in v.consequences
                        if c.substitution is not None
                    ],
                }
            )
        print(
            f"{run}: phased_gt={row['phased_genotypes']} "
            f"compound={row['compound_genes']} cis={row['cis']} "
            f"trans={row['trans']} unresolved={row['unresolved']}",
            flush=True,
        )

    payload = {
        "species": SPECIES,
        "files_scanned": len(files),
        "totals": totals,
        "trans_hits": trans_hits,
        "per_isolate": per_isolate,
    }
    args.out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    lines = [
        "# Natural trans compound-heterozygote search (local VCFs)",
        "",
        f"- Files scanned: {len(files)}",
        (
            f"- Compound-heterozygous panel genes: cis={totals['cis']}, "
            f"trans={totals['trans']}, unresolved={totals['unresolved']}"
        ),
        f"- Natural trans hits: {len(trans_hits)}",
        "",
    ]
    if trans_hits:
        for hit in trans_hits:
            lines.append(f"- TRANS {hit['run']} {hit['gene']}: {hit['variants']}")
    else:
        lines += [
            "No natural trans compound heterozygote was found in the scanned",
            "VCFs. Unphased cohort VCFs contribute unresolved genes only;",
            "the four read-backed phased VCFs resolved cis pairs only.",
            "A natural trans case therefore remains unobserved locally and",
            "prediction 2 remains untested (not refuted). Re-run this script",
            "on long-read-derived VCFs to close this gap.",
        ]
    lines += ["", "| run | phased GTs | compound genes | cis | trans | unresolved |", "|---|---|---|---|---|---|"]
    for row in per_isolate:
        lines.append(
            f"| {row['run']} | {row['phased_genotypes']} | {row['compound_genes']} "
            f"| {row['cis']} | {row['trans']} | {row['unresolved']} |"
        )
    args.out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"wrote {args.out_md} and {args.out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

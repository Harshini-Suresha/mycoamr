"""Measure how often a C. albicans resistance-gene call is heterozygous.

A presence/absence annotation reports that a resistance variant is there and
discards the zygosity. This measures how often the discarded information
actually exists, across every C. albicans VCF committed to this repository.

The unit of independence is the isolate, not the call: calls within one
isolate share a genome, so the interval is computed across isolates.

    python examples/zygosity_of_resistance_calls.py            # measure
    python examples/zygosity_of_resistance_calls.py --check    # verify artifact
"""

from __future__ import annotations

import argparse
import collections
import json
import pathlib
import statistics
import subprocess
import sys

REPO = pathlib.Path(__file__).resolve().parent.parent
ARTIFACT = REPO / "data/validation/zygosity_of_resistance_calls.json"

# Every directory of called C. albicans VCFs in the repository. Confirmed as
# C. albicans by contig ID (NC_032089.1 is SC5314 chromosome 1) rather than by
# directory name. An accession present in more than one directory is counted
# once, the first listed winning.
COHORTS = (
    "data/batch4/vcf",
    "data/mctaggart2020/vcf",
    "data/coste2007/vcf",
    "data/coste_group_a/vcf",
    "data/matched_substitution/vcf",
    "data/validation/kaggle_batch1/vcf",
    "data/validation/kaggle_batch2/vcf",
    "data/validation/kaggle_batch3/vcf",
    "data/validation/kaggle_repair1/vcf",
    "data/validation/kaggle_repair2/vcf",
)

# Re-annotating this isolate must reproduce the committed per-isolate artifact,
# or the batch is not measuring what the existing numbers measured.
CONTROL = "SRR1542425"
CONTROL_EXPECTED = {"het": 77, "hom_alt": 2, "unknown": 1}


def vcf_paths() -> dict[str, pathlib.Path]:
    found: dict[str, pathlib.Path] = {}
    for cohort in COHORTS:
        for path in sorted((REPO / cohort).glob("*.csq.vcf.gz")):
            found.setdefault(path.name.replace(".csq.vcf.gz", ""), path)
    return found


def annotate(accession: str, vcf: pathlib.Path, cache: pathlib.Path) -> dict:
    dest = cache / f"{accession}.json"
    if not dest.exists():
        subprocess.run(
            [sys.executable, "-m", "mycoamr.cli", "annotate", str(vcf),
             "--species", "Candida albicans", "--isolate", accession,
             "--format", "json", "-o", str(dest)],
            cwd=REPO, check=True, capture_output=True, text=True, timeout=900,
        )
    with dest.open() as handle:
        return json.load(handle)


def zygosity_counts(annotation: dict) -> collections.Counter:
    calls = [c for c in (annotation.get("calls") or []) if "zygosity" in c]
    return collections.Counter(c["zygosity"] for c in calls)


def called_genes(annotation: dict) -> set[str]:
    """Gene names among the calls that carry a zygosity.

    The same filter as ``zygosity_counts``, so the gene set and the call
    counts describe the same calls. These are the genes the resistance
    database carries for the species, which is wider than the curated panel.
    """
    return {
        c["gene"]
        for c in (annotation.get("calls") or [])
        if "zygosity" in c and c.get("gene")
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="verify the committed artifact instead of measuring")
    parser.add_argument("--cache", default=None,
                        help="directory for per-isolate annotations")
    args = parser.parse_args()

    if args.check:
        if not ARTIFACT.exists():
            print(f"missing artifact: {ARTIFACT}")
            return 1
        with ARTIFACT.open() as handle:
            stored = json.load(handle)
        rows = stored["rows"]
        fractions = [r["het_fraction"] for r in rows]
        mean = statistics.mean(fractions)
        claimed = stored["isolate_level"]["mean_het_fraction"]
        ok = abs(mean - claimed) < 5e-4 and len(rows) == stored["n_isolates"]
        n_genes, gene_list = stored.get("n_genes"), stored.get("genes")
        if n_genes is not None or gene_list is not None:
            genes_ok = (
                isinstance(gene_list, list)
                and n_genes == len(gene_list) == len(set(gene_list))
            )
            ok = ok and genes_ok
            print(f"artifact: n_genes={n_genes}, list carries "
                  f"{len(gene_list) if isinstance(gene_list, list) else 'n/a'}"
                  f" ({'consistent' if genes_ok else 'INCONSISTENT'})")
        print(f"artifact: {len(rows)} isolates, mean {mean:.1%}, claims {claimed:.1%}")
        print("consistent" if ok else "INCONSISTENT")
        return 0 if ok else 1

    cache = pathlib.Path(args.cache) if args.cache else REPO / "data/validation/zygosity_calls"
    cache.mkdir(parents=True, exist_ok=True)

    paths = vcf_paths()
    if CONTROL not in paths:
        print(f"control isolate {CONTROL} not found; refusing to measure")
        return 1

    control = zygosity_counts(annotate(CONTROL, paths[CONTROL], cache))
    if {k: control[k] for k in CONTROL_EXPECTED} != CONTROL_EXPECTED:
        print(f"control {CONTROL} gave {dict(control)}, expected {CONTROL_EXPECTED}")
        return 1
    print(f"control {CONTROL} reproduces the committed artifact")

    rows = []
    genes: set[str] = set()
    for index, (accession, vcf) in enumerate(sorted(paths.items()), start=1):
        annotation = annotate(accession, vcf, cache)
        counts = zygosity_counts(annotation)
        genes |= called_genes(annotation)
        total = sum(counts.values())
        if not total:
            print(f"  [{index}/{len(paths)}] {accession}: no calls, skipped")
            continue
        rows.append({
            "isolate": accession,
            "source": str(vcf.relative_to(REPO)),
            "n_calls": total,
            "het": counts["het"],
            "hom_alt": counts["hom_alt"],
            "unknown": counts.get("unknown", 0),
            "het_fraction": counts["het"] / total,
        })
        print(f"  [{index}/{len(paths)}] {accession}: {counts['het']}/{total} het")

    fractions = [r["het_fraction"] for r in rows]
    mean = statistics.mean(fractions)
    sd = statistics.stdev(fractions)
    half = 1.990 * sd / len(fractions) ** 0.5
    print(f"\n{len(rows)} isolates, {sum(r['n_calls'] for r in rows):,} calls "
          f"across {len(genes)} genes")
    print(f"mean het fraction {mean:.1%} (95% CI {mean - half:.1%} to {mean + half:.1%})")
    print("genes: " + ", ".join(sorted(genes)))

    stored = None
    if ARTIFACT.exists():
        with ARTIFACT.open() as handle:
            stored = json.load(handle).get("n_genes")
    if stored is not None and stored != len(genes):
        print(f"MISMATCH: artifact records n_genes={stored}, measured {len(genes)}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

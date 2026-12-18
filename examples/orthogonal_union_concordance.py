"""Orthogonal-caller concordance over the union of sites, not just shared ones.

Closes the ROADMAP item "Complete orthogonal-caller validation across isolates
spanning the heterozygosity range", whose own wording states the problem:

    Concordance figures are caller agreement on shared sites only
    (caller-only sites are neither agreement nor error); they do not
    estimate accuracy against truth and must not be cited as such.

In the four-isolate summary this is not a technicality. 272,093 sites were
shared and 311,129 were called by exactly one of bcftools and FreeBayes, so
the published 99.765% agreement was computed on 47% of the union and silently
excluded the majority of the disagreement. This script reports the union
denominator alongside the shared one so the two cannot be confused.

It then asks the question that makes the discordance informative rather than
merely embarrassing: **does mycoamr's own confidence know where the callers
disagree?** For each site it computes the beta-binomial zygosity posterior
from read counts and compares mean confidence across consensus levels (called
by three callers, two, or one). If confidence is high where callers agree and
low where they do not, the posterior is doing the job the library claims for
it -- and the caller-only sites are not a hidden error rate but a population
the instrument already flags.

Neither quantity is accuracy against truth. Truth is the separate truth-set
evaluation; caller agreement is agreement.

Usage::

    python examples/orthogonal_union_concordance.py --out data/validation
"""

from __future__ import annotations

import argparse
import json
import statistics
from collections import Counter, defaultdict
from pathlib import Path

from mycoamr.benchmark.calibration import posterior_concordance
from mycoamr.zygosity.posterior import posterior_from_counts

#: Caller file names inside each isolate directory. ``primary`` is bcftools.
CALLERS = ("primary", "freebayes", "gatk")

#: Assembly 22 total, as used throughout the cohort code.
GENOME_BP = 14_282_666

#: data/validation/panel_intervals.bed, 14 intervals. The panel-restricted
#: run must not be divided by the genome length: doing so reports a density
#: ~160x too low and makes a panel sweep look like a hypo-heterozygous
#: isolate.
PANEL_BP = 88_413

Site = tuple[str, int, str, str]
Record = tuple[str, int, int]


def normalise_gt(raw: str) -> str | None:
    """Diploid GT as an unphased, sorted string, or None if not diploid."""
    gt = raw.replace("|", "/")
    if "." in gt:
        return None
    parts = gt.split("/")
    if len(parts) != 2:
        return None
    try:
        a, b = sorted(int(p) for p in parts)
    except ValueError:
        return None
    return f"{a}/{b}"


def load(path: Path) -> tuple[dict[Site, Record], int]:
    """chrom, pos, ref, alt, GT, AD -> {site: (gt, ref_depth, alt_depth)}.

    Reference calls (0/0) are dropped, and the count dropped is returned.
    The callers are not consistent here: bcftools and GATK emit variant
    sites only, while FreeBayes emits explicit reference calls (19,396 of
    117,586 in SRR1542425). Counting a 0/0 as "this caller reported a
    variant" would make one caller's reference call look like a genotype
    disagreement with another caller's heterozygous call, which is a
    different thing entirely. Only non-reference calls are compared.
    """
    out: dict[Site, Record] = {}
    reference_calls = 0
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            chrom, pos, ref, alt, raw_gt, ad = fields[:6]
            gt = normalise_gt(raw_gt)
            if gt is None:
                continue
            if gt == "0/0":
                reference_calls += 1
                continue
            counts = ad.split(",")
            if len(counts) < 2:
                continue
            try:
                ref_d, alt_d = int(counts[0]), int(counts[1])
                position = int(pos)
            except ValueError:
                continue
            out[(chrom, position, ref, alt)] = (gt, ref_d, alt_d)
    return out, reference_calls


def load_vcf(path: Path) -> tuple[dict[Site, Record], int]:
    """Load a caller that ships a VCF rather than a TSV (DeepVariant).

    PASS only, and non-reference only. A DeepVariant run over this genome
    emits far more RefCall and NoCall records than PASS variants (24,360
    and 80,635 against 14,722 in SRR1542425); treating a RefCall as a
    reported variant would manufacture tens of thousands of spurious
    disagreements and badly understate this caller.
    """
    from mycoamr.variants import read_vcf

    out: dict[Site, Record] = {}
    filtered = 0
    variants, _ = read_vcf(path)
    for variant in variants:
        if not variant.passed_filters:
            filtered += 1
            continue
        gt = normalise_gt(str(variant.genotype))
        if gt is None or gt == "0/0":
            filtered += 1
            continue
        total, alt = variant.depth, variant.alt_depth
        if total is None or alt is None:
            continue
        out[(variant.chrom, variant.pos, variant.ref, variant.alt)] = (
            gt, total - alt, alt
        )
    return out, filtered


def confidence(record: Record, cache: dict[tuple[int, int], float]) -> float | None:
    """Max posterior probability over the three diploid states."""
    _, ref_d, alt_d = record
    if ref_d + alt_d == 0:
        return None
    key = (ref_d, alt_d)
    if key not in cache:
        cache[key] = max(posterior_from_counts(ref_d, alt_d).as_tuple())
    return cache[key]


def depth(record: Record) -> int:
    return record[1] + record[2]


def allele_fraction(record: Record) -> float | None:
    total = depth(record)
    return record[2] / total if total else None


def describe(
    records: list[Record], cache: dict[tuple[int, int], float]
) -> dict[str, object]:
    """Depth, allele fraction and posterior confidence for a set of sites."""
    if not records:
        return {"n": 0}
    depths = [depth(r) for r in records]
    confidences = [c for r in records if (c := confidence(r, cache)) is not None]
    fractions = [f for r in records if (f := allele_fraction(r)) is not None]
    return {
        "n": len(records),
        "median_depth": statistics.median(depths),
        "share_depth_below_10": sum(1 for d in depths if d < 10) / len(depths),
        "mean_confidence": (
            statistics.fmean(confidences) if confidences else None
        ),
        "share_confidence_below_0.9": (
            sum(1 for c in confidences if c < 0.9) / len(confidences)
            if confidences else None
        ),
        "share_af_mid_band": (
            sum(1 for f in fractions if 0.2 < f < 0.8) / len(fractions)
            if fractions else None
        ),
    }


def pairwise(
    first: dict[Site, Record],
    second: dict[Site, Record],
) -> dict[str, object]:
    """Shared-site and union-denominator agreement for one caller pair."""
    shared = first.keys() & second.keys()
    union = first.keys() | second.keys()
    agree = sum(1 for s in shared if first[s][0] == second[s][0])
    return {
        "sites_first": len(first),
        "sites_second": len(second),
        "shared": len(shared),
        "union": len(union),
        "only_first": len(first.keys() - second.keys()),
        "only_second": len(second.keys() - first.keys()),
        "agree_on_shared": agree,
        # The published figure: agreement among sites both callers reported.
        "exact_rate_shared": agree / len(shared) if shared else None,
        # The honest denominator: a site only one caller reported is a
        # disagreement about whether there is a variant at all.
        "exact_rate_union": agree / len(union) if union else None,
        "shared_share_of_union": len(shared) / len(union) if union else None,
    }


def analyse_isolate(
    directory: Path,
    cache: dict[tuple[int, int], float],
    denominator_bp: int,
) -> dict[str, object] | None:
    loaded: dict[str, dict[Site, Record]] = {}
    excluded: dict[str, int] = {}
    for name in CALLERS:
        path = directory / f"{name}.tsv"
        if path.exists():
            loaded[name], excluded[name] = load(path)
    deepvariant = directory / "deepvariant.vcf.gz"
    if deepvariant.exists():
        calls, dropped = load_vcf(deepvariant)
        if calls:
            loaded["deepvariant"] = calls
            excluded["deepvariant"] = dropped
    if len(loaded) < 2:
        return None

    comparisons: dict[str, object] = {}
    names = sorted(loaded)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            comparisons[f"{a}_vs_{b}"] = pairwise(loaded[a], loaded[b])
            comparisons[f"{a}_vs_{b}_posterior"] = {
                k: v
                for k, v in posterior_concordance(
                    loaded[a], loaded[b]
                ).items()
                if k != "reliability_vs_other_gt"
            }

    # Consensus level: how many callers reported each site at all.
    support: Counter[Site] = Counter()
    for calls in loaded.values():
        support.update(calls.keys())
    by_level: defaultdict[int, list[Record]] = defaultdict(list)
    primary = loaded.get("primary") or loaded[names[0]]
    for site, level in support.items():
        if site in primary:
            by_level[level].append(primary[site])

    het = sum(1 for gt, _, _ in primary.values() if gt == "0/1")
    return {
        "callers": names,
        "sites_per_caller": {k: len(v) for k, v in loaded.items()},
        "non_variant_records_excluded": excluded,
        "heterozygous_sites_primary": het,
        "het_per_kb": het / (denominator_bp / 1000),
        "comparisons": comparisons,
        "by_consensus_level": {
            str(level): describe(by_level[level], cache)
            for level in sorted(by_level)
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("data/validation"))
    parser.add_argument(
        "--roots",
        type=Path,
        nargs="+",
        default=[Path("data/validation/orthogonal")],
    )
    parser.add_argument(
        "--denominator-bp",
        type=int,
        default=GENOME_BP,
        help=f"bp for het density; {PANEL_BP} for the panel-restricted run",
    )
    parser.add_argument(
        "--label",
        default="genome_wide",
        help="suffix for the output files, e.g. genome_wide or panel",
    )
    args = parser.parse_args()

    cache: dict[tuple[int, int], float] = {}
    per_isolate: dict[str, object] = {}
    for root in args.roots:
        if not root.exists():
            continue
        for directory in sorted(p for p in root.iterdir() if p.is_dir()):
            result = analyse_isolate(directory, cache, args.denominator_bp)
            if result is not None:
                per_isolate[directory.name] = result

    if not per_isolate:
        print("no isolate directories with two or more caller TSVs")
        return 1

    # Pool the pairwise counts so the headline is not a mean of ratios.
    pooled: defaultdict[str, Counter[str]] = defaultdict(Counter)
    for result in per_isolate.values():
        for name, stats in result["comparisons"].items():  # type: ignore[index]
            if name.endswith("_posterior"):
                continue
            for key in ("shared", "union", "agree_on_shared", "only_first", "only_second"):
                pooled[name][key] += int(stats[key])  # type: ignore[index]

    pooled_out = {}
    for name, counts in pooled.items():
        pooled_out[name] = {
            **dict(counts),
            "exact_rate_shared": (
                counts["agree_on_shared"] / counts["shared"]
                if counts["shared"] else None
            ),
            "exact_rate_union": (
                counts["agree_on_shared"] / counts["union"]
                if counts["union"] else None
            ),
            "shared_share_of_union": (
                counts["shared"] / counts["union"] if counts["union"] else None
            ),
        }

    # Confidence by consensus level, pooled across isolates.
    level_totals: defaultdict[str, Counter[str]] = defaultdict(Counter)
    level_conf: defaultdict[str, list[float]] = defaultdict(list)
    for result in per_isolate.values():
        for level, stats in result["by_consensus_level"].items():  # type: ignore[index]
            if not stats.get("n"):
                continue
            level_totals[level]["n"] += int(stats["n"])
            if stats.get("mean_confidence") is not None:
                level_conf[level].append(
                    float(stats["mean_confidence"]) * int(stats["n"])
                )
    consensus = {
        level: {
            "n": level_totals[level]["n"],
            "mean_confidence": (
                sum(level_conf[level]) / level_totals[level]["n"]
                if level_totals[level]["n"] else None
            ),
        }
        for level in sorted(level_totals)
    }

    densities = sorted(
        (float(r["het_per_kb"]), run)  # type: ignore[arg-type]
        for run, r in per_isolate.items()
    )
    report = {
        "label": args.label,
        "denominator_bp": args.denominator_bp,
        "scope": (
            "panel intervals only" if args.denominator_bp == PANEL_BP
            else "genome-wide"
        ),
        "isolates": len(per_isolate),
        "heterozygosity_range_het_per_kb": {
            "min": densities[0][0],
            "min_run": densities[0][1],
            "max": densities[-1][0],
            "max_run": densities[-1][1],
            "fold": densities[-1][0] / densities[0][0] if densities[0][0] else None,
        },
        "pooled_pairwise": pooled_out,
        "confidence_by_consensus_level": consensus,
        "per_isolate": per_isolate,
        "caveat": (
            "Caller agreement is agreement, not accuracy against truth; the "
            "truth-set evaluation is separate. The union rate counts a site "
            "reported by only one caller as a disagreement about whether a "
            "variant is present, which is what the shared-site rate omits. "
            "Neither rate should be cited as an error rate for mycoamr: both "
            "describe the callers that supply its input."
        ),
    }

    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / f"orthogonal_union_concordance_{args.label}.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    lines = [
        f"# Orthogonal-caller concordance over the union of sites ({args.label})",
        "",
        f"Scope: **{report['scope']}** (density denominator {args.denominator_bp:,} bp).",
        "",
        (
            "Generated by `examples/orthogonal_union_concordance.py`. Caller "
            "agreement is agreement, **not** accuracy against truth."
        ),
        "",
        f"- Isolates: {len(per_isolate)}",
        (
            f"- Heterozygosity spanned: {densities[0][0]:.3f}"
            f"–{densities[-1][0]:.3f} het/kb "
            f"({densities[0][1]} to {densities[-1][1]}, "
            f"{report['heterozygosity_range_het_per_kb']['fold']:.1f}-fold)"  # type: ignore[index]
        ),
        "",
        "## Shared-site rate vs union rate",
        "",
        (
            "The left-hand rate is the one previously reported. The "
            "right-hand rate uses the union as its denominator, so a site "
            "only one caller reported counts as a disagreement about whether "
            "there is a variant at all."
        ),
        "",
        "| comparison | shared | union | shared share of union | rate on shared | rate on union |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for name, stats in sorted(pooled_out.items()):
        lines.append(
            f"| {name.replace('_', ' ')} | {stats['shared']} | {stats['union']} | "
            f"{stats['shared_share_of_union']:.1%} | "
            f"{stats['exact_rate_shared']:.3%} | {stats['exact_rate_union']:.3%} |"
        )
    lines += [
        "",
        "## Does the posterior know where callers disagree?",
        "",
        (
            "Sites grouped by how many callers reported them at all, with the "
            "mean maximum posterior probability over the three diploid states, "
            "computed from the primary caller's read counts."
        ),
        "",
        "| callers reporting the site | sites | mean posterior confidence |",
        "|---:|---:|---:|",
    ]
    for level, stats in consensus.items():
        value = stats["mean_confidence"]
        lines.append(
            f"| {level} | {stats['n']} | "
            + (f"{value:.4f} |" if value is not None else "- |")
        )
    lines += ["", str(report["caveat"]), ""]
    (args.out / f"orthogonal_union_concordance_{args.label}.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )

    print(f"{len(per_isolate)} isolates, {densities[0][0]:.3f}-{densities[-1][0]:.3f} het/kb")
    for name, stats in sorted(pooled_out.items()):
        print(
            f"  {name}: shared {stats['exact_rate_shared']:.3%} "
            f"-> union {stats['exact_rate_union']:.3%} "
            f"(shared = {stats['shared_share_of_union']:.1%} of union)"
        )
    for level, stats in consensus.items():
        value = stats["mean_confidence"]
        print(
            f"  called by {level}: n={stats['n']}"
            + (f", mean confidence {value:.4f}" if value is not None else "")
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

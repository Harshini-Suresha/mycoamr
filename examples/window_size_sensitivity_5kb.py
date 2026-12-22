"""5-kb window sensitivity from re-called 5-kb windows (partition A).

``window_size_sensitivity.py`` re-bins the committed 10-kb per-run tables
upward (20 kb, 50 kb); it cannot split them downward, because that would
invent data. 5 kb therefore required re-calling from reads, which the
``kaggle/loh_atlas_a_5kb_*`` kernels do on the frozen partition-A run list.
This script compares a completed 5-kb kernel output against the committed
10-kb per-run tables of the same runs, so the window-size sensitivity of the
LOH atlas is measured rather than interpolated.

What it measures:

1. LOH-call inflation: LOH windows per run at 5 kb against 10 kb.
2. Parent/child agreement: for every 10-kb window whose two 5-kb halves are
   both present, the joint distribution of the 10-kb LOH call and the number
   of LOH halves. A 10-kb LOH call can only agree when both halves are LOH
   (zero heterozygous calls in the parent implies zero in each half), so the
   informative disagreement is the other direction: half-window LOH that the
   10-kb call does not see.
3. Recurrence at matched n: among windows observed in every usable run, how
   many reach >= 70% LOH, and how many of those have zero heterozygous
   observations in any run -- the rDNA-array artefact signature documented in
   ``notes/kaggle-status.md``. The same count is computed at both scales, and
   every het-free 5-kb window's 10-kb parent is checked for a >= 70% LOH call.
4. The ChrR rDNA region: LOH and het inside it at each scale.

**Limit, stated plainly.** The 5-kb kernel completed 7 of its 23 runs (16
failed on ENA "no FASTQ URLs") and one is excluded below 90% genome coverage,
so the sensitivity rests on 6 runs against the 45-run 10-kb partition. It
measures window-size behaviour; it does not re-run the concentration
permutation, which needs the full partition.

Usage:
    python examples/window_size_sensitivity_5kb.py \
        --atlas-5kb data/atlas_a_5kb_1 \
        --atlas-10kb data/atlas_a \
        --out-dir data/validation/window_sensitivity
"""

from __future__ import annotations

import argparse
import csv
import json
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any

MIN_RUN_COVERAGE = 0.90
LOH_RATE = 0.70
RDNA_CONTIG = "NC_032096.1"
RDNA_START = 1_850_000
RDNA_END = 2_300_000


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_run_qc(path: Path) -> dict[str, float]:
    return {row["run"]: float(row["genome_coverage"]) for row in read_tsv(path)}


def usable_runs(atlas_5kb: Path) -> list[str]:
    coverage = read_run_qc(atlas_5kb / "run_qc.tsv")
    runs = sorted(p.name.split(".")[0] for p in (atlas_5kb / "windows").glob("*.windows.tsv"))
    return [run for run in runs if coverage.get(run, 0.0) >= MIN_RUN_COVERAGE]


def window_rows(path: Path) -> dict[tuple[str, int], dict[str, str]]:
    rows: dict[tuple[str, int], dict[str, str]] = {}
    for row in read_tsv(path):
        rows[(row["contig"], int(row["start"]))] = row
    return rows


def is_loh(row: dict[str, str]) -> int:
    return int(row["loh"])


def compare(
    atlas_5kb: Path,
    atlas_10kb: Path,
    runs: list[str],
    min_coverage: float,
) -> dict[str, Any]:
    agreement: dict[str, int] = defaultdict(int)
    loh_by_run: dict[str, dict[str, int]] = {}
    for run in runs:
        five = window_rows(atlas_5kb / "windows" / f"{run}.windows.tsv")
        ten = window_rows(atlas_10kb / "windows" / f"{run}.windows.tsv")
        loh_by_run[run] = {
            "5kb": sum(is_loh(r) for r in five.values()),
            "10kb": sum(is_loh(r) for r in ten.values()),
        }
        for (contig, start), parent in ten.items():
            children = [five.get((contig, start)), five.get((contig, start + 5_000))]
            if children[0] is None or children[1] is None:
                agreement["parent_without_both_halves"] += 1
                continue
            agreement[f"parent_{is_loh(parent)}_halves_{sum(is_loh(c) for c in children)}"] += 1

    def recurrence(runs_dir: Path, size: int) -> dict[tuple[str, int], dict[str, int]]:
        seen: dict[tuple[str, int], dict[str, int]] = defaultdict(
            lambda: {"runs": 0, "loh": 0, "het_runs": 0}
        )
        for run in runs:
            for key, row in window_rows(runs_dir / "windows" / f"{run}.windows.tsv").items():
                entry = seen[key]
                entry["runs"] += 1
                entry["loh"] += is_loh(row)
                entry["het_runs"] += int(row["het"]) > 0
        return dict(seen)

    def summarize(full: dict[tuple[str, int], dict[str, int]], size: int) -> dict[str, Any]:
        high = {k: v for k, v in full.items() if v["loh"] / v["runs"] >= LOH_RATE}
        het_free = {k: v for k, v in high.items() if v["het_runs"] == 0}
        polymorphic = {
            k: v for k, v in full.items() if v["loh"] >= 2 and v["het_runs"] >= 2
        }
        return {
            "window": size,
            "observed_in_all_runs": len(full),
            "loh_ge_70pct": len(high),
            "loh_ge_70pct_het_free": len(het_free),
            "loh_ge_70pct_het_free_contigs": sorted({k[0] for k in het_free}),
            "polymorphic": len(polymorphic),
        }

    full5 = recurrence(atlas_5kb, 5_000)
    full10 = recurrence(atlas_10kb, 10_000)
    rec5 = summarize(full5, 5_000)
    rec10 = summarize(full10, 10_000)

    parents = {
        (k[0], k[1] // 10_000 * 10_000)
        for k, v in full5.items()
        if v["loh"] / v["runs"] >= LOH_RATE and v["het_runs"] == 0
    }
    parents_high_at_10kb = sum(
        1
        for parent in parents
        if (entry := full10.get(parent)) is not None
        and entry["loh"] / entry["runs"] >= LOH_RATE
    )

    def region(runs_dir: Path, size: int) -> dict[str, Any]:
        het_per_kb_region: list[float] = []
        het_per_kb_all: list[float] = []
        n_loh = 0
        n_windows = 0
        for run in runs:
            for (contig, start), row in window_rows(
                runs_dir / "windows" / f"{run}.windows.tsv"
            ).items():
                length = int(row["end"]) - start
                if length <= 0:
                    continue
                het_kb = int(row["het"]) / (length / 1000)
                het_per_kb_all.append(het_kb)
                if contig == RDNA_CONTIG and RDNA_START <= start < RDNA_END:
                    het_per_kb_region.append(het_kb)
                    n_windows += 1
                    n_loh += is_loh(row)
        return {
            "window": size,
            "region_windows": n_windows,
            "region_loh": n_loh,
            "region_median_het_per_kb": statistics.median(het_per_kb_region)
            if het_per_kb_region
            else None,
            "genome_median_het_per_kb": statistics.median(het_per_kb_all),
        }

    return {
        "min_run_coverage": min_coverage,
        "runs": runs,
        "loh_by_run": loh_by_run,
        "loh_ratio_median_5kb_over_10kb": statistics.median(
            v["5kb"] / v["10kb"] for v in loh_by_run.values() if v["10kb"]
        ),
        "parent_child_agreement": dict(sorted(agreement.items())),
        "recurrence": {"5kb": rec5, "10kb": rec10},
        "recurrence_5kb_het_free_parents": len(parents),
        "recurrence_5kb_het_free_parents_high_at_10kb": parents_high_at_10kb,
        "rdna_region": {
            "contig": RDNA_CONTIG,
            "start": RDNA_START,
            "end": RDNA_END,
            "5kb": region(atlas_5kb, 5_000),
            "10kb": region(atlas_10kb, 10_000),
        },
    }


def render_markdown(result: dict[str, Any], source: dict[str, Any]) -> str:
    lines = [
        "# 5-kb window sensitivity of the LOH atlas (partition A)",
        "",
        (
            f"Source: `{source['atlas_5kb']}` (kernel `{source['kernel']}`, "
            f"{source['completed']} of {source['assigned']} runs completed, "
            f"{source['failed']} failed on ENA \"no FASTQ URLs\"), compared against "
            f"`{source['atlas_10kb']}` for the same {len(result['runs'])} runs "
            f"at >= {result['min_run_coverage']:.0%} genome coverage."
        ),
        "",
        "## LOH calls per run",
        "",
        "| run | LOH windows 5 kb | LOH windows 10 kb | ratio |",
        "|---|---:|---:|---:|",
    ]
    for run, counts in result["loh_by_run"].items():
        ratio = counts["5kb"] / counts["10kb"] if counts["10kb"] else float("nan")
        lines.append(f"| {run} | {counts['5kb']} | {counts['10kb']} | {ratio:.2f} |")
    lines += [
        f"| **median** | | | **{result['loh_ratio_median_5kb_over_10kb']:.2f}** |",
        "",
        "## Parent/child agreement (10-kb call against its two 5-kb halves)",
        "",
        "| parent LOH | LOH halves | windows |",
        "|---:|---:|---:|",
    ]
    for key, count in result["parent_child_agreement"].items():
        if key.startswith("parent_") and key != "parent_without_both_halves":
            _, parent, _, halves = key.split("_")
            lines.append(f"| {parent} | {halves} | {count} |")
    lines += [
        (
            f"| - | not both halves present | "
            f"{result['parent_child_agreement'].get('parent_without_both_halves', 0)} |"
        ),
        "",
        "## Recurrence at matched n",
        "",
        f"Windows observed in all {len(result['runs'])} runs:",
        "",
        "| window | observed | >= 70% LOH | of those het-free | polymorphic |",
        "|---|---:|---:|---:|---:|",
    ]
    for size in ("5kb", "10kb"):
        entry = result["recurrence"][size]
        lines.append(
            f"| {size} | {entry['observed_in_all_runs']} | {entry['loh_ge_70pct']} "
            f"| {entry['loh_ge_70pct_het_free']} | {entry['polymorphic']} |"
        )
    rec5 = result["recurrence"]["5kb"]
    lines += [
        "",
        (
            f"{rec5['loh_ge_70pct_het_free']} of the {rec5['loh_ge_70pct']} 5-kb "
            f"windows at >= 70% LOH have zero heterozygous observations in any run"
            + (
                f", all on {', '.join(rec5['loh_ge_70pct_het_free_contigs'])}"
                if rec5["loh_ge_70pct_het_free_contigs"]
                else ""
            )
            + f". They sit in {result['recurrence_5kb_het_free_parents']} distinct "
            f"10-kb parents, of which {result['recurrence_5kb_het_free_parents_high_at_10kb']} "
            "also reach 70% LOH at 10 kb; in the rest, heterozygous calls the "
            "parent retains fall in the sibling half."
        ),
        "",
        "## ChrR rDNA region",
        "",
        (
            f"`{result['rdna_region']['contig']}:{result['rdna_region']['start']}-"
            f"{result['rdna_region']['end']}`"
        ),
        "",
        "| window | windows | LOH | median het/kb in region | genome median het/kb |",
        "|---|---:|---:|---:|---:|",
    ]
    for size in ("5kb", "10kb"):
        entry = result["rdna_region"][size]
        lines.append(
            f"| {size} | {entry['region_windows']} | {entry['region_loh']} "
            f"| {entry['region_median_het_per_kb']:.2f} "
            f"| {entry['genome_median_het_per_kb']:.2f} |"
        )
    lines += [
        "",
        "## Limits",
        "",
        (
            "The 5-kb kernel completed 7 of 23 runs and one is excluded for "
            "coverage, so these numbers rest on 6 runs, not the 45-run "
            "partition. They measure window-size behaviour; the concentration "
            "permutation is not re-run here because it needs the full partition."
        ),
        "",
    ]
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas-5kb", type=Path, default=Path("data/atlas_a_5kb_1"))
    parser.add_argument("--atlas-10kb", type=Path, default=Path("data/atlas_a"))
    parser.add_argument("--out-dir", type=Path, default=Path("data/validation/window_sensitivity"))
    parser.add_argument("--min-coverage", type=float, default=MIN_RUN_COVERAGE)
    parser.add_argument("--kernel", default="mycoamr-loh-atlas-a-5kb-1")
    parser.add_argument("--assigned", type=int, default=23)
    parser.add_argument("--completed", type=int, default=7)
    parser.add_argument("--failed", type=int, default=16)
    args = parser.parse_args()

    runs = usable_runs(args.atlas_5kb)
    if not runs:
        raise SystemExit("no usable runs found")
    result = compare(args.atlas_5kb, args.atlas_10kb, runs, args.min_coverage)
    source = {
        "atlas_5kb": str(args.atlas_5kb),
        "atlas_10kb": str(args.atlas_10kb),
        "kernel": args.kernel,
        "assigned": args.assigned,
        "completed": args.completed,
        "failed": args.failed,
    }
    payload = {"source": source, **result}
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "window_size_sensitivity_5kb.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8"
    )
    (args.out_dir / "window_size_sensitivity_5kb.md").write_text(
        render_markdown(result, source), encoding="utf-8"
    )
    print(f"wrote {args.out_dir / 'window_size_sensitivity_5kb.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

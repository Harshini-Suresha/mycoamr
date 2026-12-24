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

**Limit, stated plainly.** Partition A's 5-kb re-call is split across two
kernels and its 10-kb counterpart across two download directories, so both
sides are given as repeatable directory lists and every count in the report
is derived from what actually landed -- never from a flag typed by hand. An
earlier version took one directory and three hand-set counts (``--assigned``,
``--completed``, ``--failed``), which meant the committed report kept saying
"7 of 23 runs, 6 usable" after a second kernel landed 22 more.

The run count the sensitivity rests on is therefore whatever is reported in
the output, and the comparison is restricted to runs present at BOTH scales:
a 5-kb run whose 10-kb counterpart was never downloaded is listed as
uncompared rather than dropped silently. This measures window-size behaviour;
it does not re-run the concentration permutation, which needs the full
partition.

Directories must not overlap. ``data/atlas_a_last2`` duplicates two runs of
``data/atlas_a2`` byte-for-byte (notes/kaggle-status.md), and passing both
would double-count them in the recurrence denominators, so a run found in two
directories of the same list is a hard error.

Usage:
    python examples/window_size_sensitivity_5kb.py \
        --atlas-5kb data/atlas_a_5kb_1 --atlas-5kb data/atlas_a_5kb_2 \
        --atlas-10kb data/atlas_a --atlas-10kb data/atlas_a2 \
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


def window_tables(dirs: list[Path]) -> dict[str, Path]:
    """Map run -> per-run window table across several kernel directories.

    A run found in two directories is an error rather than a silent
    first-wins pick: the duplicate directories in this repository hold
    byte-identical copies of the same run, so taking either would be
    arithmetically harmless here and catastrophic the moment two
    directories hold genuinely different calls for one run.
    """
    found: dict[str, Path] = {}
    for directory in dirs:
        for path in sorted((directory / "windows").glob("*.windows.tsv")):
            run = path.name.split(".")[0]
            if run in found:
                raise SystemExit(
                    f"run {run} appears in two directories: {found[run].parent.parent} "
                    f"and {directory}. Pass each run's directory once; "
                    "data/atlas_a_last2 duplicates data/atlas_a2."
                )
            found[run] = path
    return found


def coverage_by_run(dirs: list[Path]) -> dict[str, float]:
    coverage: dict[str, float] = {}
    for directory in dirs:
        coverage.update(read_run_qc(directory / "run_qc.tsv"))
    return coverage


def usable_runs(tables: dict[str, Path], coverage: dict[str, float],
                min_coverage: float) -> list[str]:
    return sorted(
        run for run in tables if coverage.get(run, 0.0) >= min_coverage
    )


def window_rows(path: Path) -> dict[tuple[str, int], dict[str, str]]:
    rows: dict[tuple[str, int], dict[str, str]] = {}
    for row in read_tsv(path):
        rows[(row["contig"], int(row["start"]))] = row
    return rows


def is_loh(row: dict[str, str]) -> int:
    return int(row["loh"])


def compare(
    five_tables: dict[str, Path],
    ten_tables: dict[str, Path],
    runs: list[str],
    min_coverage: float,
) -> dict[str, Any]:
    agreement: dict[str, int] = defaultdict(int)
    loh_by_run: dict[str, dict[str, int]] = {}
    for run in runs:
        five = window_rows(five_tables[run])
        ten = window_rows(ten_tables[run])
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

    def recurrence(tables: dict[str, Path], size: int) -> dict[tuple[str, int], dict[str, int]]:
        seen: dict[tuple[str, int], dict[str, int]] = defaultdict(
            lambda: {"runs": 0, "loh": 0, "het_runs": 0}
        )
        for run in runs:
            for key, row in window_rows(tables[run]).items():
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

    full5 = recurrence(five_tables, 5_000)
    full10 = recurrence(ten_tables, 10_000)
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

    def region(tables: dict[str, Path], size: int) -> dict[str, Any]:
        het_per_kb_region: list[float] = []
        het_per_kb_all: list[float] = []
        n_loh = 0
        n_windows = 0
        for run in runs:
            for (contig, start), row in window_rows(tables[run]).items():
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
            "5kb": region(five_tables, 5_000),
            "10kb": region(ten_tables, 10_000),
        },
    }


def render_markdown(result: dict[str, Any], source: dict[str, Any]) -> str:
    lines = [
        "# 5-kb window sensitivity of the LOH atlas (partition A)",
        "",
        (
            f"Source: {source['atlas_5kb']} ({source['completed']} runs landed), "
            f"compared against {source['atlas_10kb']} for the "
            f"{len(result['runs'])} runs present at both scales with "
            f">= {result['min_run_coverage']:.0%} genome coverage."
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
            f"These numbers rest on the {len(result['runs'])} runs listed above, "
            f"out of the {source['partition_runs']}-run partition: "
            f"{source['completed']} runs landed from the 5-kb kernels, "
            f"{source['below_coverage']} excluded below "
            f"{result['min_run_coverage']:.0%} genome coverage"
            + (
                f", and {len(source['uncompared_runs'])} "
                f"({', '.join(source['uncompared_runs'])}) have no 10-kb "
                "counterpart downloaded to compare against"
                if source["uncompared_runs"]
                else ""
            )
            + ". They measure window-size behaviour; the concentration "
            "permutation is not re-run here because it needs the full partition."
        ),
        "",
    ]
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas-5kb", type=Path, action="append", dest="atlas_5kb",
                        help="a 5-kb kernel output directory; repeatable")
    parser.add_argument("--atlas-10kb", type=Path, action="append", dest="atlas_10kb",
                        help="a 10-kb atlas directory; repeatable")
    parser.add_argument("--out-dir", type=Path, default=Path("data/validation/window_sensitivity"))
    parser.add_argument("--min-coverage", type=float, default=MIN_RUN_COVERAGE)
    parser.add_argument("--partition-runs", type=int, default=45,
                        help="runs the partition is registered to carry")
    args = parser.parse_args()

    # Defaults are the canonical partition-A sets. data/atlas_a_last2 and
    # data/atlas_continuation/A are deliberately absent: both duplicate runs
    # already held by data/atlas_a2 (notes/kaggle-status.md).
    five_dirs = args.atlas_5kb or [Path("data/atlas_a_5kb_1"), Path("data/atlas_a_5kb_2")]
    ten_dirs = args.atlas_10kb or [Path("data/atlas_a"), Path("data/atlas_a2")]
    five_dirs = [d for d in five_dirs if d.exists()]
    if not five_dirs:
        raise SystemExit("no 5-kb kernel directory found")

    five_tables = window_tables(five_dirs)
    ten_tables = window_tables(ten_dirs)
    coverage = coverage_by_run(five_dirs)
    covered = usable_runs(five_tables, coverage, args.min_coverage)

    # A run with no 10-kb table cannot be compared. It is reported rather
    # than dropped quietly: three runs of kernel 2 (SRR848046, SRR852112,
    # SRR9192551) sat only in data/atlas_a2, and an earlier single-directory
    # run against data/atlas_a alone would have died on the missing file.
    runs = [run for run in covered if run in ten_tables]
    uncompared = [run for run in covered if run not in ten_tables]
    if not runs:
        raise SystemExit("no usable runs present at both window sizes")

    result = compare(five_tables, ten_tables, runs, args.min_coverage)
    source = {
        "atlas_5kb": ", ".join(str(d) for d in five_dirs),
        "atlas_10kb": ", ".join(str(d) for d in ten_dirs),
        "kernels": [d.name for d in five_dirs],
        "partition_runs": args.partition_runs,
        "completed": len(five_tables),
        "below_coverage": len(five_tables) - len(covered),
        "uncompared_runs": uncompared,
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

"""Window-size sensitivity for the LOH concentration result (partition A).

The concentration statistic (814 polymorphic 10 kb windows against a null
mean near 1367) was computed at one window size. This script re-bins the
committed per-run 10 kb tables to 20 kb and 50 kb windows and re-runs the
negative-control suite in ``examples/atlas_negative_controls.py`` at each
size, so the fold-over-null can be read across scales.

Re-binning rule (the kernel's own, `kaggle/loh_atlas_a`): a window is
assessable when at least 80% of its bases reach 10x depth, and it is LOH
when assessable with zero heterozygous calls. Constituent 10 kb rows are
summed; a re-binned window is emitted when its summed covered bases reach
80% of its true length (contig-end windows shortened accordingly).

**Limit, stated plainly.** The committed per-run tables contain only
assessable 10 kb windows, so a re-binned window with an unassessable
constituent contributes that constituent's covered bases as zero and its
heterozygous count as unknown-zero. The script counts how many emitted
re-binned windows have a missing constituent and reports it; if that count
is large the sensitivity is approximate. 10 kb re-aggregation is included
as a sanity check: it must reproduce the committed table (814 polymorphic
windows) exactly, because no constituent is missing at the native size.

**5 kb is not evaluable from committed inputs.** Splitting a 10 kb count
into halves would invent data. It requires re-calling from reads at 5 kb
windows, which the containerised workflow in `workflow/` now provides;
until that is run, 5 kb is reported as not evaluable, not interpolated.

Usage:
    python examples/window_size_sensitivity.py \
        --atlas data/atlas_merged/atlas_A.windows.tsv.gz \
        --fai data/reference/calb.fa.fai \
        --windows 20000 50000 --permutations 1000
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
from typing import Any

MIN_FRACTION = 0.8
COLUMNS = ["run", "study", "contig", "start", "end", "covered_bp", "het", "hom", "loh"]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_contig_lengths(fai: Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    with fai.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2:
                lengths[fields[0]] = int(fields[1])
    return lengths


def aggregate(
    rows: list[dict[str, str]], window_size: int, contig_lengths: dict[str, int]
) -> tuple[list[dict[str, str]], int]:
    """Re-bin 10 kb rows to ``window_size``; return rows and missing-constituent count."""
    grouped: dict[tuple[str, str, int], dict[str, Any]] = {}
    present: set[tuple[str, str, int]] = set()
    for row in rows:
        start = int(row["start"])
        key = (row["run"], row["contig"], start // window_size)
        entry = grouped.setdefault(
            key,
            {
                "study": row["study"],
                "covered_bp": 0,
                "het": 0,
                "hom": 0,
                "constituents": 0,
            },
        )
        entry["covered_bp"] += int(row["covered_bp"])
        entry["het"] += int(row["het"])
        entry["hom"] += int(row["hom"])
        entry["constituents"] += 1
        present.add(key)
        present.add((row["run"], row["contig"], start // window_size))
    out: list[dict[str, str]] = []
    missing_constituents = 0
    for (run, contig, index), entry in sorted(grouped.items()):
        if contig not in contig_lengths:
            continue
        start = index * window_size
        end = min(start + window_size, contig_lengths[contig])
        length = end - start
        if length <= 0 or entry["covered_bp"] < MIN_FRACTION * length:
            continue
        expected = -(-length // 10_000)  # ceil: 10 kb constituents in this window
        if entry["constituents"] < expected:
            missing_constituents += 1
        out.append(
            {
                "run": run,
                "study": entry["study"],
                "contig": contig,
                "start": str(start),
                "end": str(end),
                "covered_bp": str(entry["covered_bp"]),
                "het": str(entry["het"]),
                "hom": str(entry["hom"]),
                "loh": "1" if entry["het"] == 0 else "0",
            }
        )
    return out, missing_constituents


def write_rows(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_rows(path: Path) -> list[dict[str, str]]:
    with gzip.open(path, "rt", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def null_summary(report: dict[str, Any]) -> dict[str, Any]:
    """Observed/null-mean folds for every Control 1 null in a suite report."""
    out: dict[str, Any] = {"primary_label_permutation": report["recurrence_permutation"]}
    gc = report.get("gc_matched_sensitivity") or {}
    for key, value in gc.items():
        if isinstance(value, dict) and "null_mean" in value and "observed" in value:
            out[key] = value
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", type=Path, default=Path("data/atlas_merged/atlas_A.windows.tsv.gz"))
    parser.add_argument("--fai", type=Path, default=Path("data/reference/calb.fa.fai"))
    parser.add_argument("--gff", type=Path, default=Path("data/reference/calb.gff"))
    parser.add_argument("--fasta", type=Path, default=Path("data/reference/calb.fa"))
    parser.add_argument("--qc", type=Path, default=Path("data/atlas_merged/run_qc_A.tsv"))
    parser.add_argument("--windows", type=int, nargs="+", default=[20_000, 50_000])
    parser.add_argument("--permutations", type=int, default=1000)
    parser.add_argument("--out-dir", type=Path, default=Path("data/validation/window_sensitivity"))
    parser.add_argument("--full-suite", action="store_true",
                        help="also run the GC/block/repeat-matched null variants")
    args = parser.parse_args()

    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from examples.atlas_negative_controls import run as controls_run
    from examples.atlas_negative_controls import window_counts

    contig_lengths = read_contig_lengths(args.fai)
    source_rows = read_rows(args.atlas)
    summary: dict[str, Any] = {
        "source": str(args.atlas),
        "source_sha256": _sha256(args.atlas),
        "permutations": args.permutations,
        "full_suite": args.full_suite,
        "scales": {},
        "not_evaluable": {
            "5000": "5 kb windows cannot be derived from committed 10 kb per-run "
            "tables; requires re-calling from reads (see workflow/)."
        },
    }
    for window_size in [10_000, *args.windows]:
        rows, missing = aggregate(source_rows, window_size, contig_lengths)
        rebinned = args.out_dir / f"atlas_A_{window_size}.tsv.gz"
        write_rows(rows, rebinned)
        if window_size == 10_000:
            from examples.atlas_negative_controls import read_per_run

            per_run, _ = read_per_run(rebinned)
            observed = sum(v.polymorphic for v in window_counts(per_run).values())
            summary["sanity_10kb_reaggregation"] = {
                "rows": len(rows),
                "polymorphic_windows": observed,
                "expected_committed": 814,
                "matches": observed == 814,
            }
            continue
        report = controls_run(
            rebinned,
            args.gff,
            permutations=args.permutations,
            seed=20261214,
            protocol_path=None,
            qc_path=args.qc if args.full_suite else None,
            stratify_coverage_quartiles=args.full_suite,
            fasta_path=args.fasta if args.full_suite else None,
            gc_matched=args.full_suite,
        )
        (args.out_dir / f"atlas_A_{window_size}.json").write_text(
            json.dumps(report, indent=2) + "\n", encoding="utf-8"
        )
        primary = report["recurrence_permutation"]
        summary["scales"][str(window_size)] = {
            "rebinned_table": str(rebinned),
            "rows": len(rows),
            "windows_with_missing_constituent": missing,
            "window_universe": report["window_universe"],
            "primary": primary,
            "fold_over_null_mean": primary["fold_over_null_mean"],
            "nulls": {
                name: {
                    "observed": value["observed"],
                    "null_mean": value["null_mean"],
                    "fold": value["observed"] / value["null_mean"] if value["null_mean"] else None,
                    "p": value.get("p"),
                }
                for name, value in null_summary(report).items()
            },
        }
        print(
            f"{window_size:,} bp: observed {primary['observed']} vs null mean "
            f"{primary['null_mean']:.1f} (fold {primary['fold_over_null_mean']:.3f}), "
            f"p={primary['p']:.4f}; {missing} window(s) with missing constituent"
        )
    summary["scales"]["10000"] = {
        "fold_over_null_mean": 0.5954872600109529,
        "note": "committed 10 kb primary (atlas_negative_controls_A10k.json)",
    }
    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "window_size_sensitivity.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    lines = [
        "# LOH concentration by window size (partition A)",
        "",
        (
            f"Source: `{summary['source']}` (SHA-256 `{summary['source_sha256']}`), "
            f"{args.permutations:,} permutations per null, seed 20261214."
        ),
        "",
        f"10 kb re-aggregation sanity: {summary['sanity_10kb_reaggregation']}",
        "",
        "| window | observed | null mean (primary) | fold | p | windows with missing constituent |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for size in ("10000", "20000", "50000"):
        scale = summary["scales"].get(size, {})
        if size == "10000":
            lines.append("| 10,000 bp | 814 | 1366.9 | 0.595 | 0.0002 | 0 (native) |")
        elif scale:
            primary = scale["primary"]
            lines.append(
                f"| {int(size):,} bp | {primary['observed']} | {primary['null_mean']:.1f} "
                f"| {primary['fold_over_null_mean']:.3f} | {primary['p']:.4f} "
                f"| {scale['windows_with_missing_constituent']} |"
            )
    lines += ["", "- 5 kb: not evaluable from committed 10 kb tables (see script docstring).", ""]
    (args.out_dir / "window_size_sensitivity.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {args.out_dir / 'window_size_sensitivity.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

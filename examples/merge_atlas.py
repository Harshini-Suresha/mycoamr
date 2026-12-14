"""Merge per-run LOH atlas kernel outputs into partition and combined atlases.

Each ``--partition LABEL=DIR`` names a kernel output directory containing
``run_qc.tsv`` and ``windows/<run>.windows.tsv``. A partition may span
several directories, so a timed-out kernel and its continuation merge into
one partition. Runs below the 90% genome-coverage gate keep their per-run
tables but are excluded from the atlas tables, matching the kernel
aggregation. The combined recurrent table uses the documented merge rule,
``n_runs >= 5``.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import statistics
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

MIN_RUN_COVERAGE = 0.90
MIN_MERGED_RUNS = 5
WINDOW_COLUMNS = [
    "run",
    "study",
    "contig",
    "start",
    "end",
    "covered_bp",
    "het",
    "hom",
    "loh",
]
RESISTANCE_GENES = {
    "ERG11",
    "ERG16",
    "CYP51",
    "ERG3",
    "ERG251",
    "TAC1",
    "MRR1",
    "UPC2",
    "CDR1",
    "CDR2",
    "CDR11",
    "MDR1",
    "GSC1",
    "FKS1",
    "FUR1",
    "FCA1",
    "FCY1",
    "FCY2",
    "RTA2",
}

Window = tuple[str, int, int]


@dataclass(frozen=True)
class QcRecord:
    run: str
    study: str
    genome_coverage: float


@dataclass(frozen=True)
class WindowRow:
    run: str
    study: str
    contig: str
    start: int
    end: int
    covered_bp: int
    het: int
    hom: int
    loh: int


def _read_qc(path: Path) -> list[QcRecord]:
    with path.open(encoding="utf-8", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        required = {"run", "study", "genome_coverage"}
        missing = required - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path} is missing columns: {sorted(missing)}")
        records = []
        seen: set[str] = set()
        for row in reader:
            run = row["run"]
            study = row["study"]
            try:
                coverage = float(row["genome_coverage"])
            except ValueError as err:
                raise ValueError(f"Invalid coverage in {path}: {row}") from err
            if not run or not study or not 0.0 <= coverage <= 1.0:
                raise ValueError(f"Invalid QC row in {path}: {row}")
            if run in seen:
                raise ValueError(f"Duplicate QC run {run} in {path}")
            seen.add(run)
            records.append(QcRecord(run, study, coverage))
    return records


def _read_windows(path: Path) -> list[WindowRow]:
    with path.open(encoding="utf-8", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        missing = set(WINDOW_COLUMNS) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path} is missing columns: {sorted(missing)}")
        rows = []
        for row in reader:
            contig = row["contig"]
            start = int(row["start"])
            end = int(row["end"])
            covered_bp = int(row["covered_bp"])
            het = int(row["het"])
            hom = int(row["hom"])
            loh = int(row["loh"])
            if (
                not row["run"]
                or not row["study"]
                or not contig
                or end <= start
                or not 0 <= covered_bp <= end - start
                or het < 0
                or hom < 0
                or loh not in (0, 1)
            ):
                raise ValueError(f"Invalid window row in {path}: {row}")
            rows.append(
                WindowRow(
                    row["run"],
                    row["study"],
                    contig,
                    start,
                    end,
                    covered_bp,
                    het,
                    hom,
                    loh,
                )
            )
    return rows


def _load_partitions(
    specs: list[tuple[str, Path]],
) -> dict[str, tuple[dict[str, QcRecord], dict[str, list[WindowRow]]]]:
    if not specs:
        raise ValueError("At least one --partition LABEL=DIR is required")
    qc: dict[str, dict[str, QcRecord]] = defaultdict(dict)
    windows: dict[str, dict[str, list[WindowRow]]] = defaultdict(dict)
    seen_dirs: set[tuple[str, Path]] = set()
    for label, directory in specs:
        if (label, directory) in seen_dirs:
            raise ValueError(f"Partition directory given twice: {label}={directory}")
        seen_dirs.add((label, directory))
        for record in _read_qc(directory / "run_qc.tsv"):
            if record.run in qc[label]:
                raise ValueError(f"Duplicate QC run {record.run} in partition {label}")
            qc[label][record.run] = record
        for path in sorted((directory / "windows").glob("*.windows.tsv")):
            for row in _read_windows(path):
                if row.run not in qc[label]:
                    raise ValueError(
                        f"Window table {path.name} has run {row.run} "
                        f"missing from {directory / 'run_qc.tsv'}"
                    )
                existing = qc[label][row.run]
                if row.study != existing.study:
                    raise ValueError(
                        f"{path.name}: study {row.study} does not match "
                        f"QC study {existing.study}"
                    )
                windows[label].setdefault(row.run, []).append(row)
    return {label: (qc[label], windows[label]) for label in qc}


def _validate_partitions(
    partitions: dict[str, tuple[dict[str, QcRecord], dict[str, list[WindowRow]]]],
) -> None:
    run_partition: dict[str, str] = {}
    study_partition: dict[str, str] = {}
    for label, (qc, windows) in partitions.items():
        for run, record in qc.items():
            usable = record.genome_coverage >= MIN_RUN_COVERAGE
            if run in run_partition:
                raise ValueError(
                    f"Run {run} appears in partitions {run_partition[run]} and {label}"
                )
            run_partition[run] = label
            if record.study in study_partition:
                raise ValueError(
                    f"Study {record.study} appears in partitions "
                    f"{study_partition[record.study]} and {label}"
                )
            study_partition[record.study] = label
            if usable and run not in windows:
                raise ValueError(
                    f"Usable run {run} in partition {label} has no window table"
                )


def _read_gff_genes(path: Path) -> dict[str, list[tuple[int, int, str]]]:
    genes: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    with path.open(encoding="utf-8") as source:
        for line in source:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attrs = dict(
                item.split("=", 1) for item in fields[8].split(";") if "=" in item
            )
            name = attrs.get("gene") or attrs.get("Name")
            if name:
                genes[fields[0]].append((int(fields[3]) - 1, int(fields[4]), name))
    return genes


def _write_atlas_windows(
    path: Path,
    rows: list[WindowRow],
) -> None:
    with gzip.open(path, "wt", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(WINDOW_COLUMNS)
        for row in rows:
            writer.writerow(
                [
                    row.run,
                    row.study,
                    row.contig,
                    row.start,
                    row.end,
                    row.covered_bp,
                    row.het,
                    row.hom,
                    row.loh,
                ]
            )


def _write_qc(path: Path, records: list[QcRecord]) -> None:
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(["run", "study", "genome_coverage"])
        for record in sorted(records, key=lambda item: item.run):
            writer.writerow([record.run, record.study, record.genome_coverage])


def _usable_rows(
    windows: dict[str, list[WindowRow]],
) -> list[WindowRow]:
    rows = []
    for run in sorted(windows):
        rows.extend(windows[run])
    return rows


def _aggregate(
    rows: list[WindowRow],
    genes: dict[str, list[tuple[int, int, str]]],
    *,
    min_runs: int,
) -> list[dict[str, object]]:
    counts: dict[Window, list[int]] = defaultdict(lambda: [0, 0, 0])
    for row in rows:
        window = (row.contig, row.start, row.end)
        counts[window][0] += 1
        counts[window][1] += row.loh
        counts[window][2] += row.het

    recurrent = []
    for (contig, start, end), (n_runs, n_loh, n_het) in counts.items():
        if n_runs < min_runs:
            continue
        names = [
            name
            for gene_start, gene_end, name in genes.get(contig, [])
            if gene_start < end and gene_end > start
        ]
        recurrent.append(
            {
                "contig": contig,
                "start": start,
                "end": end,
                "n_runs": n_runs,
                "n_loh": n_loh,
                "n_het_runs": n_runs - n_loh,
                "loh_rate": n_loh / n_runs,
                "het_per_kb": n_het / n_runs / ((end - start) / 1000),
                "genes": ",".join(names),
                "resistance": int(
                    any(name.upper() in RESISTANCE_GENES for name in names)
                ),
            }
        )
    recurrent.sort(
        key=lambda row: (-row["loh_rate"], -row["n_loh"], row["contig"], row["start"])
    )
    return recurrent


def _md_table(items: list[dict[str, object]], limit: int) -> str:
    lines = [
        "| contig | start | end | runs | LOH | het runs | rate | het/kb | genes |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for row in items[:limit]:
        lines.append(
            f"| {row['contig']} | {row['start']} | {row['end']} | {row['n_runs']} | "
            f"{row['n_loh']} | {row['n_het_runs']} | {row['loh_rate']:.0%} | "
            f"{row['het_per_kb']:.1f} | {row['genes'] or '-'} |"
        )
    return "\n".join(lines)


def _summary(
    partitions: dict[str, tuple[dict[str, QcRecord], dict[str, list[WindowRow]]]],
    combined_windows: list[WindowRow],
    recurrent: list[dict[str, object]],
) -> str:
    lines = ["# Merged LOH-prone atlas", ""]
    total_runs = sum(len(qc) for qc, _ in partitions.values())
    total_usable = sum(
        sum(record.genome_coverage >= MIN_RUN_COVERAGE for record in qc.values())
        for qc, _ in partitions.values()
    )
    lines.append(
        f"- Runs: {total_runs} logged, {total_usable} usable at "
        f">= {MIN_RUN_COVERAGE:.0%} genome coverage"
    )
    for label in sorted(partitions):
        qc, windows = partitions[label]
        usable = sorted(
            run
            for run, record in qc.items()
            if record.genome_coverage >= MIN_RUN_COVERAGE
        )
        excluded = sorted(set(qc) - set(usable))
        lines.append(
            f"- Partition {label}: {len(qc)} runs logged, {len(usable)} usable, "
            f"{len(excluded)} excluded"
            + (f" ({', '.join(excluded)})" if excluded else "")
        )
    rates = [float(row["loh_rate"]) for row in recurrent]
    lines.extend(
        [
            f"- Merged window rows: {len(combined_windows):,}",
            f"- Recurrent windows (n_runs >= {MIN_MERGED_RUNS}): {len(recurrent):,}",
            (
                f"- Median LOH rate among recurrent windows: "
                f"{statistics.median(rates) if rates else 0:.1%}"
            ),
            (
                f"- Windows at >= 90% LOH: "
                f"{sum(float(row['loh_rate']) >= 0.9 for row in recurrent):,}"
            ),
            (
                f"- Recurrent windows overlapping panel genes: "
                f"{sum(bool(row['resistance']) for row in recurrent):,}"
            ),
            "",
            "## Top recurrent windows",
            "",
            _md_table(recurrent, 20),
            "",
        ]
    )
    return "\n".join(lines)


def merge(
    specs: list[tuple[str, Path]],
    out_dir: Path,
    *,
    gff: Path | None,
    min_runs: int = MIN_MERGED_RUNS,
) -> dict[str, object]:
    partitions = _load_partitions(specs)
    _validate_partitions(partitions)
    genes = _read_gff_genes(gff) if gff is not None else {}

    out_dir.mkdir(parents=True, exist_ok=True)
    combined_rows: list[WindowRow] = []
    for label in sorted(partitions):
        qc, windows = partitions[label]
        usable = sorted(
            run
            for run, record in qc.items()
            if record.genome_coverage >= MIN_RUN_COVERAGE
        )
        rows = []
        for run in usable:
            rows.extend(windows[run])
        _write_atlas_windows(out_dir / f"atlas_{label}.windows.tsv.gz", rows)
        _write_qc(out_dir / f"run_qc_{label}.tsv", list(qc.values()))
        combined_rows.extend(rows)

    recurrent = _aggregate(combined_rows, genes, min_runs=min_runs)
    _write_atlas_windows(out_dir / "atlas_windows.tsv.gz", combined_rows)
    with (out_dir / "atlas_recurrent_windows.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as output:
        fields = [
            "contig",
            "start",
            "end",
            "n_runs",
            "n_loh",
            "n_het_runs",
            "loh_rate",
            "het_per_kb",
            "genes",
            "resistance",
        ]
        writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(recurrent)
    summary = _summary(partitions, combined_rows, recurrent)
    (out_dir / "atlas_summary.md").write_text(summary, encoding="utf-8")
    return {
        "partitions": {
            label: {
                "logged": len(qc),
                "usable": sum(
                    record.genome_coverage >= MIN_RUN_COVERAGE for record in qc.values()
                ),
            }
            for label, (qc, _) in sorted(partitions.items())
        },
        "window_rows": len(combined_rows),
        "recurrent_windows": len(recurrent),
        "panel_windows": sum(bool(row["resistance"]) for row in recurrent),
        "summary": summary,
    }


def _parse_spec(value: str) -> tuple[str, Path]:
    label, sep, directory = value.partition("=")
    if not sep or not label or not directory:
        raise argparse.ArgumentTypeError(f"expected LABEL=DIR, got {value!r}")
    return label, Path(directory)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--partition",
        action="append",
        type=_parse_spec,
        default=[],
        metavar="LABEL=DIR",
        help="Kernel output directory; repeat to add continuation directories.",
    )
    parser.add_argument("--gff", type=Path, help="SC5314 GFF for gene annotation.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        required=True,
        help="Directory for the merged and per-partition outputs.",
    )
    parser.add_argument("--min-runs", type=int, default=MIN_MERGED_RUNS)
    args = parser.parse_args()

    result = merge(args.partition, args.out_dir, gff=args.gff, min_runs=args.min_runs)
    print(result["summary"])
    print(f"wrote merged outputs to {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

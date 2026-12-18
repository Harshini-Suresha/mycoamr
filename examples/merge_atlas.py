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
# A window counts as LOH-prone only if the runs that DID retain heterozygosity
# there show a normal density of it. row.loh is set when a run has no
# heterozygous call in the window, so a window where reads cannot be uniquely
# placed -- the rDNA repeat array on ChrR, say -- scores a high LOH rate while
# measuring nothing. The depth-based coverage rule cannot catch it: reads pile
# up in a repeat array, so the window passes depth while its genotypes are
# unusable. Depth and mappability are distinct properties and only the first
# was tested.
#
# Requiring a floor on the NUMBER of heterozygous runs does not work, and was
# tried first: the rDNA windows have 5 to 24 heterozygous runs each, so a
# floor of 2 withheld none of them. What separates them is the DENSITY of
# heterozygosity in those runs. Measured on the 1,432 recurrent windows:
#
#   all 11 windows at >= 70% LOH   max 0.174 het/kb among het-retaining runs
#   every other window             median 5.55, 5th percentile 2.19
#
# a ~12x gap between the worst artefact and the 5th percentile of the rest.
# The threshold below sits ~3x above the artefacts and ~4x under that
# percentile. It is an empirical QC cut chosen after seeing which windows it
# excludes -- see Deviations in ANALYSIS_PLAN.md -- not a pre-registered one.
MIN_HET_DENSITY_IN_HET_RUNS = 0.5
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
        # Continuation kernels are assigned from the uncertain tail of the
        # previous session, so a run can legitimately appear in two
        # directories of one partition (atlas C/C2 share four runs; D/D2
        # share fifteen). The pipeline is deterministic (fixed subsample
        # stream), so an exact re-run yields the same QC record and window
        # rows: skip those, and still reject a duplicate that differs.
        duplicates: set[str] = set()
        for record in _read_qc(directory / "run_qc.tsv"):
            existing_qc = qc[label].get(record.run)
            if existing_qc is not None:
                if existing_qc != record:
                    raise ValueError(f"Duplicate QC run {record.run} in partition {label}")
                duplicates.add(record.run)
                continue
            qc[label][record.run] = record
        for path in sorted((directory / "windows").glob("*.windows.tsv")):
            by_run: dict[str, list[WindowRow]] = {}
            for row in _read_windows(path):
                by_run.setdefault(row.run, []).append(row)
            for run, rows in by_run.items():
                if run not in qc[label]:
                    raise ValueError(
                        f"Window table {path.name} has run {run} "
                        f"missing from {directory / 'run_qc.tsv'}"
                    )
                existing = qc[label][run]
                for row in rows:
                    if row.study != existing.study:
                        raise ValueError(
                            f"{path.name}: study {row.study} does not match "
                            f"QC study {existing.study}"
                        )
                if run in duplicates and windows[label].get(run) is not None:
                    if rows != windows[label][run]:
                        raise ValueError(
                            f"Duplicate window table {path.name} in partition {label} differs"
                        )
                    continue
                windows[label].setdefault(run, []).extend(rows)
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


def _rate(row: dict[str, object], key: str) -> float:
    """Read a numeric field off a window row.

    The rows are dict[str, object] because they mix strings and numbers, so
    every arithmetic use needs narrowing. Raising here rather than coercing
    means a field that silently stops being numeric fails loudly: the atlas
    already lost a day to `float(r.get("rate", "0") or 0)` returning 0.0 for
    a column actually named `loh_rate`, which reported 0 windows above a
    threshold that 94% of them passed.
    """
    value = row[key]
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError(f"{key} is not numeric: {value!r}")
    return float(value)


def _aggregate(
    rows: list[WindowRow],
    genes: dict[str, list[tuple[int, int, str]]],
    *,
    min_runs: int,
    min_het_density: float = MIN_HET_DENSITY_IN_HET_RUNS,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    counts: dict[Window, list[int]] = defaultdict(lambda: [0, 0, 0])
    for row in rows:
        window = (row.contig, row.start, row.end)
        counts[window][0] += 1
        counts[window][1] += row.loh
        counts[window][2] += row.het

    recurrent: list[dict[str, object]] = []
    suspect: list[dict[str, object]] = []
    for (contig, start, end), (n_runs, n_loh, n_het) in counts.items():
        if n_runs < min_runs:
            continue
        names = [
            name
            for gene_start, gene_end, name in genes.get(contig, [])
            if gene_start < end and gene_end > start
        ]
        entry: dict[str, object] = {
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
        # Separated, not silently dropped: a window whose heterozygosity is
        # ~100x depleted even where it survives is a mappability problem to
        # report, not a finding to rank.
        n_het_runs = n_runs - n_loh
        kb = (end - start) / 1000
        density = (n_het / n_het_runs / kb) if n_het_runs and kb else 0.0
        entry["het_per_kb_in_het_runs"] = density
        if n_het_runs == 0 or density < min_het_density:
            suspect.append(entry)
        else:
            recurrent.append(entry)
    for bucket in (recurrent, suspect):
        bucket.sort(key=lambda r: (-_rate(r, "loh_rate"), -_rate(r, "n_loh"),
                                   str(r["contig"]), _rate(r, "start")))
    return recurrent, suspect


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
    suspect: list[dict[str, object]] | None = None,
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
    rates = [_rate(row, "loh_rate") for row in recurrent]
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
                f"{sum(_rate(row, 'loh_rate') >= 0.9 for row in recurrent):,}"
            ),
            (
                f"- Recurrent windows overlapping panel genes: "
                f"{sum(bool(row['resistance']) for row in recurrent):,}"
            ),
            "",
            (
                f"- Windows withheld as mappability-suspect "
                f"(< {MIN_HET_DENSITY_IN_HET_RUNS} het/kb among the runs that "
                f"retained heterozygosity): {len(suspect or []):,}"
            ),
            "## Top recurrent windows",
            "",
            _md_table(recurrent, 20),
            "",
            "## Windows withheld as mappability-suspect",
            "",
            (
                "Heterozygosity in these windows is roughly 100x depleted "
                "even in the runs that retained any, so its absence elsewhere "
                "is not evidence of a tract: a real tract leaves "
                "heterozygosity at normal density in non-carriers. They are "
                "listed here rather than dropped, and are excluded from every "
                "count above."
            ),
            "",
            _md_table(suspect or [], 20),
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

    recurrent, suspect = _aggregate(combined_rows, genes, min_runs=min_runs)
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
            "het_per_kb_in_het_runs",
            "genes",
            "resistance",
        ]
        writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(recurrent)
    with (out_dir / "atlas_mappability_suspect_windows.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as output:
        writer = csv.DictWriter(output, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(suspect)
    summary = _summary(partitions, combined_rows, recurrent, suspect)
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
        "mappability_suspect_windows": len(suspect),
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

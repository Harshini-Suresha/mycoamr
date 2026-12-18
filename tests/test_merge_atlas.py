import csv
import gzip
from pathlib import Path

import pytest

from examples.merge_atlas import merge


def _write_kernel_dir(
    directory: Path,
    runs: list[tuple[str, str, float]],
    windows: dict[str, list[tuple[str, int, int, int, int, int, int]]],
) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    win_dir = directory / "windows"
    win_dir.mkdir()
    with (directory / "run_qc.tsv").open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(["run", "study", "genome_coverage"])
        for run, study, coverage in runs:
            writer.writerow([run, study, coverage])
    for run, rows in windows.items():
        study = next(study for r, study, _ in runs if r == run)
        with (win_dir / f"{run}.windows.tsv").open(
            "w", encoding="utf-8", newline=""
        ) as output:
            writer = csv.writer(output, delimiter="\t")
            writer.writerow(
                [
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
            )
            for contig, start, end, covered, het, hom, loh in rows:
                writer.writerow(
                    [run, study, contig, start, end, covered, het, hom, loh]
                )
    return directory


def _read_gzip_rows(path: Path) -> list[dict[str, str]]:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def _write_gff(path: Path) -> Path:
    path.write_text(
        "##gff-version 3\n"
        "C1\tsrc\tgene\t1\t5000\t.\t+\t.\tID=g1;Name=ERG11\n"
        "C1\tsrc\tgene\t20000\t25000\t.\t+\t.\tID=g2;gene=OTHER\n",
        encoding="utf-8",
    )
    return path


def test_merge_combines_partitions_continuations_and_excludes_low_coverage(tmp_path):
    # het=50 over a 10 kb window is 5/kb, the observed genome-wide median, so
    # the runs that retain heterozygosity here retain it at a normal density
    # and the window is a genuine LOH candidate. The previous fixture used
    # het=0, i.e. a window with no heterozygosity in ANY run, and asserted it
    # counted as recurrent -- which is the mappability artefact this merge now
    # withholds. See test_merge_withholds_mappability_suspect_windows.
    w1 = ("C1", 0, 10_000, 9_000, 50, 5, 0)
    w1_loh = ("C1", 0, 10_000, 9_000, 0, 0, 1)
    w2 = ("C1", 10_000, 20_000, 9_000, 4, 0, 0)
    part_a1 = _write_kernel_dir(
        tmp_path / "a1",
        [("A1", "S1", 1.0), ("A2", "S2", 0.95), ("A3", "S3", 0.50)],
        {"A1": [w1_loh], "A2": [w1_loh], "A3": [w1_loh]},
    )
    part_a2 = _write_kernel_dir(
        tmp_path / "a2",
        [("A4", "S4", 0.99)],
        {"A4": [w1_loh, w2]},
    )
    part_b1 = _write_kernel_dir(
        tmp_path / "b1",
        [
            ("B1", "S5", 0.99),
            ("B2", "S6", 0.99),
            ("B3", "S7", 0.99),
            ("B4", "S8", 0.99),
            ("B5", "S9", 0.99),
        ],
        {"B1": [w1_loh], "B2": [w1], "B3": [w1], "B4": [w1, w2], "B5": [w1]},
    )
    out = tmp_path / "out"

    result = merge(
        [("A", part_a1), ("A", part_a2), ("B", part_b1)],
        out,
        gff=_write_gff(tmp_path / "calb.gff"),
    )

    assert result["partitions"] == {
        "A": {"logged": 4, "usable": 3},
        "B": {"logged": 5, "usable": 5},
    }
    assert result["window_rows"] == 10
    assert result["recurrent_windows"] == 1
    assert result["panel_windows"] == 1

    combined = _read_gzip_rows(out / "atlas_windows.tsv.gz")
    assert sorted({row["run"] for row in combined}) == [
        "A1",
        "A2",
        "A4",
        "B1",
        "B2",
        "B3",
        "B4",
        "B5",
    ]
    assert not any(row["run"] == "A3" for row in combined)

    part_a = _read_gzip_rows(out / "atlas_A.windows.tsv.gz")
    assert sorted({row["run"] for row in part_a}) == ["A1", "A2", "A4"]
    with (out / "run_qc_A.tsv").open(encoding="utf-8", newline="") as source:
        qc_rows = list(csv.DictReader(source, delimiter="\t"))
    assert sorted(row["run"] for row in qc_rows) == ["A1", "A2", "A3", "A4"]

    with (out / "atlas_recurrent_windows.tsv").open(
        encoding="utf-8", newline=""
    ) as source:
        recurrent = list(csv.DictReader(source, delimiter="\t"))
    assert len(recurrent) == 1
    row = recurrent[0]
    assert row["contig"] == "C1"
    assert row["n_runs"] == "8"
    assert row["n_loh"] == "4"
    assert row["n_het_runs"] == "4"
    assert row["loh_rate"] == "0.5"
    assert row["genes"] == "ERG11"
    assert row["resistance"] == "1"


def test_merge_dedupes_identical_duplicate_run_across_directories(tmp_path):
    # Continuation kernels overlap the previous session's tail by design
    # (e.g. atlas C/C2 share four runs); an exact re-run is counted once.
    w = ("C1", 0, 10_000, 9_000, 0, 0, 1)
    one = _write_kernel_dir(tmp_path / "one", [("R1", "S1", 1.0)], {"R1": [w]})
    two = _write_kernel_dir(tmp_path / "two", [("R1", "S1", 1.0)], {"R1": [w]})
    merge([("A", one), ("A", two)], tmp_path / "out", gff=None)
    rows = _read_gzip_rows(tmp_path / "out" / "atlas_A.windows.tsv.gz")
    assert [row["run"] for row in rows] == ["R1"]


def test_merge_rejects_differing_duplicate_run_across_directories(tmp_path):
    w = ("C1", 0, 10_000, 9_000, 0, 0, 1)
    one = _write_kernel_dir(tmp_path / "one", [("R1", "S1", 1.0)], {"R1": [w]})
    two = _write_kernel_dir(tmp_path / "two", [("R1", "S1", 0.95)], {"R1": [w]})
    with pytest.raises(ValueError, match="Duplicate QC run R1"):
        merge([("A", one), ("A", two)], tmp_path / "out", gff=None)


def test_merge_rejects_usable_run_without_windows(tmp_path):
    directory = _write_kernel_dir(tmp_path / "k", [("R1", "S1", 0.95)], {})
    with pytest.raises(ValueError, match=r"Usable run R1.*has no window table"):
        merge([("A", directory)], tmp_path / "out", gff=None)


def test_merge_rejects_window_table_missing_from_qc(tmp_path):
    directory = _write_kernel_dir(tmp_path / "k", [("R1", "S1", 1.0)], {"R1": []})
    with (directory / "windows" / "R2.windows.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(
            ["run", "study", "contig", "start", "end", "covered_bp", "het", "hom", "loh"]
        )
        writer.writerow(["R2", "S2", "C1", 0, 10_000, 9_000, 0, 0, 1])
    with pytest.raises(ValueError, match="run R2 missing from"):
        merge([("A", directory)], tmp_path / "out", gff=None)


def test_merge_withholds_mappability_suspect_windows(tmp_path):
    """A window whose heterozygosity is depleted even where it survives.

    This is the rDNA repeat-array signature: reads are not uniquely placeable,
    so genotypes are unusable, yet read depth is fine and the depth-based
    coverage rule passes the window. Counting absent heterozygosity as LOH
    made such windows the atlas's top hits -- all nine at >= 70% LOH sat on
    the ChrR rDNA arm. A real tract leaves heterozygosity at normal density in
    the isolates that did not lose it, so density among the het-retaining runs
    is what separates the two.
    """
    # 1 het call across a 10 kb window = 0.1/kb, ~50x under the 5/kb median.
    thin = ("C1", 0, 10_000, 9_000, 1, 0, 0)
    thin_loh = ("C1", 0, 10_000, 9_000, 0, 0, 1)
    directory = _write_kernel_dir(
        tmp_path / "k",
        [(f"R{i}", f"S{i}", 0.99) for i in range(1, 7)],
        {
            "R1": [thin_loh],
            "R2": [thin_loh],
            "R3": [thin_loh],
            "R4": [thin],
            "R5": [thin],
            "R6": [thin],
        },
    )
    out = tmp_path / "out"
    result = merge([("A", directory)], out, gff=_write_gff(tmp_path / "calb.gff"))

    # Withheld from the headline counts...
    assert result["recurrent_windows"] == 0
    assert result["mappability_suspect_windows"] == 1

    # ...but reported, not silently dropped.
    with (out / "atlas_mappability_suspect_windows.tsv").open(
        encoding="utf-8", newline=""
    ) as source:
        suspect = list(csv.DictReader(source, delimiter="\t"))
    assert len(suspect) == 1
    assert suspect[0]["contig"] == "C1"
    assert suspect[0]["n_runs"] == "6"
    assert suspect[0]["n_loh"] == "3"
    assert float(suspect[0]["het_per_kb_in_het_runs"]) == pytest.approx(0.1)
    assert "mappability-suspect" in (out / "atlas_summary.md").read_text()


def test_merge_keeps_a_window_whose_het_runs_have_normal_density(tmp_path):
    """The mirror case: same LOH rate, normal heterozygosity, so it is kept.

    Guards against the withholding rule being so broad it removes real tracts.
    """
    dense = ("C1", 0, 10_000, 9_000, 50, 0, 0)
    dense_loh = ("C1", 0, 10_000, 9_000, 0, 0, 1)
    directory = _write_kernel_dir(
        tmp_path / "k",
        [(f"R{i}", f"S{i}", 0.99) for i in range(1, 7)],
        {
            "R1": [dense_loh],
            "R2": [dense_loh],
            "R3": [dense_loh],
            "R4": [dense],
            "R5": [dense],
            "R6": [dense],
        },
    )
    out = tmp_path / "out"
    result = merge([("A", directory)], out, gff=_write_gff(tmp_path / "calb.gff"))
    assert result["recurrent_windows"] == 1
    assert result["mappability_suspect_windows"] == 0

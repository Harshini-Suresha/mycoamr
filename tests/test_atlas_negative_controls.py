import csv
import gzip
from pathlib import Path

import pytest

from examples.atlas_negative_controls import (
    _holm,
    label_permutation_null,
    panel_enrichment,
    polymorphic,
    read_panel_intervals,
    read_per_run,
    run,
)


def _atlas_row(run_id: str, window: tuple[str, int, int], loh: bool) -> list[str]:
    return [
        run_id,
        "study",
        window[0],
        str(window[1]),
        str(window[2]),
        "10000",
        "0" if loh else "10",
        "10" if loh else "0",
        "1" if loh else "0",
    ]


def _write_atlas(path: Path, rows: list[list[str]], *, compress: bool = False) -> None:
    opener = gzip.open if compress else open
    with opener(path, "wt", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(
            ["run", "study", "contig", "start", "end", "covered_bp", "het", "hom", "loh"]
        )
        writer.writerows(rows)


def _gff_line(contig: str, start: int, end: int, attributes: str) -> str:
    return f"{contig}\tRefSeq\tgene\t{start}\t{end}\t.\t+\t.\t{attributes}"


def test_polymorphic_rule() -> None:
    assert polymorphic(4, 2, 2)
    assert not polymorphic(3, 2, 1)  # only one non-LOH run
    assert not polymorphic(2, 2, 0)  # too few assessed runs
    assert not polymorphic(4, 1, 3)


def test_label_permutation_is_deterministic_and_preserves_burden() -> None:
    runs = [f"r{index}" for index in range(6)]
    windows = {("chr", 0, 10): 0, ("chr", 10, 20): 1, ("chr", 20, 30): 2}
    per_run = {}
    for index, run_id in enumerate(runs):
        per_run[run_id] = {
            ("chr", 0, 10): index < 3,
            ("chr", 10, 20): index >= 3,
            ("chr", 20, 30): False,
        }
    observed = 2
    first = label_permutation_null(
        per_run, windows, observed, permutations=50, seed=7
    )
    second = label_permutation_null(
        per_run, windows, observed, permutations=50, seed=7
    )
    assert first == second
    assert 0.0 < first["p"] <= 1.0
    assert first["p"] <= 2 * first["p_lower"]
    assert first["p"] <= 2 * first["p_upper"]
    assert first["null_min"] <= first["null_mean"] <= first["null_max"]
    assert first["observed"] == observed


def test_panel_intervals_resolve_reference_synonyms(tmp_path: Path) -> None:
    gff = tmp_path / "test.gff"
    gff.write_text(
        "##gff-version 3\n"
        + _gff_line(
            "chr",
            101,
            200,
            "ID=gene-1;Name=GSC1;gene=GSC1;gbkey=Gene",
        )
        + "\n"
        + _gff_line(
            "chr",
            301,
            400,
            "ID=gene-2;Name=ERG11;gene=ERG11;gbkey=Gene",
        )
        + "\n"
        + _gff_line(
            "chr",
            501,
            600,
            "ID=gene-3;Name=CTA2;gene=CTA2;gbkey=Gene",
        )
        + "\n",
        encoding="utf-8",
    )
    intervals, found = read_panel_intervals(gff, frozenset({"FKS1", "ERG11"}))
    assert found == ["ERG11", "FKS1"]
    assert sorted(gene for _, _, gene in intervals["chr"]) == ["ERG11", "FKS1"]


def test_panel_enrichment_matches_same_chromosome_and_run_count() -> None:
    windows = [("chr", index * 10, index * 10 + 10) for index in range(6)]
    per_run = {}
    for run_index in range(6):
        per_run[f"r{run_index}"] = {
            window: window == windows[0] for window in windows
        }
    intervals = {"chr": [(1, 10, "FKS1")]}
    result = panel_enrichment(per_run, intervals, permutations=20, seed=3)
    assert result["panel_windows"] == 1
    assert result["matching"] == {
        "exact": 1,
        "adjacent_runs": 0,
        "same_contig": 0,
        "skipped": 0,
    }
    assert result["panel_loh_rate"] == 1.0
    assert result["non_panel_loh_rate"] == 0.0
    assert result["observed_rate_delta"] == 1.0
    assert result["p_rate_delta"] <= 0.1
    assert result["panel_polymorphic_windows"] == 0


def test_holm_adjustment() -> None:
    assert _holm([0.01, 0.04]) == [0.02, 0.04]
    assert _holm([0.04, 0.01]) == [0.04, 0.02]
    assert _holm([0.5]) == [0.5]


def test_run_reads_gzip_and_hashes_inputs(tmp_path: Path) -> None:
    atlas = tmp_path / "atlas.tsv.gz"
    rows = [
        _atlas_row(f"r{index}", ("chr", 0, 10), index < 3)
        for index in range(6)
    ]
    rows += [
        _atlas_row(f"r{index}", ("chr", 10, 20), index >= 3)
        for index in range(6)
    ]
    _write_atlas(atlas, rows, compress=True)
    gff = tmp_path / "test.gff"
    gff.write_text(
        _gff_line("chr", 1, 10, "ID=gene-1;Name=ERG11;gene=ERG11") + "\n",
        encoding="utf-8",
    )
    report = run(atlas, gff, permutations=20, seed=11, protocol_path=None)
    assert report["inputs"]["atlas_sha256"]
    assert report["window_universe"] == {
        "runs": 6,
        "windows": 2,
        "polymorphic_windows": 2,
    }
    assert report["recurrence_permutation"]["permutations"] == 20
    assert report["panel_enrichment"]["panel_windows"] == 1


def test_read_per_run_rejects_duplicates(tmp_path: Path) -> None:
    atlas = tmp_path / "atlas.tsv"
    rows = [
        _atlas_row("r1", ("chr", 0, 10), True),
        _atlas_row("r1", ("chr", 0, 10), False),
    ]
    _write_atlas(atlas, rows)
    with pytest.raises(ValueError, match="duplicate window"):
        read_per_run(atlas)

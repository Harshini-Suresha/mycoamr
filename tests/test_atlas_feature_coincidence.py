import csv
from pathlib import Path

from examples.atlas_feature_coincidence import (
    _spearman,
    coincidence_tests,
    contig_end_distances,
    contig_end_intervals,
    contig_summary,
    covariate_association,
    covariate_strata,
    distance_bands,
    distance_summary,
    fasta_covariates,
    joint_strata,
    leave_one_contig_out,
    leave_one_instance_out_burden,
    loh_modes,
    loh_tracts,
    per_instance_summary,
    per_run_burden,
    read_contig_lengths,
    read_feature_intervals,
    read_suspect_windows,
    read_terminal_ends,
    read_window_sites,
    run,
    telomere_decay,
    union_mask,
    window_class_masks,
)
from examples.atlas_negative_controls import read_per_run, window_counts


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


def _write_atlas(path: Path, rows: list[list[str]]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t")
        writer.writerow(
            ["run", "study", "contig", "start", "end", "covered_bp", "het", "hom", "loh"]
        )
        writer.writerows(rows)


def _gff_line(contig: str, feature: str, start: int, end: int, note: str) -> str:
    return (
        f"{contig}\tRefSeq\t{feature}\t{start}\t{end}\t.\t+\t.\t"
        f"ID=id-{contig}:{start}..{end};Note={note}\n"
    )


def _masks(windows, intervals):
    return window_class_masks(windows, intervals)


def _fixture_atlas(tmp_path: Path) -> Path:
    windows = [
        ("chr1", 0, 10_000),
        ("chr1", 10_000, 20_000),
        ("chr1", 20_000, 30_000),
        ("chr1", 30_000, 40_000),
    ]
    rows: list[list[str]] = []
    for index in range(8):
        run_id = f"r{index}"
        for position, window in enumerate(windows):
            # Window 1 is LOH in half the runs and heterozygous in the rest:
            # polymorphic. Window 2 is LOH everywhere, window 0 never.
            loh = index < 4 if position == 1 else position == 2
            rows.append(_atlas_row(run_id, window, loh))
    path = tmp_path / "atlas.tsv"
    _write_atlas(path, rows)
    return path


def _fixture_gff(tmp_path: Path) -> Path:
    path = tmp_path / "ref.gff"
    path.write_text(
        "##gff-version 3\n"
        + _gff_line("chr1", "centromere", 15_001, 16_000, "(CEN1) Centromere%3B")
        + _gff_line("chr1", "repeat_region", 18_001, 25_000, "(MRS-1) MRS%3B")
        + _gff_line("chr1", "repeat_region", 19_001, 20_000, "(RPS-1) RPS%3B")
        + _gff_line("chr1", "long_terminal_repeat", 31_001, 31_500, "(alpha-1) LTR%3B"),
        encoding="utf-8",
    )
    return path


def _fixture_fasta(tmp_path: Path) -> Path:
    path = tmp_path / "ref.fa"
    path.write_text(
        ">chr1\n" + "ACGT" * 10_000 + "\n",
        encoding="utf-8",
    )
    return path


def test_feature_intervals_merge_nested_spans_and_keep_names(tmp_path: Path) -> None:
    intervals = read_feature_intervals(_fixture_gff(tmp_path))
    mrs = intervals["major_repeat_sequence"]["chr1"]
    assert len(mrs) == 1
    assert (mrs[0]["start"], mrs[0]["end"]) == (18_000, 25_000)
    assert mrs[0]["names"] == ["MRS-1", "RPS-1"]
    assert intervals["centromere"]["chr1"][0]["names"] == ["CEN1"]
    assert "ltr" in intervals and "mge" not in intervals


def test_window_masks_overlap_and_distance(tmp_path: Path) -> None:
    windows = [("chr1", 0, 10_000), ("chr1", 10_000, 20_000), ("chr1", 40_000, 50_000)]
    intervals = read_feature_intervals(_fixture_gff(tmp_path))
    masks = _masks(windows, intervals)
    fraction, distance = masks["major_repeat_sequence"][("chr1", 10_000, 20_000)]
    assert fraction == 2_000 / 10_000
    assert distance == 0
    fraction, distance = masks["major_repeat_sequence"][("chr1", 40_000, 50_000)]
    assert fraction == 0.0
    assert distance == 15_000
    assert masks["centromere"][("chr1", 10_000, 20_000)][1] == 0


def test_rotation_null_preserves_contig_expectation(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    counts = window_counts(per_run)
    universe = sorted(windows)
    intervals = read_feature_intervals(_fixture_gff(tmp_path))
    masks = _masks(universe, intervals)
    result = coincidence_tests(
        counts, universe, masks, permutations=300, seed=11
    )
    for entry in result.values():
        coincidence = entry["coincidence"]
        # A within-contig rotation is a permutation of labels, so the null
        # mean must equal the analytic contig-preserving expectation.
        assert abs(
            coincidence["null_mean"] - coincidence["expected_contig_preserving"]
        ) < 0.15  # sample mean of 300 rotations, not the exact expectation
        assert 0.0 <= coincidence["p"] <= 1.0
        assert coincidence["p_holm"] >= coincidence["p"] - 1e-12
        assert 0.0 <= entry["loh_burden"]["p"] <= 1.0
    again = coincidence_tests(counts, universe, masks, permutations=300, seed=11)
    assert again == result


def test_fasta_covariates_gc_and_mappability(tmp_path: Path) -> None:
    fasta = _fixture_fasta(tmp_path)
    windows = [("chr1", 0, 1_000)]
    gc, kmer = fasta_covariates(fasta, windows)
    assert gc[windows[0]] == 0.5
    # The sequence is a perfect 4-mer repeat: no 20-mer is unique.
    assert kmer[windows[0]] == 0.0


def test_distance_summary_and_contig_summary(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    counts = window_counts(per_run)
    universe = sorted(windows)
    masks = _masks(universe, read_feature_intervals(_fixture_gff(tmp_path)))
    distances = distance_summary(counts, universe, masks)
    assert distances["major_repeat_sequence"]["polymorphic"]["median"] == 0
    assert distances["major_repeat_sequence"]["other"]["windows"] == 3
    summary = contig_summary(counts, universe, masks)
    assert summary["chr1"]["windows"] == 4
    assert summary["chr1"]["polymorphic"] == 1
    assert summary["chr1"]["major_repeat_sequence_windows"] == 2


def test_run_writes_report_without_fasta(tmp_path: Path) -> None:
    report = run(
        _fixture_atlas(tmp_path),
        _fixture_gff(tmp_path),
        permutations=50,
        seed=3,
    )
    assert report["window_universe"] == {
        "runs": 8,
        "windows": 4,
        "polymorphic_windows": 1,
    }
    assert "fasta" not in report["inputs"]
    assert report["covariates"] is None
    assert set(report["coincidence"]) == {
        "any_annotated_feature",
        "centromere",
        "ltr",
        "major_repeat_sequence",
    }


def test_spearman_handles_ties_and_constants() -> None:
    assert _spearman([1.0, 2.0, 3.0, 4.0], [1.0, 2.0, 3.0, 4.0]) == 1.0
    assert _spearman([1.0, 2.0, 3.0, 4.0], [4.0, 3.0, 2.0, 1.0]) == -1.0
    assert _spearman([1.0, 1.0, 1.0], [1.0, 2.0, 3.0]) == 0.0
    tied = _spearman([1.0, 1.0, 2.0, 3.0], [1.0, 2.0, 3.0, 4.0])
    assert 0.0 < tied < 1.0


def test_covariate_strata_use_terciles_and_flag_missing() -> None:
    windows = [(("chr", index * 10, index * 10 + 10)) for index in range(6)]
    values = {window: float(index) for index, window in enumerate(windows)}
    values[windows[0]] = None
    strata = covariate_strata(values, windows)
    assert strata[windows[0]] == ("chr", -1)
    assert len({strata[w] for w in windows[1:]}) == 3
    assert strata[windows[1]] == ("chr", 0)
    assert strata[windows[-1]] == ("chr", 2)


def test_joint_strata_keep_contig_and_both_bins() -> None:
    first = {("chr", 0, 10): ("chr", 1)}
    second = {("chr", 0, 10): ("chr", 2)}
    assert joint_strata(first, second) == {("chr", 0, 10): ("chr", 1, 2)}


def test_matched_null_preserves_within_stratum_counts(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    counts = window_counts(per_run)
    universe = sorted(windows)
    masks = _masks(universe, read_feature_intervals(_fixture_gff(tmp_path)))
    strata = {window: (window[0],) for window in universe}
    result = coincidence_tests(
        counts, universe, masks, permutations=300, seed=11, strata=strata
    )
    for entry in result.values():
        coincidence = entry["coincidence"]
        assert abs(
            coincidence["null_mean"] - coincidence["expected_contig_preserving"]
        ) < 0.15


def test_covariate_association_detects_monotone_signal(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    counts = window_counts(per_run)
    universe = sorted(windows)
    rates = {w: counts[w].loh / counts[w].assessed for w in universe}
    summary = covariate_association(
        counts, universe, rates, permutations=200, seed=5
    )
    assert summary["observed"] == 1.0
    assert summary["windows_used"] == len(universe)
    # One contig means the identity rotation is always drawable, so the
    # two-sided p cannot reach 0.05 on this fixture; determinism and the
    # perfect observed rho are the properties under test.
    assert summary["p"] > 0.0
    assert (
        covariate_association(counts, universe, rates, permutations=200, seed=5)
        == summary
    )


def test_distance_bands_assign_by_distance(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    counts = window_counts(per_run)
    universe = sorted(windows)
    masks = _masks(universe, read_feature_intervals(_fixture_gff(tmp_path)))
    bands = distance_bands(counts, universe, masks)["major_repeat_sequence"]
    assert bands["overlap"]["windows"] == 2
    assert bands["1-10 kb"]["windows"] == 2
    assert bands["10-50 kb"]["windows"] == 0


def test_read_window_sites_sums_over_runs(tmp_path: Path) -> None:
    atlas = _fixture_atlas(tmp_path)
    sites = read_window_sites(atlas)
    window = ("chr1", 10_000, 20_000)
    assert sites[window]["runs"] == 8
    # Window 1 is LOH in half the runs and het in the other half.
    assert sites[window]["het_sites"] == 4 * 10
    assert sites[window]["covered_bp"] == 8 * 10_000


def test_union_mask_takes_max_fraction_and_min_distance(tmp_path: Path) -> None:
    windows = [("chr1", 0, 10_000), ("chr1", 10_000, 20_000)]
    masks = _masks(windows, read_feature_intervals(_fixture_gff(tmp_path)))
    union = union_mask(masks)
    for window in windows:
        assert union[window][0] == max(mask[window][0] for mask in masks.values())
    # Window 0 is 5 kb from the centromere but 8 kb from the MRS.
    assert union[("chr1", 0, 10_000)][1] == min(
        mask[("chr1", 0, 10_000)][1] for mask in masks.values()
    )


def test_contig_end_intervals_cover_both_ends(tmp_path: Path) -> None:
    ends = contig_end_intervals(_fixture_fasta(tmp_path), 10_000)
    assert ends["chr1"] == [(0, 10_000), (30_000, 40_000)]


def test_leave_one_contig_out_on_single_contig(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    counts = window_counts(per_run)
    universe = sorted(windows)
    masks = _masks(universe, read_feature_intervals(_fixture_gff(tmp_path)))
    jackknife = leave_one_contig_out(counts, universe, masks)
    assert set(jackknife) == {"centromere", "ltr", "major_repeat_sequence"}
    for entry in jackknife.values():
        # Dropping the only contig leaves nothing to compute a ratio from.
        assert entry["min"] is None
        assert entry["max"] is None


def test_per_instance_summary_counts_windows(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    counts = window_counts(per_run)
    universe = sorted(windows)
    intervals = read_feature_intervals(_fixture_gff(tmp_path))
    instances = per_instance_summary(intervals, counts, universe)
    mrs = instances["major_repeat_sequence"]
    assert len(mrs) == 1
    assert mrs[0]["windows"] == 2
    assert mrs[0]["polymorphic"] == 1


def test_weighted_coincidence_tracks_expected(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    counts = window_counts(per_run)
    universe = sorted(windows)
    masks = _masks(universe, read_feature_intervals(_fixture_gff(tmp_path)))
    result = coincidence_tests(counts, universe, masks, permutations=300, seed=11)
    for entry in result.values():
        weighted = entry["coincidence_weighted"]
        assert abs(weighted["null_mean"] - weighted["expected"]) < 0.15
        assert 0.0 <= weighted["p_holm"] <= 1.0


def test_joint_strata_accept_three_mappings() -> None:
    first = {("chr", 0, 10): ("chr", 1)}
    second = {("chr", 0, 10): ("chr", 2)}
    third = {("chr", 0, 10): ("chr", 3)}
    assert joint_strata(first, second, third) == {("chr", 0, 10): ("chr", 1, 2, 3)}


def test_read_suspect_windows(tmp_path: Path) -> None:
    path = tmp_path / "suspect.tsv"
    path.write_text(
        "contig\tstart\tend\tn_runs\nchr1\t0\t10000\t81\nchr1\t10000\t20000\t81\n",
        encoding="utf-8",
    )
    assert read_suspect_windows(path) == [
        ("chr1", 0, 10_000),
        ("chr1", 10_000, 20_000),
    ]


def test_contig_end_distances_and_decay(tmp_path: Path) -> None:
    lengths = read_contig_lengths(_fixture_fasta(tmp_path))
    assert lengths == {"chr1": 40_000}
    windows = [("chr1", 0, 10_000), ("chr1", 10_000, 20_000), ("chr1", 30_000, 40_000)]
    distances = contig_end_distances(windows, lengths)
    assert distances == {
        ("chr1", 0, 10_000): 0,
        ("chr1", 10_000, 20_000): 10_000,
        ("chr1", 30_000, 40_000): 0,
    }
    per_run, atlas_windows = read_per_run(_fixture_atlas(tmp_path))
    counts = window_counts(per_run)
    universe = sorted(atlas_windows)
    decay = telomere_decay(counts, universe, contig_end_distances(universe, lengths))
    assert decay["0-10 kb"]["windows"] == len(universe)


def test_per_run_burden_counts_runs(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    masks = _masks(sorted(windows), read_feature_intervals(_fixture_gff(tmp_path)))
    summary = per_run_burden(per_run, masks)
    assert set(summary) == {"centromere", "ltr", "major_repeat_sequence"}
    for entry in summary.values():
        assert entry["runs"] == 8
        assert 0.0 <= entry["fraction_positive"] <= 1.0


def test_burden_reports_shares(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    counts = window_counts(per_run)
    universe = sorted(windows)
    masks = _masks(universe, read_feature_intervals(_fixture_gff(tmp_path)))
    result = coincidence_tests(counts, universe, masks, permutations=50, seed=2)
    for entry in result.values():
        burden = entry["loh_burden"]
        assert burden["window_share"] is not None
        assert burden["loh_share"] is None or 0.0 <= burden["loh_share"] <= 1.0


def test_loh_modes_split_universal_and_mixed(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    counts = window_counts(per_run)
    universe = sorted(windows)
    masks = _masks(universe, read_feature_intervals(_fixture_gff(tmp_path)))
    modes = loh_modes(counts, masks, universe)
    mrs = modes["major_repeat_sequence"]
    # Window 1 is LOH in half the runs and het in half: mixed.
    # Window 2 is LOH in every run: universal.
    assert mrs["universal_loh_windows"] == 1
    assert mrs["mixed_loh_windows"] == 1
    assert mrs["loh_share_universal"] == 8 / 12


def test_loh_tracts_are_near_the_contig_end(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    tracts = loh_tracts(per_run, sorted(windows))
    # Four runs carry LOH from 10 kb (window 1) and merge into a 20-kb tract;
    # the other four start at 20 kb and carry a 10-kb tract.
    assert tracts["near_contig_end"]["tracts"] == 8
    assert tracts["near_contig_end"]["median_bp"] == 15_000
    assert tracts["near_contig_end"]["max_bp"] == 20_000
    assert tracts["interior"]["tracts"] == 0
    # No tract includes the first or last assessed window of the contig.
    assert tracts["terminal_anchored_near_end"]["tracts"] == 0
    assert tracts["anchored_share_of_near_loh_bp"] == 0


def test_leave_one_instance_out_burden(tmp_path: Path) -> None:
    per_run, windows = read_per_run(_fixture_atlas(tmp_path))
    counts = window_counts(per_run)
    universe = sorted(windows)
    intervals = read_feature_intervals(_fixture_gff(tmp_path))
    instances = per_instance_summary(intervals, counts, universe)
    entry = leave_one_instance_out_burden(
        counts, instances["major_repeat_sequence"]
    )
    assert entry["observed"] is not None
    # The only MRS instance covers all LOH windows, so omitting it leaves
    # nothing to compute a rate from.
    assert entry["min"] is None and entry["max"] is None


def test_terminal_ends_restrict_the_subtelomere_class(tmp_path: Path) -> None:
    fasta = _fixture_fasta(tmp_path)
    table = tmp_path / "ends.tsv"
    table.write_text(
        "scaffold\tside\tclass\nchr1\tleft\tterminal\nchr1\tright\tinterior\n",
        encoding="utf-8",
    )
    assert read_terminal_ends(table) == {"chr1": {"left"}}
    assert contig_end_intervals(fasta, 10_000) == {
        "chr1": [(0, 10_000), (30_000, 40_000)]
    }
    assert contig_end_intervals(fasta, 10_000, {"chr1": {"left"}}) == {
        "chr1": [(0, 10_000)]
    }

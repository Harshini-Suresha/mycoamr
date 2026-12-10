"""Tests for coverage, which settles a question a VCF cannot answer.

A window with no heterozygous calls is consistent with LOH, with no read
coverage, and with a homozygous deletion. On real data 98 of 272 LOH
candidates held no variants at all, so a third of the candidates were
ambiguous. Coverage is the missing input.
"""

import pytest

from mycoamr.variants import (
    from_bed,
    from_depth,
    iter_uncovered,
    merge_spans,
    total_covered,
)
from mycoamr.variants.coverage import DEFAULT_MIN_DEPTH, DEFAULT_MIN_FRACTION


def depth_lines(chrom, start, end, depth):
    return [f"{chrom}\t{p}\t{depth}" for p in range(start, end + 1)]


class TestMergeSpans:
    def test_adjacent_merge(self):
        assert merge_spans([(0, 10), (10, 20)]) == [(0, 20)]

    def test_overlapping_merge(self):
        assert merge_spans([(0, 15), (10, 20)]) == [(0, 20)]

    def test_disjoint_stay_separate(self):
        assert merge_spans([(0, 10), (30, 40)]) == [(0, 10), (30, 40)]

    def test_tolerance_bridges_a_small_gap(self):
        """One uncovered base must not split a region in two."""
        assert merge_spans([(0, 10), (12, 20)], tolerance=5) == [(0, 20)]

    def test_tolerance_does_not_bridge_a_large_gap(self):
        assert merge_spans([(0, 10), (100, 120)], tolerance=5) == [
            (0, 10), (100, 120)
        ]

    def test_unsorted_input(self):
        assert merge_spans([(30, 40), (0, 10)]) == [(0, 10), (30, 40)]

    def test_empty(self):
        assert merge_spans([]) == []

    def test_nested_span_absorbed(self):
        assert merge_spans([(0, 100), (10, 20)]) == [(0, 100)]


class TestFromDepth:
    def test_a_deep_window_is_covered(self):
        cov = from_depth(depth_lines("chr1", 1, 10_000, 30), 10_000)
        assert cov == {"chr1": [(0, 10_000)]}

    def test_a_shallow_window_is_not(self):
        cov = from_depth(depth_lines("chr1", 1, 10_000, 2), 10_000)
        assert cov == {}

    def test_a_window_absent_from_the_file_is_not_covered(self):
        """Which is the whole point: absence is not coverage."""
        lines = depth_lines("chr1", 1, 10_000, 30)
        cov = from_depth(lines, 10_000)
        assert not any(
            s <= 10_000 < e for s, e in cov.get("chr1", [])
        )

    def test_min_depth_is_respected(self):
        lines = depth_lines("chr1", 1, 10_000, 5)
        assert from_depth(lines, 10_000, min_depth=4) == {"chr1": [(0, 10_000)]}
        assert from_depth(lines, 10_000, min_depth=6) == {}

    def test_isolated_low_spots_do_not_disqualify(self):
        """Real alignments dip inside perfectly usable regions."""
        lines = depth_lines("chr1", 1, 9_000, 30) + depth_lines(
            "chr1", 9_001, 10_000, 1
        )
        cov = from_depth(lines, 10_000, min_fraction=0.8)
        assert cov == {"chr1": [(0, 10_000)]}

    def test_a_half_missing_window_fails(self):
        """It must not pass on the strength of the half that is present."""
        lines = depth_lines("chr1", 1, 5_000, 60)
        assert from_depth(lines, 10_000, min_fraction=0.8) == {}

    def test_final_short_window_needs_contig_lengths(self):
        """Otherwise a contig's last window can never pass."""
        lines = depth_lines("chr1", 1, 15_000, 30)
        without = from_depth(lines, 10_000)
        assert without == {"chr1": [(0, 10_000)]}
        with_lengths = from_depth(
            lines, 10_000, contig_lengths={"chr1": 15_000}
        )
        assert with_lengths == {"chr1": [(0, 15_000)]}

    def test_malformed_lines_are_skipped(self):
        lines = ["garbage", "chr1\tnotanint\t30", "chr1\t1", ""]
        lines += depth_lines("chr1", 1, 10_000, 30)
        assert from_depth(lines, 10_000) == {"chr1": [(0, 10_000)]}

    def test_several_contigs(self):
        lines = depth_lines("chr1", 1, 10_000, 30) + depth_lines(
            "chr2", 1, 10_000, 30
        )
        cov = from_depth(lines, 10_000)
        assert set(cov) == {"chr1", "chr2"}

    def test_defaults_are_stated(self):
        assert DEFAULT_MIN_DEPTH == 10
        assert pytest.approx(0.8) == DEFAULT_MIN_FRACTION


class TestFromBed:
    def test_basic(self):
        assert from_bed(["chr1\t0\t100"]) == {"chr1": [(0, 100)]}

    def test_adjacent_intervals_merge(self):
        assert from_bed(["chr1\t0\t100", "chr1\t100\t250"]) == {
            "chr1": [(0, 250)]
        }

    def test_comments_and_track_lines_ignored(self):
        out = from_bed(
            ["# a comment", "track name=x", "browser hide all", "chr1\t0\t10"]
        )
        assert out == {"chr1": [(0, 10)]}

    def test_whitespace_separated_also_parses(self):
        assert from_bed(["chr1 0 100"]) == {"chr1": [(0, 100)]}

    def test_zero_length_interval_dropped(self):
        assert from_bed(["chr1\t50\t50"]) == {}

    def test_malformed_lines_skipped(self):
        assert from_bed(["chr1\tx\ty", "chr1\t0", "chr1\t0\t10"]) == {
            "chr1": [(0, 10)]
        }


class TestTotals:
    def test_total_covered(self):
        assert total_covered({"chr1": [(0, 100), (200, 250)]}) == 150

    def test_total_of_nothing(self):
        assert total_covered({}) == 0

    def test_uncovered_gaps(self):
        gaps = list(
            iter_uncovered({"chr1": [(100, 200)]}, {"chr1": 300})
        )
        assert gaps == [("chr1", 0, 100), ("chr1", 200, 300)]

    def test_fully_covered_has_no_gaps(self):
        assert list(iter_uncovered({"chr1": [(0, 300)]}, {"chr1": 300})) == []

    def test_a_contig_with_no_coverage_is_one_whole_gap(self):
        assert list(iter_uncovered({}, {"chr1": 300})) == [("chr1", 0, 300)]


class TestResolvingTheLOHAmbiguity:
    """The reason the module exists."""

    def test_coverage_turns_an_uncertain_candidate_into_a_certain_one(self):
        from mycoamr.variants import AFSource, Variant
        from mycoamr.zygosity import scan

        def het(pos):
            return Variant(
                chrom="chr1", pos=pos, ref="A", alt="T", genotype="0/1",
                allele_fraction=0.5, af_source=AFSource.FORMAT_AD,
                filter_="PASS",
            )

        # 500 kb of heterozygosity, then 100 kb with no variants at all
        variants = [
            het(start + i * 200 + 1)
            for start in range(0, 500_000, 10_000)
            for i in range(50)
        ]
        contigs = {"chr1": 600_000}

        without = scan(variants, "Candida albicans", contigs)
        assert without.usable
        assert without.uncertain_candidates > 0
        assert not without.coverage_checked

        # the same scan, told that the whole contig was sequenced
        covered = from_depth(
            depth_lines("chr1", 1, 600_000, 30), 10_000,
            contig_lengths=contigs,
        )
        with_cov = scan(
            variants, "Candida albicans", contigs, covered_regions=covered
        )
        assert with_cov.coverage_checked
        assert with_cov.uncertain_candidates == 0
        assert len(with_cov.candidates) == len(without.candidates)


class TestDetectFormat:
    """The naive test -- BED's end exceeds its start -- is not sound alone."""

    def test_depth_at_a_contig_start_is_not_mistaken_for_bed(self):
        """chr1 1 30 reads as a BED interval, because 30 > 1."""
        from mycoamr.variants import detect_format

        lines = [f"chr1\t{p}\t30" for p in range(1, 60)]
        assert detect_format(lines) == "depth"

    def test_bed_intervals(self):
        from mycoamr.variants import detect_format

        assert detect_format(
            ["chr1\t0\t1000", "chr1\t2000\t3000", "chr1\t5000\t9000"]
        ) == "bed"

    def test_zero_depth_rows_are_decisive(self):
        from mycoamr.variants import detect_format

        assert detect_format(["chr1\t1\t0", "chr1\t2\t0"]) == "depth"

    def test_a_single_row_is_genuinely_ambiguous(self):
        from mycoamr.variants import detect_format

        assert detect_format(["chr1\t0\t100"]) == "unknown"

    def test_empty(self):
        from mycoamr.variants import detect_format

        assert detect_format([]) == "unknown"

    def test_load_coverage_reports_the_format_it_used(self):
        from mycoamr.variants import load_coverage

        regions, fmt = load_coverage(
            depth_lines("chr1", 1, 10_000, 30), window_size=10_000
        )
        assert fmt == "depth"
        assert regions == {"chr1": [(0, 10_000)]}

        regions, fmt = load_coverage(["chr1\t0\t5000", "chr1\t9000\t20000"])
        assert fmt == "bed"
        assert regions == {"chr1": [(0, 5_000), (9_000, 20_000)]}

    def test_explicit_format_overrides_detection(self):
        from mycoamr.variants import load_coverage

        _, fmt = load_coverage(["chr1\t0\t5000"], fmt="bed")
        assert fmt == "bed"

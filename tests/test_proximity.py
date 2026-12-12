"""Tests for LOH proximity scoring.

The module's whole claim is descriptive: it locates a locus relative to the
tracts an isolate already carries and reports the components. These tests pin
the components and the honest "not assessed" state, not any invented risk.
"""

import pytest

from mycoamr.zygosity import LOHMap
from mycoamr.zygosity.proximity import (
    DEFAULT_FLANK,
    LocusProximity,
    locus_proximity,
    rank_proximities,
)

GENOME = 4_000_000
TRACTS = [
    ("chr1", 100_000, 200_000),
    ("chr1", 1_000_000, 1_100_000),
    ("chr2", 500_000, 600_000),
]


def loh_map():
    return LOHMap(TRACTS)


class TestPlacement:
    def test_inside_a_tract(self):
        p = locus_proximity("chr1", 150_000, loh_map(), genome_bp=GENOME)
        assert p.assessed
        assert p.inside_tract
        assert p.distance_bp == 0
        assert p.tract == ("chr1", 100_000, 200_000)
        assert "inside LOH tract chr1:100000-200000" in p.state

    def test_distance_to_the_nearest_edge(self):
        p = locus_proximity("chr1", 250_000, loh_map(), genome_bp=GENOME)
        assert not p.inside_tract
        assert p.tract is None
        assert p.distance_bp == 50_000
        assert "50,000 bp from the nearest tract edge" in p.state

    def test_nearest_of_several_tracts_wins(self):
        p = locus_proximity("chr1", 990_000, loh_map(), genome_bp=GENOME)
        assert p.distance_bp == 10_000

    def test_boundary_adjacent_is_distance_zero_but_outside(self):
        p = locus_proximity("chr1", 200_000, loh_map(), genome_bp=GENOME)
        assert not p.inside_tract
        assert p.distance_bp == 0
        assert p.tract is None

    def test_chromosome_without_a_tract(self):
        p = locus_proximity("chr3", 1_000, loh_map(), genome_bp=GENOME)
        assert p.assessed
        assert not p.inside_tract
        assert p.distance_bp is None
        assert p.local_rate == 0.0
        assert p.enrichment == 0.0
        assert p.state == "no LOH tract on this chromosome"

    def test_unassessed_is_not_mistaken_for_quiet(self):
        p = locus_proximity("chr1", 150_000, LOHMap.unassessed())
        assert not p.assessed
        assert p.distance_bp is None
        assert p.local_rate is None
        assert p.state == "LOH not assessed"

    def test_assessed_empty_map(self):
        p = locus_proximity("chr1", 150_000, LOHMap([]), genome_bp=GENOME)
        assert p.assessed
        assert p.local_rate == 0.0
        assert p.genome_rate == 0.0
        assert p.enrichment is None


class TestLocalDensity:
    def test_window_is_clamped_at_the_contig_start(self):
        p = locus_proximity("chr1", 250_000, loh_map(), genome_bp=GENOME)
        assert p.flank_bp == DEFAULT_FLANK
        # Window is [1, 750001): 750,000 bases, 100,000 of them in the tract.
        assert p.local_loh_bp == 100_000
        assert p.local_rate == pytest.approx(100_000 / 750_000)
        assert p.enrichment == pytest.approx(
            (100_000 / 750_000) / (300_000 / GENOME), rel=1e-9
        )

    def test_genome_rate_uses_the_whole_genome(self):
        p = locus_proximity("chr1", 150_000, loh_map(), genome_bp=GENOME)
        assert p.genome_rate == pytest.approx(300_000 / GENOME)
        # flanks clamp at the contig start: [1, 650001) is 650,000 bases.
        assert p.enrichment == pytest.approx(
            (100_000 / 650_000) / (300_000 / GENOME), rel=1e-9
        )

    def test_without_genome_size_there_is_no_enrichment(self):
        p = locus_proximity("chr1", 150_000, loh_map())
        assert p.genome_rate is None
        assert p.enrichment is None

    def test_identical_overlapping_tracts_are_not_double_counted(self):
        overlapping = LOHMap([("chr1", 10_000, 110_000), ("chr1", 50_000, 150_000)])
        p = locus_proximity(
            "chr1", 100_000, overlapping, flank_bp=200_000, genome_bp=1_000_000
        )
        assert p.inside_tract
        assert p.tract == ("chr1", 10_000, 150_000)
        assert p.local_loh_bp == 140_000
        assert p.genome_rate == pytest.approx(140_000 / 1_000_000)

    def test_zero_flank_measures_the_base_itself(self):
        inside = locus_proximity("chr1", 150_000, loh_map(), flank_bp=0)
        outside = locus_proximity("chr1", 200_001, loh_map(), flank_bp=0)
        assert inside.local_rate == 1.0
        assert outside.local_rate == 0.0

    def test_summary_reports_state_and_rate(self):
        p = locus_proximity("chr1", 250_000, loh_map(), genome_bp=GENOME)
        text = p.summary()
        assert "50,000 bp from the nearest tract edge" in text
        assert "local LOH 13.33%" in text
        assert "1.8x genome" in text


class TestValidation:
    def test_position_must_be_positive(self):
        with pytest.raises(ValueError, match="1-based"):
            locus_proximity("chr1", 0, loh_map())

    def test_flank_must_be_non_negative(self):
        with pytest.raises(ValueError, match="flank_bp"):
            locus_proximity("chr1", 1, loh_map(), flank_bp=-1)


class TestRanking:
    def test_inside_then_near_then_far_then_unassessed(self):
        inside = locus_proximity("chr1", 150_000, loh_map())
        near = locus_proximity("chr1", 210_000, loh_map())
        far = locus_proximity("chr3", 1_000, loh_map())
        unknown = locus_proximity("chr1", 150_000, LOHMap.unassessed())
        ranked = rank_proximities([unknown, far, near, inside])
        assert [p.pos for p in ranked] == [150_000, 210_000, 1_000, 150_000]
        assert ranked[0].inside_tract
        assert ranked[-1] is unknown

    def test_denser_local_loh_wins_a_tie(self):
        quiet = LocusProximity(
            chrom="chr1", pos=1, assessed=True, distance_bp=10,
            local_rate=0.0,
        )
        busy = LocusProximity(
            chrom="chr1", pos=2, assessed=True, distance_bp=10,
            local_rate=0.2,
        )
        assert rank_proximities([quiet, busy]) == [busy, quiet]

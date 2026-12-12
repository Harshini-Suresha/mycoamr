"""Tests for the coverage-aware LOH hidden Markov model.

The window scan and the HMM answer the same question by different means, so
these tests borrow the window scan's fixture shape: an LOH tract is the
*absence* of heterozygous calls, and a tract whose windows have no coverage
must not be called as LOH. That second case is the reason this model exists.
"""

import pytest

from mycoamr.variants import AFSource, Variant
from mycoamr.zygosity import (
    DEFAULT_MEAN_TRACT,
    DEFAULT_POSTERIOR,
    DEFAULT_RESIDUAL_RATE,
    scan_hmm,
)


def variant(chrom, pos, af, measured=True):
    return Variant(
        chrom=chrom, pos=pos, ref="A", alt="T", genotype="0/1",
        allele_fraction=af,
        af_source=AFSource.FORMAT_AD if measured else AFSource.GENOTYPE_ONLY,
        filter_="PASS",
    )


CONTIGS = {"chr1": 2_000_000, "chr2": 2_000_000, "chr3": 2_000_000}
WINDOW = 10_000


def genome(loh_region=None, het_per_window=50, window=WINDOW, emit_in_loh=2):
    """Synthetic genome-wide variants, optionally with an LOH tract.

    Copies the window scan's fixture deliberately: the tract holds no
    heterozygous calls, which is what a VCF of an LOH region shows. The
    homozygous calls inside it are incidental and ignored by the HMM.
    """
    out = []
    for chrom, length in CONTIGS.items():
        for start in range(0, length, window):
            in_loh = (
                loh_region is not None
                and chrom == loh_region[0]
                and loh_region[1] <= start < loh_region[2]
            )
            if in_loh:
                for i in range(emit_in_loh):
                    out.append(variant(chrom, start + i * 100 + 1, 1.0))
                continue
            step = max(window // het_per_window, 1)
            for i in range(het_per_window):
                out.append(variant(chrom, start + i * step + 1, 0.5))
    return out


def covered_everywhere():
    return {chrom: [(0, length)] for chrom, length in CONTIGS.items()}


class TestRefusals:
    """``usable=False`` is a refusal, not a finding of no LOH."""

    def test_haploid_species_refused(self):
        report = scan_hmm(genome(), "Aspergillus fumigatus", CONTIGS, ploidy=1)
        assert not report.usable
        assert "ploidy" in report.refusal
        assert report.candidates == []

    def test_contig_lengths_required(self):
        report = scan_hmm(genome(), "Candida albicans", None)
        assert not report.usable
        assert "contig lengths" in report.refusal

    def test_residual_rate_range(self):
        report = scan_hmm(genome(), "Candida albicans", CONTIGS, residual_rate=1.0)
        assert not report.usable
        assert "residual_rate" in report.refusal

    def test_posterior_threshold_range(self):
        report = scan_hmm(
            genome(), "Candida albicans", CONTIGS, posterior_threshold=0.0
        )
        assert not report.usable
        assert "posterior_threshold" in report.refusal

    def test_too_few_windows(self):
        report = scan_hmm(
            [variant("chr1", i * 100 + 1, 0.5) for i in range(40)],
            "Candida albicans",
            {"chr1": 50_000},
        )
        assert not report.usable
        assert "windows" in report.refusal

    def test_no_heterozygosity(self):
        variants = [variant("chr1", i * 500 + 1, 1.0) for i in range(400)]
        report = scan_hmm(variants, "Candida albicans", CONTIGS)
        assert not report.usable
        assert "heterozygosity" in report.refusal
        assert "heterozygous diploid" in report.refusal

    def test_summary_states_the_refusal(self):
        report = scan_hmm([], "Candida albicans", CONTIGS)
        assert report.summary.startswith("LOH HMM not assessed")


class TestDetection:
    def test_recovers_a_seeded_tract(self):
        report = scan_hmm(
            genome(loh_region=("chr3", 100_000, 200_000)),
            "Candida albicans",
            CONTIGS,
        )
        assert report.usable
        assert [(c.chrom, c.start, c.end) for c in report.candidates] == [
            ("chr3", 100_000, 200_000)
        ]

    def test_tract_at_a_contig_edge(self):
        report = scan_hmm(
            genome(loh_region=("chr1", 0, 50_000)),
            "Candida albicans",
            CONTIGS,
        )
        assert report.usable
        assert [(c.chrom, c.start, c.end) for c in report.candidates] == [
            ("chr1", 0, 50_000)
        ]

    def test_no_false_positives_without_a_tract(self):
        report = scan_hmm(genome(), "Candida albicans", CONTIGS)
        assert report.usable
        assert report.candidates == []
        assert report.called_bp == 0

    def test_rates_are_inferred_from_the_data(self):
        report = scan_hmm(
            genome(het_per_window=50), "Candida albicans", CONTIGS
        )
        assert report.lambda_buffered == pytest.approx(50, abs=2)
        assert report.lambda_loh == pytest.approx(
            DEFAULT_RESIDUAL_RATE * report.lambda_buffered
        )

    def test_reasonable_posteriors_and_bounded_false_calls(self):
        report = scan_hmm(
            genome(loh_region=("chr3", 100_000, 200_000)),
            "Candida albicans",
            CONTIGS,
        )
        assert report.usable
        assert report.called_bp == 100_000
        # Summed posteriors can miss the called length by float error only.
        assert report.expected_loh_bp == pytest.approx(report.called_bp, abs=1)
        assert 0 <= report.expected_false_bp < 1
        for candidate in report.candidates:
            assert candidate.windows == 10
            assert candidate.mean_posterior >= DEFAULT_POSTERIOR
            assert candidate.bp == 100_000

    def test_raising_the_posterior_threshold_cannot_add_calls(self):
        variants = genome(loh_region=("chr3", 100_000, 200_000))
        loose = scan_hmm(variants, "Candida albicans", CONTIGS,
                         posterior_threshold=0.5)
        strict = scan_hmm(variants, "Candida albicans", CONTIGS,
                          posterior_threshold=0.95)
        assert strict.called_bp <= loose.called_bp

    def test_zero_length_contig_is_ignored_not_crashed(self):
        """A ##contig line may declare length 0; it is not a window."""
        report = scan_hmm(
            genome(), "Candida albicans", {**CONTIGS, "chrM": 0}
        )
        assert report.usable
        assert all(
            c.chrom != "chrM" for c in report.candidates
        )

    def test_candidates_do_not_cross_contigs(self):
        report = scan_hmm(
            genome(loh_region=("chr2", 1_990_000, 2_000_000)),
            "Candida albicans",
            CONTIGS,
        )
        assert report.usable
        assert report.candidates
        assert all(c.chrom == "chr2" for c in report.candidates)
        assert all(c.start >= 1_990_000 for c in report.candidates)


class TestCoverage:
    """A zero-count window is evidence only when it was sequenced."""

    def test_uncovered_zero_region_is_not_called_loh(self):
        # The tract windows hold no variants at all and the BED excludes them.
        variants = genome(loh_region=("chr3", 100_000, 200_000), emit_in_loh=0)
        regions = covered_everywhere()
        regions["chr3"] = [(0, 100_000), (200_000, 2_000_000)]
        report = scan_hmm(
            variants, "Candida albicans", CONTIGS, covered_regions=regions
        )
        assert report.usable
        assert report.coverage_checked
        assert report.candidates == []
        assert report.called_bp == 0

    def test_sequenced_zero_region_is_called_loh(self):
        variants = genome(loh_region=("chr3", 100_000, 200_000), emit_in_loh=0)
        report = scan_hmm(
            variants,
            "Candida albicans",
            CONTIGS,
            covered_regions=covered_everywhere(),
        )
        assert report.candidates
        assert [(c.chrom, c.start, c.end) for c in report.candidates] == [
            ("chr3", 100_000, 200_000)
        ]

    def test_without_coverage_the_ambiguity_is_stated(self):
        variants = genome(loh_region=("chr3", 100_000, 200_000), emit_in_loh=0)
        report = scan_hmm(variants, "Candida albicans", CONTIGS)
        assert report.usable
        assert not report.coverage_checked
        assert report.caveat
        assert "unsequenced" in report.caveat

    def test_with_coverage_there_is_no_ambiguity_caveat(self):
        report = scan_hmm(
            genome(), "Candida albicans", CONTIGS,
            covered_regions=covered_everywhere(),
        )
        assert report.usable
        assert report.caveat == ""

    def test_partial_exposure_scales_the_rate(self):
        """25 hets over half a window is the same rate as 50 over a full one.

        A naive count would read this window as depleted; scaling by the
        covered fraction keeps it buffered, so the HMM does not invent a
        one-window tract out of a half-sequenced window.
        """
        variants = [
            variant("chr1", start + i * 200 + 1, 0.5)
            for start in range(0, 2_000_000, WINDOW)
            for i in range(25 if start == 1_000_000 else 50)
        ]
        regions = {
            "chr1": [
                (0, 1_000_000),
                (1_000_000, 1_005_000),
                (1_010_000, 2_000_000),
            ]
        }
        report = scan_hmm(
            variants,
            "Candida albicans",
            {"chr1": 2_000_000},
            covered_regions=regions,
        )
        assert report.usable
        assert report.lambda_buffered == pytest.approx(50, abs=2)
        assert not any(
            c.start <= 1_000_000 < c.end for c in report.candidates
        )


class TestDefaults:
    def test_documented_defaults(self):
        assert DEFAULT_MEAN_TRACT == 1_000_000
        assert DEFAULT_RESIDUAL_RATE == 0.02
        assert DEFAULT_POSTERIOR == 0.8

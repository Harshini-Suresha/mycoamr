"""Tests for zygosity classification.

The ambiguity cases matter most. A fraction that falls between the
heterozygous window and the homozygous-alt cutoff is genuinely ambiguous, and
the package's whole premise is that such states get reported rather than
rounded away.
"""

import pytest

from mycoamr.model import Zygosity
from mycoamr.zygosity import (
    SCOTT_2025_CALLING,
    SCOTT_2025_COUNTING,
    ZygosityThresholds,
    get_preset,
)


class TestClassify:
    def test_clear_heterozygote(self):
        assert SCOTT_2025_CALLING.classify(0.5) is Zygosity.HETEROZYGOUS

    def test_window_edges_are_inclusive(self):
        assert SCOTT_2025_CALLING.classify(0.15) is Zygosity.HETEROZYGOUS
        assert SCOTT_2025_CALLING.classify(0.85) is Zygosity.HETEROZYGOUS

    def test_homozygous_reference(self):
        assert SCOTT_2025_CALLING.classify(0.02) is Zygosity.HOMOZYGOUS_REF

    def test_low_ambiguous_band_is_not_called_hom_ref(self):
        # 0.10 is above the hom_ref ceiling but below the het window.
        # Could be a minor population; calling it hom_ref would be overconfident.
        assert SCOTT_2025_CALLING.classify(0.10) is Zygosity.UNKNOWN
        assert SCOTT_2025_CALLING.is_possible_minor_population(0.10)

    def test_clean_reference_is_not_flagged_as_minor_population(self):
        assert not SCOTT_2025_CALLING.is_possible_minor_population(0.01)

    def test_homozygous_alt(self):
        assert SCOTT_2025_CALLING.classify(0.99) is Zygosity.HOMOZYGOUS_ALT

    def test_gap_between_windows_is_unknown(self):
        # 0.92 is above the het window but below the hom_alt cutoff.
        # Reporting UNKNOWN is the point: this is real ambiguity.
        assert SCOTT_2025_CALLING.classify(0.92) is Zygosity.UNKNOWN

    def test_missing_allele_fraction_is_unknown_not_a_guess(self):
        assert SCOTT_2025_CALLING.classify(None) is Zygosity.UNKNOWN


class TestPresetsDiffer:
    """The two Scott et al. windows must not be silently interchangeable."""

    @pytest.mark.parametrize("af", [0.20, 0.80])
    def test_calling_and_counting_disagree_in_the_margins(self, af):
        assert SCOTT_2025_CALLING.classify(af) is Zygosity.HETEROZYGOUS
        assert SCOTT_2025_COUNTING.classify(af) is Zygosity.UNKNOWN

    def test_both_agree_on_a_clear_heterozygote(self):
        assert SCOTT_2025_CALLING.classify(0.5) is Zygosity.HETEROZYGOUS
        assert SCOTT_2025_COUNTING.classify(0.5) is Zygosity.HETEROZYGOUS


class TestValidation:
    def test_rejects_inverted_window(self):
        with pytest.raises(ValueError):
            ZygosityThresholds(0.8, 0.2, 0.98, "nonsense")

    def test_rejects_hom_cutoff_inside_het_window(self):
        with pytest.raises(ValueError):
            ZygosityThresholds(0.15, 0.85, 0.5, "nonsense")

    def test_unknown_preset_raises(self):
        with pytest.raises(KeyError):
            get_preset("not-a-preset")

    def test_every_preset_carries_a_citation(self):
        from mycoamr.zygosity import PRESETS

        for name, t in PRESETS.items():
            assert t.source, f"preset {name} has no citation"

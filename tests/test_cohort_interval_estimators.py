"""Tests for the two interval estimators added for the manuscript's CIs.

Both were shipped into the library without tests. They are not incidental
reporting code: the manuscript quotes the enrichment ratio's interval as
evidence that the enrichment survives clustering, and quotes the partial
correlation's interval to say the association is marginal on Ford and not
separable from zero on the combined cohort. An estimator that silently
returned a too-narrow interval would change both readings, so the
properties that make those readings valid are asserted here.

The central property for each is that resampling happens at the level of
the cluster -- the isolate -- and not at the level of the observation. A
locus-level bootstrap would understate the interval, which is the specific
error these functions exist to avoid.
"""

from __future__ import annotations

import math
import random

from mycoamr.cohort.enrichment import LocusRow, _ratio_cluster_ci
from mycoamr.cohort.report import _partial_cluster_ci


def _rows(
    n: int, *, loci: int = 4, in_loh: int = 2, expected: float = 1.0
) -> list[LocusRow]:
    return [
        LocusRow(
            run=f"RUN{i}",
            patient=f"P{i}",
            loci=loci,
            in_loh=in_loh,
            expected=expected,
            skipped=0,
        )
        for i in range(n)
    ]


def _mixed(*, halves: int, in_loh: int, expected: float) -> list[LocusRow]:
    """Isolates split evenly between `in_loh` hits and none, same expectation.

    Holds between-unit spread fixed while the number of units varies, so a
    test can isolate the effect of cluster granularity.
    """
    rows = []
    for i in range(halves * 2):
        rows.append(
            LocusRow(
                run=f"RUN{i}",
                patient=f"P{i}",
                loci=max(in_loh, 1),
                in_loh=in_loh if i < halves else 0,
                expected=expected,
                skipped=0,
            )
        )
    return rows


class TestRatioClusterCI:
    def test_is_deterministic_for_a_fixed_seed(self) -> None:
        """A quoted interval must reproduce, or the manuscript cannot cite it."""
        rows = _rows(12)
        first = _ratio_cluster_ci(rows, resamples=500)
        second = _ratio_cluster_ci(rows, resamples=500)
        assert first["ci"] == second["ci"]

    def test_different_seeds_give_similar_intervals(self) -> None:
        rows = _rows(20, in_loh=3, expected=1.5)
        a = _ratio_cluster_ci(rows, resamples=2000, seed=1)["ci"]
        b = _ratio_cluster_ci(rows, resamples=2000, seed=2)["ci"]
        assert a is not None and b is not None
        # Monte-Carlo noise only; not a different answer.
        assert abs(a[0] - b[0]) < 0.4
        assert abs(a[1] - b[1]) < 0.4

    def test_interval_brackets_the_analytic_point_estimate(self) -> None:
        rows = _rows(15, in_loh=3, expected=1.2)
        result = _ratio_cluster_ci(rows, resamples=2000)
        ci = result["ci"]
        assert ci is not None
        assert ci[0] <= result["ratio_analytic"] <= ci[1]

    def test_identical_isolates_give_a_degenerate_interval(self) -> None:
        """With every isolate identical there is nothing to resample over."""
        result = _ratio_cluster_ci(_rows(10), resamples=1000)
        ci = result["ci"]
        assert ci is not None
        assert math.isclose(ci[0], 2.0) and math.isclose(ci[1], 2.0)
        assert math.isclose(result["ratio_analytic"], 2.0)

    def test_heterogeneous_isolates_widen_the_interval(self) -> None:
        """The interval must respond to between-isolate spread.

        This is what a locus-level bootstrap would miss: the same locus
        counts arranged into isolates that disagree with each other carry
        more uncertainty than isolates that agree.
        """
        same = _ratio_cluster_ci(_rows(12, in_loh=2, expected=1.0), resamples=2000)[
            "ci"
        ]
        mixed_rows = _rows(6, in_loh=0, expected=1.0) + _rows(6, in_loh=4, expected=1.0)
        mixed = _ratio_cluster_ci(mixed_rows, resamples=2000)["ci"]
        assert same is not None and mixed is not None
        assert (mixed[1] - mixed[0]) > (same[1] - same[0])

    def test_coarser_clusters_give_a_wider_interval(self) -> None:
        """The number of independent units, not of loci, sets the width.

        Both arrangements below hold the same 12 observed loci against the
        same total expectation and the same between-unit spread; they differ
        only in how many isolates those loci are divided among. Resampling
        loci would see one population in both cases and return the same
        width. Resampling isolates must give the 4-isolate arrangement the
        wider interval, because it has a third as many independent units.
        """
        coarse = _mixed(halves=2, in_loh=6, expected=3.0)
        fine = _mixed(halves=6, in_loh=2, expected=1.0)
        assert sum(r.in_loh for r in coarse) == sum(r.in_loh for r in fine)
        assert sum(r.expected for r in coarse) == sum(r.expected for r in fine)
        a = _ratio_cluster_ci(coarse, resamples=4000)["ci"]
        b = _ratio_cluster_ci(fine, resamples=4000)["ci"]
        assert a is not None and b is not None
        assert (a[1] - a[0]) > (b[1] - b[0])

    def test_fewer_than_three_isolates_declines_to_report(self) -> None:
        for n in (0, 1, 2):
            result = _ratio_cluster_ci(_rows(n))
            assert result["ci"] is None
            assert "fewer than 3" in result["note"]

    def test_zero_expectation_declines_to_report(self) -> None:
        result = _ratio_cluster_ci(_rows(5, expected=0.0))
        assert result["ci"] is None
        assert "zero expectation" in result["note"]

    def test_rows_without_loci_are_not_assayable(self) -> None:
        """An isolate with no resistance loci carries no information here."""
        result = _ratio_cluster_ci(_rows(5, loci=0, in_loh=0))
        assert result["ci"] is None

    def test_reports_its_clustering_and_seed(self) -> None:
        """The report has to say how the interval was built, not just its ends."""
        result = _ratio_cluster_ci(_rows(8), resamples=100, seed=7)
        assert result["clustered_by"] == "isolate"
        assert result["seed"] == 7
        assert result["resamples"] == 100
        assert "not" in result["note"] and "independent" in result["note"]

    def test_alpha_widens_the_interval(self) -> None:
        rows = _rows(6, in_loh=0, expected=1.0) + _rows(6, in_loh=4, expected=1.0)
        narrow = _ratio_cluster_ci(rows, resamples=4000, alpha=0.20)["ci"]
        wide = _ratio_cluster_ci(rows, resamples=4000, alpha=0.01)["ci"]
        assert narrow is not None and wide is not None
        assert (wide[1] - wide[0]) >= (narrow[1] - narrow[0])


class TestPartialClusterCI:
    """The partial rho's interval, which the manuscript leans on twice.

    It is quoted to say the confounder-adjusted association only just
    excludes zero on the Ford isolates and does not exclude it on the
    combined cohort. Both readings depend on the interval being built over
    isolates and on undefined resamples being dropped rather than scored.
    """

    @staticmethod
    def _linked(n: int) -> tuple[list[float], list[float], list[float]]:
        """Triples where unbuffered tracks MIC with the confounder varying."""
        unbuffered = [float(i % 5) for i in range(n)]
        log2_mic = [float(i % 5) + 0.5 * ((i * 7) % 3) for i in range(n)]
        matched = [float((i * 3) % 4) for i in range(n)]
        return unbuffered, log2_mic, matched

    def test_is_deterministic_for_a_fixed_seed(self) -> None:
        u, m, c = self._linked(20)
        first = _partial_cluster_ci(u, m, c, resamples=400)
        second = _partial_cluster_ci(u, m, c, resamples=400)
        assert first == second

    def test_returns_an_ordered_pair_inside_the_correlation_range(self) -> None:
        u, m, c = self._linked(25)
        ci = _partial_cluster_ci(u, m, c, resamples=2000)
        assert ci is not None
        assert ci[0] <= ci[1]
        assert ci[0] >= -1.0 and ci[1] <= 1.0

    def test_fewer_than_three_isolates_declines_to_report(self) -> None:
        for n in (0, 1, 2):
            assert _partial_cluster_ci([1.0] * n, [1.0] * n, [1.0] * n) is None

    def test_returns_none_when_no_resample_is_defined(self) -> None:
        """Constant inputs leave the partial correlation undefined throughout.

        The function must say so rather than return an interval built from
        zero usable draws, or report a spuriously tight interval around zero.
        """
        constant = [2.0] * 10
        assert _partial_cluster_ci(constant, constant, constant, resamples=200) is None

    def test_undefined_draws_are_dropped_not_scored_as_zero(self) -> None:
        """Degenerate resamples must not drag the interval toward the null.

        A bootstrap over few isolates readily draws a resample with no
        variation left in one variable. Counting those as rho = 0 would pull
        both bounds inward, so they are dropped; with a strong underlying
        association the interval should sit well away from zero even though
        such draws occur.
        """
        n = 12
        unbuffered = [float(i) for i in range(n)]
        log2_mic = [float(i) for i in range(n)]
        matched = [float(i % 2) for i in range(n)]
        ci = _partial_cluster_ci(unbuffered, log2_mic, matched, resamples=3000)
        assert ci is not None
        assert ci[0] > 0.5

    def test_alpha_widens_the_interval(self) -> None:
        u, m, c = self._linked(18)
        narrow = _partial_cluster_ci(u, m, c, resamples=4000, alpha=0.20)
        wide = _partial_cluster_ci(u, m, c, resamples=4000, alpha=0.01)
        assert narrow is not None and wide is not None
        assert (wide[1] - wide[0]) >= (narrow[1] - narrow[0])

    def test_noise_gives_an_interval_spanning_zero(self) -> None:
        """A null association must not produce an interval that excludes zero."""
        rng = random.Random(11)
        n = 30
        u = [rng.random() for _ in range(n)]
        m = [rng.random() for _ in range(n)]
        c = [rng.random() for _ in range(n)]
        ci = _partial_cluster_ci(u, m, c, resamples=3000)
        assert ci is not None
        assert ci[0] < 0.0 < ci[1]

"""The benchmark regression gate: what it catches and what it ignores.

The gate had no tests, which is how it came to fail CI on millisecond
jitter. On 2026-12-22 it reported two "regressions" on a clean runner:

    1000 parse_s_best3:     0.014s vs baseline 0.004s (>3.00x regression)
    1000 posterior_s_best3: 0.010s vs baseline 0.003s (>3.00x regression)

No library code had changed in that push -- it touched only a workflow
file -- so both were scheduler noise amplified by a multiplier applied to
a 3-4 ms measurement. The floor is keyed to the *measured* time rather
than the baseline, so a cell that genuinely blows up from milliseconds to
seconds is still caught; keying it to the baseline would have exempted the
fastest cells permanently, which is the hole this guards against.
"""

from __future__ import annotations

import pytest

from examples.performance_benchmark import (
    MIN_GATED_SECONDS,
    SCALES,
    find_regressions,
)


def _report(**cells: float) -> dict:
    """A report with every cell at 0.001s, overridden by `cells`."""
    results = {
        str(n): {k: 0.001 for k in
                 ("parse_s_best3", "posterior_s_best3", "hmm_s_best3")}
        for n in SCALES
    }
    for key, value in cells.items():
        n, _, field = key.partition("__")
        results[n][field] = value
    return {"results": results}


class TestTheFloorIgnoresNoise:
    def test_the_exact_ci_failure_is_no_longer_a_regression(self):
        baseline = _report(**{"1000__parse_s_best3": 0.0044,
                              "1000__posterior_s_best3": 0.0032})
        observed = _report(**{"1000__parse_s_best3": 0.014,
                              "1000__posterior_s_best3": 0.010})
        assert find_regressions(observed, baseline, 3.0) == []

    @pytest.mark.parametrize("measured", [0.005, 0.010, 0.019])
    def test_a_huge_ratio_below_the_floor_is_ignored(self, measured):
        """10x on a sub-20ms cell is still the runner, not the code."""
        baseline = _report(**{"1000__parse_s_best3": 0.0005})
        observed = _report(**{"1000__parse_s_best3": measured})
        assert find_regressions(observed, baseline, 3.0) == []


class TestTheFloorStillCatchesRealRegressions:
    def test_a_millisecond_cell_blowing_up_to_seconds_is_caught(self):
        """The hole a baseline-keyed floor would have left open."""
        baseline = _report(**{"1000__parse_s_best3": 0.0044})
        observed = _report(**{"1000__parse_s_best3": 4.0})
        failures = find_regressions(observed, baseline, 3.0)
        assert len(failures) == 1
        assert "parse_s_best3" in failures[0]

    def test_a_regression_in_the_largest_scale_is_caught(self):
        baseline = _report(**{"100000__parse_s_best3": 0.478})
        observed = _report(**{"100000__parse_s_best3": 1.6})
        assert len(find_regressions(observed, baseline, 3.0)) == 1

    def test_just_above_the_floor_and_the_factor_still_fails(self):
        at = MIN_GATED_SECONDS + 0.001
        baseline = _report(**{"10000__posterior_s_best3": at / 4})
        observed = _report(**{"10000__posterior_s_best3": at})
        assert len(find_regressions(observed, baseline, 3.0)) == 1

    def test_an_unchanged_report_has_no_regressions(self):
        r = _report(**{"100000__parse_s_best3": 0.478})
        assert find_regressions(r, r, 3.0) == []


def test_the_floor_exempts_only_the_cells_too_small_to_measure():
    """Document which committed baseline cells the floor can exempt."""
    assert MIN_GATED_SECONDS == 0.020
    # The real baseline: n=1,000 is 0.5-4.4 ms and n=100,000 is 35-478 ms.
    # The floor must not be able to exempt the largest scale, which is
    # where an algorithmic blow-up shows most clearly.
    assert MIN_GATED_SECONDS < 0.0348, (
        "the floor must stay below the smallest n=100,000 baseline cell "
        "(hmm_s_best3, 0.0348s) or the largest scale stops being gated"
    )

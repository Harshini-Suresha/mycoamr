"""Run resolution across the 5-kb kernel and 10-kb atlas directories.

Partition A's 5-kb re-call is split across two kernels and its 10-kb
counterpart across two download directories, so the sensitivity script
resolves each run to a directory rather than reading one. The failure modes
these tests pin are both silent: a run counted twice because two directories
hold it, and a run compared against a window table that is not there.
"""

import pytest

from examples.window_size_sensitivity_5kb import (
    coverage_by_run,
    usable_runs,
    window_tables,
)

QC_HEADER = "run\tstudy\tgenome_coverage\n"


def _kernel(root, name: str, runs: dict[str, float]):
    """Write a kernel output directory: run_qc.tsv plus per-run tables."""
    directory = root / name
    (directory / "windows").mkdir(parents=True)
    directory.joinpath("run_qc.tsv").write_text(
        QC_HEADER + "".join(f"{run}\tPRJ1\t{cov}\n" for run, cov in runs.items()),
        encoding="utf-8",
    )
    for run in runs:
        directory.joinpath("windows", f"{run}.windows.tsv").write_text(
            "contig\tstart\tend\thet\thom\tloh\n", encoding="utf-8"
        )
    return directory


def test_window_tables_spans_several_kernel_directories(tmp_path):
    one = _kernel(tmp_path, "k1", {"SRR1": 0.99, "SRR2": 0.98})
    two = _kernel(tmp_path, "k2", {"SRR3": 0.97})

    tables = window_tables([one, two])

    assert set(tables) == {"SRR1", "SRR2", "SRR3"}
    assert tables["SRR3"].parent.parent == two


def test_a_run_in_two_directories_is_refused(tmp_path):
    """data/atlas_a_last2 duplicates two runs of data/atlas_a2 byte-for-byte.

    Passing both would add those runs to the recurrence denominator twice,
    so the overlap must stop the script rather than resolve to one of them.
    """
    one = _kernel(tmp_path, "atlas_a2", {"SRR852112": 0.99, "SRR9192551": 0.99})
    two = _kernel(tmp_path, "atlas_a_last2", {"SRR852112": 0.99})

    with pytest.raises(SystemExit) as excinfo:
        window_tables([one, two])

    assert "SRR852112" in str(excinfo.value)


def test_coverage_is_read_from_every_kernels_own_qc_table(tmp_path):
    one = _kernel(tmp_path, "k1", {"SRR1": 0.6746})   # ERR263535's coverage
    two = _kernel(tmp_path, "k2", {"SRR2": 0.9106})   # SRR8324560's coverage

    coverage = coverage_by_run([one, two])

    assert coverage == {"SRR1": 0.6746, "SRR2": 0.9106}


def test_usable_runs_drops_only_runs_below_the_coverage_floor(tmp_path):
    one = _kernel(tmp_path, "k1", {"LOW": 0.6746, "HIGH": 0.9106})
    tables = window_tables([one])

    assert usable_runs(tables, coverage_by_run([one]), 0.90) == ["HIGH"]


def test_a_run_with_no_window_table_is_not_usable_even_when_qc_lists_it(tmp_path):
    """A kernel that errored mid-run can log QC for a run it never wrote.

    usable_runs reads the resolved tables, not the QC table, so such a run
    cannot reach the comparison and raise a missing-file error there.
    """
    one = _kernel(tmp_path, "k1", {"SRR1": 0.99})
    one.joinpath("run_qc.tsv").write_text(
        QC_HEADER + "SRR1\tPRJ1\t0.99\nGHOST\tPRJ1\t0.99\n", encoding="utf-8"
    )

    tables = window_tables([one])

    assert "GHOST" in coverage_by_run([one])
    assert usable_runs(tables, coverage_by_run([one]), 0.90) == ["SRR1"]

"""The pre-registered Ford 2015 buffering analysis.

The analysis plan (``ANALYSIS_PLAN.md``) is committed before the cohort
finishes; this package executes it rather than choosing tests afterwards.
"""

from mycoamr.cohort.manifest import Isolate, Series, load_manifest, series
from mycoamr.cohort.metrics import (
    GENOME_BP,
    MIN_COVERED,
    IsolateMetrics,
    analyse,
    analyse_isolate,
    read_coverage,
)
from mycoamr.cohort.report import build_report, render_markdown, write_report

__all__ = [
    "GENOME_BP",
    "MIN_COVERED",
    "Isolate",
    "IsolateMetrics",
    "Series",
    "analyse",
    "analyse_isolate",
    "build_report",
    "load_manifest",
    "read_coverage",
    "render_markdown",
    "series",
    "write_report",
]

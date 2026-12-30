"""Every headline number in the manuscript must trace to a committed artefact.

The abstract carries about a dozen specific figures. Each came from an analysis
that ran, but nothing checked that the figure in the text still matches the
figure in the artefact, or that a number quoted in the Markdown source also
reaches the LaTeX mirror. This test closes that gap in CI, where it is cheap.

It deliberately checks provenance rather than recomputing: a number with no
artefact containing it cannot be defended under review, whether it is wrong or
merely undocumented.
"""

from __future__ import annotations

import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "examples" / "audit_manuscript_provenance.py"


def test_every_headline_number_traces_to_an_artefact() -> None:
    if not (ROOT / "manuscript" / "bioinformatics_original_paper.md").exists():
        import pytest

        pytest.skip("manuscript not present in this checkout")
    proc = subprocess.run(
        [sys.executable, str(SCRIPT)],
        cwd=ROOT, capture_output=True, text=True, timeout=600,
    )
    assert proc.returncode == 0, (
        "a headline number is missing from the manuscript, missing from the "
        "LaTeX mirror, or has no committed artefact containing it:\n"
        f"{proc.stdout}\n{proc.stderr}"
    )

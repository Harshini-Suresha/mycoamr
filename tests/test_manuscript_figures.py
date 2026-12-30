"""The manuscript figures must build, and build clean.

Two figures shipped with the panel letter printed over the y-axis label, and
one with its x-axis label clipped at the page edge. Nothing caught either,
because nobody looks at the corner of a PNG. The generator now asserts both
conditions on every run; this makes CI run it.
"""

from __future__ import annotations

import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "examples" / "make_bioinformatics_figures.py"


def test_figures_build_without_overlap_or_clipping(tmp_path) -> None:
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--outdir", str(tmp_path)],
        cwd=ROOT, capture_output=True, text=True, timeout=900,
    )
    assert proc.returncode == 0, (
        f"figure build failed:\n{proc.stdout}\n{proc.stderr}")
    built = sorted(p.name for p in tmp_path.glob("*.pdf"))
    assert len(built) == 5, f"expected five figures, got {built}"

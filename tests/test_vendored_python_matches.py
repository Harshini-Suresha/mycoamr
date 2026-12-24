"""The vendored Python copy must match src/mycoamr exactly.

The R package ships a copy of the Python source in
r/mycoamr/inst/mycoamr-python so that basilisk can pip-install it into a
pinned environment without reaching PyPI, which Bioconductor does not allow.
Two copies of one library is a maintenance hazard: if they drift, the R
interface silently computes against stale code while the tests here pass
against the current one.

This test is the guard. tools/vendor_python_for_r.py owns the copy; this
fails if it is out of date.
"""

from __future__ import annotations

import pathlib
import subprocess
import sys

import pytest

REPO = pathlib.Path(__file__).resolve().parent.parent
SCRIPT = REPO / "tools" / "vendor_python_for_r.py"
VENDOR = REPO / "r" / "mycoamr" / "inst" / "mycoamr-python"


def test_vendoring_script_exists() -> None:
    assert SCRIPT.is_file(), "the script that owns the vendored copy is missing"


def test_vendored_tree_is_present() -> None:
    assert (VENDOR / "pyproject.toml").is_file()
    assert (VENDOR / "src" / "mycoamr" / "__init__.py").is_file()


def test_vendored_copy_is_current() -> None:
    """Run the owner script's own check rather than reimplementing it."""
    result = subprocess.run(
        [sys.executable, "-I", str(SCRIPT), "--check"],
        capture_output=True,
        text=True,
        cwd=REPO,
        check=False,
    )
    assert result.returncode == 0, (
        "the vendored Python copy is stale; run "
        "`python tools/vendor_python_for_r.py`\n" + result.stdout + result.stderr
    )


def test_vendored_pyproject_declares_the_same_dependencies() -> None:
    # tomllib is 3.11 and later, and this project's floor is 3.10, so a plain
    # `import tomllib` here breaks test_python_floor_is_honoured -- correctly,
    # since on 3.10 it would raise at collection. importorskip keeps the module
    # importable on the floor and runs the check on the two newer jobs. Do not
    # replace this with a bare import: the floor guard matches indented import
    # lines too, which is why localising it inside the function was not enough.
    tomllib = pytest.importorskip("tomllib")

    with open(REPO / "pyproject.toml", "rb") as handle:
        source = tomllib.load(handle)["project"]
    with open(VENDOR / "pyproject.toml", "rb") as handle:
        vendored = tomllib.load(handle)["project"]
    assert vendored["dependencies"] == source["dependencies"]
    assert vendored["version"] == source["version"]
    assert vendored["requires-python"] == source["requires-python"]

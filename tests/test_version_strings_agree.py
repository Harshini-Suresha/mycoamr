"""Every declared version of this project must say the same thing.

The R package sat at 0.1.0 while Python was at 1.0.0, through the whole of
the 1.0.0 release, because nothing checked. An archive whose R component
claims a different version from its Python component is not a coherent
release, and the mismatch is invisible until someone reads two files side by
side.
"""

from __future__ import annotations

import json
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent.parent


def _pyproject() -> str:
    m = re.search(r'^version = "([^"]+)"',
                  (ROOT / "pyproject.toml").read_text(), re.M)
    assert m, "pyproject.toml declares no version"
    return m.group(1)


def _dunder() -> str:
    m = re.search(r'^__version__ = "([^"]+)"',
                  (ROOT / "src" / "mycoamr" / "__init__.py").read_text(), re.M)
    assert m, "mycoamr/__init__.py declares no __version__"
    return m.group(1)


def _citation() -> str:
    m = re.search(r"^version: (.+)$",
                  (ROOT / "CITATION.cff").read_text(), re.M)
    assert m, "CITATION.cff declares no version"
    return m.group(1).strip().strip('"')


def _zenodo() -> str:
    d = json.loads((ROOT / ".zenodo.json").read_text())
    assert "version" in d, ".zenodo.json declares no version"
    return d["version"]


def _r_description() -> str:
    m = re.search(r"^Version: (.+)$",
                  (ROOT / "r" / "mycoamr" / "DESCRIPTION").read_text(), re.M)
    assert m, "r/mycoamr/DESCRIPTION declares no Version"
    return m.group(1).strip()


def test_every_declared_version_agrees() -> None:
    found = {
        "pyproject.toml": _pyproject(),
        "src/mycoamr/__init__.py": _dunder(),
        "CITATION.cff": _citation(),
        ".zenodo.json": _zenodo(),
        "r/mycoamr/DESCRIPTION": _r_description(),
    }
    assert len(set(found.values())) == 1, (
        "declared versions disagree: "
        + "; ".join(f"{k} says {v}" for k, v in sorted(found.items()))
    )


def test_the_version_is_a_release_number() -> None:
    assert re.fullmatch(r"\d+\.\d+\.\d+", _pyproject()), (
        f"version {_pyproject()!r} is not MAJOR.MINOR.PATCH"
    )

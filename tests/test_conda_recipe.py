"""The Bioconda recipe must not drift from the package it packages.

Bioconda is how most users of a tool like this would install it, and a recipe
whose dependencies or entry point no longer match pyproject.toml fails at
install time for everyone rather than in our own CI. These checks are offline
by design: the sdist checksum cannot be verified without the network, so what
is pinned here is internal consistency, and the recipe itself records that the
checksum was verified by download when it was written.
"""

import re
from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")

REPO = Path(__file__).resolve().parents[1]
RECIPE = REPO / "conda-recipe" / "meta.yaml"


def _load():
    text = RECIPE.read_text()
    stripped = re.sub(r"\{\{.*?\}\}", "PLACEHOLDER", text)
    stripped = "\n".join(
        line for line in stripped.splitlines()
        if not line.strip().startswith("{%")
    )
    return text, yaml.safe_load(stripped)


def test_the_recipe_exists_and_parses():
    _, parsed = _load()
    assert set(parsed) >= {"package", "source", "build", "requirements", "test"}


def _pyproject_dependencies():
    # tomllib is 3.11 and the floor is 3.10, so read the field directly.
    text = (REPO / "pyproject.toml").read_text()
    block = re.search(r"^dependencies = \[(.*?)\]", text, re.S | re.M)
    assert block is not None, "pyproject declares no dependencies"
    return re.findall(r'"([^"]+)"', block.group(1))


def _pyproject_scripts():
    text = (REPO / "pyproject.toml").read_text()
    block = re.search(r"^\[project\.scripts\]\n(.*?)(?=^\[|\Z)",
                      text, re.S | re.M)
    assert block is not None, "pyproject declares no scripts"
    return dict(re.findall(r'(\S+)\s*=\s*"([^"]+)"', block.group(1)))


def test_runtime_dependencies_match_pyproject():
    _, parsed = _load()
    run = parsed["requirements"]["run"]
    for dep in _pyproject_dependencies():
        name = re.split(r"[<>=!\[]", dep)[0].strip()
        assert any(entry.split()[0] == name for entry in run), (
            f"{name} is required by the package but absent from the recipe"
        )
    assert any(entry.startswith("python >=3.10") for entry in run)


def test_the_entry_point_matches():
    text, _ = _load()
    for name, target in _pyproject_scripts().items():
        assert f"{name} = {target}" in text


def test_the_pinned_version_is_a_real_looking_release():
    text, _ = _load()
    version = re.search(r'set version = "([^"]+)"', text)
    assert version is not None
    assert re.fullmatch(r"\d+\.\d+\.\d+", version.group(1))


def test_the_checksum_is_filled_in():
    # A template placeholder here would pass Bioconda's linter and fail its
    # build, so pin that a real 64-hex digest is present.
    text, _ = _load()
    assert re.search(r"sha256: [0-9a-f]{64}\b", text)


def test_the_recipe_says_it_may_lag_pypi():
    # pyproject is at a version PyPI does not yet carry; the recipe must say
    # so rather than look authoritative.
    text, _ = _load()
    assert "PyPI" in text and "Bump" in text

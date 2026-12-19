"""Every ``getattr(obj, "literal", default)`` in the library names a real attribute.

This is the guard for the defect class that produced the phase bug fixed on
2026-12-18. ``transitions.compare`` read ``getattr(report, "compound", ())``
from a ``PhaseReport`` whose attribute has always been ``compound_genes``. The
fallback silenced the mistake, so the lookup returned ``None`` for every gene
for three weeks, and four hand-written tests agreed with it because their fake
report also spelled the attribute ``compound``.

A typo in a ``getattr`` literal cannot be caught by the type checker -- the
whole point of ``getattr`` with a default is that the attribute may be absent
-- and it cannot be caught by a test whose double is built from the same
misspelling. It *can* be caught structurally: the library's duck-typed helpers
accept ``object`` on purpose, but every name they look for should still exist
on some real class in the package.

The test parses ``src/mycoamr`` rather than importing it, so it sees the
literals as written, and it is deliberately coarse: it asserts only that a
name exists *somewhere*, not that it exists on the right type. That is enough
to catch a rename or a typo, which is the failure mode that actually occurred,
without forcing a precise type map onto helpers that are duck-typed by design.
"""

from __future__ import annotations

import ast
import pathlib

import pytest

SRC = pathlib.Path(__file__).resolve().parent.parent / "src" / "mycoamr"

#: Attributes read from objects that are not ours, so they are not expected to
#: appear on any class in this package. Keep this list short and justified --
#: it is the escape hatch, and every entry is a name this test cannot check.
EXTERNAL_ATTRIBUTES = {
    # statsmodels MixedLMResultsWrapper. Verified present on a fitted model;
    # read with a default because the mixed model is an optional dependency
    # and older statsmodels releases did not expose it.
    "converged",
}


def _python_files() -> list[pathlib.Path]:
    return sorted(SRC.rglob("*.py"))


def _defined_attribute_names() -> dict[str, set[str]]:
    """Every attribute name any class in the package defines, to its owners.

    Covers dataclass fields and other annotated class attributes, plain class
    attributes, methods and properties, and ``self.x = ...`` assignments.
    """
    owners: dict[str, set[str]] = {}

    def record(name: str, cls: str) -> None:
        owners.setdefault(name, set()).add(cls)

    for path in _python_files():
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for cls in (n for n in ast.walk(tree) if isinstance(n, ast.ClassDef)):
            for node in cls.body:
                if isinstance(node, ast.AnnAssign) and isinstance(
                    node.target, ast.Name
                ):
                    record(node.target.id, cls.name)
                elif isinstance(node, ast.Assign):
                    for target in node.targets:
                        if isinstance(target, ast.Name):
                            record(target.id, cls.name)
                elif isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef):
                    record(node.name, cls.name)
            for node in ast.walk(cls):
                if isinstance(node, ast.Assign):
                    for target in node.targets:
                        if (
                            isinstance(target, ast.Attribute)
                            and isinstance(target.value, ast.Name)
                            and target.value.id == "self"
                        ):
                            record(target.attr, cls.name)
    return owners


def _getattr_literals() -> list[tuple[pathlib.Path, int, str]]:
    """Every ``getattr(obj, "literal", ...)`` call site in the package."""
    sites: list[tuple[pathlib.Path, int, str]] = []
    for path in _python_files():
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Name)
                and node.func.id == "getattr"
                and len(node.args) >= 2
                and isinstance(node.args[1], ast.Constant)
                and isinstance(node.args[1].value, str)
            ):
                sites.append((path, node.lineno, node.args[1].value))
    return sites


def test_the_scan_finds_the_call_sites() -> None:
    """Guard the guard: if the scan silently finds nothing, it proves nothing."""
    sites = _getattr_literals()
    assert len(sites) > 20, (
        "expected the library's duck-typed helpers to use getattr with string "
        f"literals; the scan found only {len(sites)}, so it is probably broken"
    )
    assert len(_defined_attribute_names()) > 100


@pytest.mark.parametrize("site", _getattr_literals(), ids=lambda s: f"{s[0].name}:{s[1]}:{s[2]}")
def test_getattr_literal_names_a_real_attribute(
    site: tuple[pathlib.Path, int, str],
) -> None:
    path, lineno, attribute = site
    if attribute in EXTERNAL_ATTRIBUTES:
        pytest.skip(f"{attribute!r} belongs to a third-party object")
    owners = _defined_attribute_names()
    assert attribute in owners, (
        f"{path.relative_to(SRC.parent.parent)}:{lineno} reads "
        f"getattr(..., {attribute!r}, <default>), but no class in mycoamr "
        f"defines {attribute!r}. Because the call supplies a default, this "
        "fails silently at runtime and returns the default forever -- the "
        "exact shape of the 2026-12-18 phase bug. Either fix the spelling, or "
        "add the name to EXTERNAL_ATTRIBUTES with a reason if it belongs to a "
        "third-party object."
    )


def test_the_original_phase_bug_would_be_caught() -> None:
    """The regression this file exists for, stated as an executable claim."""
    owners = _defined_attribute_names()
    assert "compound_genes" in owners, "PhaseReport should define compound_genes"
    assert "compound" not in owners, (
        "no class defines a bare 'compound' attribute, so a getattr for it "
        "would be caught by test_getattr_literal_names_a_real_attribute"
    )

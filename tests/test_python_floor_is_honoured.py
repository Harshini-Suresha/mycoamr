"""The code must not use APIs newer than the declared Python floor.

``pyproject.toml`` declares a ``requires-python`` floor. Four example
modules imported ``datetime.UTC``, which is 3.11 and later, while the
floor was 3.10; one of them is imported by a test, so the whole suite
failed to collect on 3.10. Nobody noticed, because every local run used a
newer interpreter and the CI matrix that did catch it was not being read.

The matrix remains the real guard: it runs the suite on the floor itself
and will catch anything this file does not know about. This test is the
cheap, deterministic half -- it names the handful of standard-library
APIs that are easy to reach for and that silently raise the floor, so the
specific mistake cannot come back unnoticed between CI reads.

Scope is deliberately narrow. It greps for imports rather than parsing
semantics, so it proves nothing about correctness; it only pins the known
trap.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SEARCH_ROOTS = ("src", "tests", "examples")

# API -> the first Python version that has it.
VERSION_GATED: dict[str, tuple[int, int]] = {
    "datetime.UTC": (3, 11),
    "tomllib": (3, 11),
    "typing.Self": (3, 11),
    "enum.StrEnum": (3, 11),
    "asyncio.TaskGroup": (3, 11),
    "typing.assert_never": (3, 11),
    "typing.LiteralString": (3, 11),
    "typing.Never": (3, 11),
    "itertools.batched": (3, 12),
    "pathlib.Path.walk": (3, 12),
}

PATTERNS: dict[str, re.Pattern[str]] = {
    "datetime.UTC": re.compile(r"from datetime import [^\n]*\bUTC\b|\bdatetime\.UTC\b"),
    "tomllib": re.compile(r"^\s*import tomllib\b|^\s*from tomllib\b", re.MULTILINE),
    "typing.Self": re.compile(r"from typing import [^\n]*\bSelf\b"),
    "enum.StrEnum": re.compile(r"from enum import [^\n]*\bStrEnum\b|\benum\.StrEnum\b"),
    "asyncio.TaskGroup": re.compile(r"\basyncio\.TaskGroup\b"),
    "typing.assert_never": re.compile(r"from typing import [^\n]*\bassert_never\b"),
    "typing.LiteralString": re.compile(r"from typing import [^\n]*\bLiteralString\b"),
    "typing.Never": re.compile(r"from typing import [^\n]*\bNever\b"),
    "itertools.batched": re.compile(r"\bitertools\.batched\b|from itertools import [^\n]*\bbatched\b"),
    "pathlib.Path.walk": re.compile(r"\.walk\(\s*\)"),
}


def _floor() -> tuple[int, int]:
    """Read the floor without tomllib, which is itself 3.11 and later.

    Parsing pyproject with tomllib would make this very test fail to
    import on the floor it exists to defend -- the same mistake one level
    up. A regex over the one line we need avoids the dependency.
    """
    text = (REPO / "pyproject.toml").read_text(encoding="utf-8")
    match = re.search(
        r"""^\s*requires-python\s*=\s*["'][^"']*?>=\s*(\d+)\.(\d+)""",
        text,
        re.MULTILINE,
    )
    assert match, "cannot read requires-python from pyproject.toml"
    return int(match.group(1)), int(match.group(2))


def _sources() -> list[Path]:
    files: list[Path] = []
    for root in SEARCH_ROOTS:
        files.extend(sorted((REPO / root).rglob("*.py")))
    return [f for f in files if f.name != Path(__file__).name]


def test_requires_python_floor_is_readable() -> None:
    major, minor = _floor()
    assert (major, minor) >= (3, 8), "implausible floor"


def test_no_source_uses_an_api_newer_than_the_floor() -> None:
    floor = _floor()
    sources = _sources()
    assert sources, "found no sources to scan"
    offenders: list[str] = []
    for api, pattern in PATTERNS.items():
        introduced = VERSION_GATED[api]
        if introduced <= floor:
            continue
        for path in sources:
            text = path.read_text(encoding="utf-8")
            if pattern.search(text):
                rel = path.relative_to(REPO)
                offenders.append(
                    f"{rel} uses {api}, which needs "
                    f"{introduced[0]}.{introduced[1]} but the floor is "
                    f"{floor[0]}.{floor[1]}"
                )
    assert not offenders, "; ".join(offenders)


def test_the_scan_would_notice_a_violation() -> None:
    """A regex typo must not make the test above pass vacuously."""
    gated_above_floor = [
        api for api, introduced in VERSION_GATED.items() if introduced > _floor()
    ]
    assert gated_above_floor, "no API in the table is above the floor to test with"
    sample = "from datetime import UTC, datetime\n"
    assert PATTERNS["datetime.UTC"].search(sample), "the datetime.UTC pattern is broken"
    assert not PATTERNS["datetime.UTC"].search("from datetime import datetime, timezone\n")


def test_this_interpreter_is_at_or_above_the_floor() -> None:
    assert sys.version_info[:2] >= _floor()

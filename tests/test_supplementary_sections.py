"""The main text's supplementary pointers must resolve to real sections.

Before this test existed the main paper printed a list of ten supplementary
sections and referred to S3, S7, S8 and S10 in prose, while the supplementary
document had no numbered sections at all. Every one of those four pointers
was dangling, and nothing caught it: the supplementary is not compiled by the
figure gate and its structure was never compared with the list.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

LATEX = Path(__file__).resolve().parents[1] / "manuscript" / "latex"
MAIN = LATEX / "main_original_paper.tex"
SUPP = LATEX / "supplementary_original_paper.tex"


def _promised() -> dict[int, str]:
    """The S-numbered list the main text prints for the reader."""
    text = MAIN.read_text(encoding="utf-8")
    out = {}
    for m in re.finditer(r"\\item\s+\\textbf\{S(\d+)\}\s*(.+?)(?=\n\s*\\item|\n\s*\\end\{)",
                         text, re.S):
        out[int(m.group(1))] = " ".join(m.group(2).split())
    return out


def _delivered() -> dict[int, str]:
    """The sections the supplementary actually defines."""
    text = SUPP.read_text(encoding="utf-8")
    out = {}
    for m in re.finditer(r"\\section\{(.+?)\}\s*\n\\label\{sec:s(\d+)\}", text, re.S):
        out[int(m.group(2))] = " ".join(m.group(1).split())
    return out


def test_every_promised_section_exists() -> None:
    promised, delivered = _promised(), _delivered()
    assert promised, "the main text no longer prints an S-numbered list"
    missing = sorted(set(promised) - set(delivered))
    assert not missing, (
        f"main text promises S{missing} but the supplementary does not define "
        f"them; it defines {sorted(delivered)}"
    )


def test_no_unlisted_supplementary_sections() -> None:
    promised, delivered = _promised(), _delivered()
    extra = sorted(set(delivered) - set(promised))
    assert not extra, (
        f"supplementary defines S{extra}, which the main text never lists, so "
        "a reader has no way to find them"
    )


def test_numbering_is_contiguous_from_one() -> None:
    delivered = _delivered()
    assert sorted(delivered) == list(range(1, len(delivered) + 1)), (
        f"S-numbers must run 1..N with no gaps; got {sorted(delivered)}. A "
        "numbered methods section ahead of S1 shifts every later section."
    )


@pytest.mark.parametrize("pattern", [r"Supplementary Section~?S(\d+)", r"Section~S(\d+)"])
def test_prose_pointers_resolve(pattern: str) -> None:
    delivered = _delivered()
    cited = {int(n) for n in re.findall(pattern, MAIN.read_text(encoding="utf-8"))}
    dangling = sorted(cited - set(delivered))
    assert not dangling, (
        f"main text points at Supplementary S{dangling}, which do not exist"
    )


def test_titles_match_the_printed_list() -> None:
    """A pointer that resolves to the wrong topic is worse than a dangling one."""
    promised, delivered = _promised(), _delivered()

    def words(s: str) -> set[str]:
        s = re.sub(r"\\textit\{|\\[a-zA-Z]+|[{}\\,:]", " ", s).lower()
        return {w for w in s.split() if len(w) > 3}

    for n in sorted(set(promised) & set(delivered)):
        shared = words(promised[n]) & words(delivered[n])
        assert shared, (
            f"S{n} is listed as {promised[n]!r} but defined as "
            f"{delivered[n]!r}; the pointer resolves to the wrong topic"
        )

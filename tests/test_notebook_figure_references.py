"""Figure numbers and cross-references in the two notebooks must be generated.

Both notebooks number nine figures and refer to them from the prose. The
numbers started out hand-written in both, and a hand-written number is wrong
the moment a figure is inserted ahead of it. That is not hypothetical: a
reference reading "Figure 5" once sat 29 characters before the Figure 4 chunk,
and it was caught only by measuring the distance from each reference to each
chunk, not by reading.

Both are now generated, by different mechanisms, because the two formats offer
different things:

* The R vignette renders through ``bookdown::html_document2``, which numbers a
  figure from its chunk label and resolves ``\\@ref(fig:label)`` against it. A
  reference to a label that does not exist renders as ``??`` rather than
  failing, so a silent break is possible and worth a test.
* The notebook has no such mechanism. Its ``show()`` helper takes the caption
  as an argument and prefixes it with a number drawn from a counter, so the
  number is the figure's real position by construction. What a test can still
  add is that no caption escaped back into hand-written markdown.

Scope is narrow and worth stating. This parses source text, not rendered
output: it proves the references point at labels that exist and that no
hand-written number has crept back in. It does not prove a reference points at
the *right* figure -- only that the number is no longer something a human
typed. The renders themselves remain the real check.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

NOTEBOOKS = Path(__file__).resolve().parent.parent / "notebooks"
RMD = NOTEBOOKS / "mycoamr_in_r.Rmd"
IPYNB = NOTEBOOKS / "zygosity_aware_annotation.ipynb"
EXPECTED_FIGURES = 9

# A chunk header: ```{r label, opt=...}
CHUNK = re.compile(r"^```\{r ([A-Za-z0-9/-]+)([^}]*)\}\n(.*?)\n```", re.S | re.M)


def _chunks() -> list[tuple[str, str, str]]:
    return CHUNK.findall(RMD.read_text())


@pytest.mark.skipif(not RMD.exists(), reason="R vignette not in this checkout")
def test_r_cross_references_name_real_chunks() -> None:
    """Every \\@ref(fig:x) must name a labelled chunk, or it renders as ``??``."""
    text = RMD.read_text()
    labels = {label for label, _, _ in _chunks()}
    referenced = set(re.findall(r"\\@ref\(fig:([A-Za-z0-9/-]+)\)", text))
    assert referenced, "the vignette should cross-reference its figures"
    missing = sorted(referenced - labels)
    assert not missing, f"\\@ref() names chunks that do not exist: {missing}"


@pytest.mark.skipif(not RMD.exists(), reason="R vignette not in this checkout")
def test_r_figure_numbers_are_not_hand_written() -> None:
    """bookdown supplies the number; a literal one would duplicate or contradict it."""
    text = RMD.read_text()
    # Strip the cross-references themselves -- "Figure \@ref(fig:x)" is correct
    # and contains no literal number.
    stripped = re.sub(r"Figure \\@ref\(fig:[A-Za-z0-9/-]+\)", "", text)
    literal = re.findall(r"\*\*Figure \d+\.|\(Figure \d+\)|Figure \d+ shows", stripped)
    assert not literal, f"hand-written figure numbers found: {literal}"


@pytest.mark.skipif(not RMD.exists(), reason="R vignette not in this checkout")
def test_r_figures_carry_a_caption_and_a_description() -> None:
    """fig.cap is what makes bookdown number a figure; fig.alt is its alt text."""
    captioned = [label for label, opts, _ in _chunks() if "fig.cap" in opts]
    described = [label for label, opts, _ in _chunks() if "fig.alt" in opts]
    assert len(captioned) == EXPECTED_FIGURES, captioned
    assert sorted(captioned) == sorted(described), (
        f"captioned but not described: {sorted(set(captioned) - set(described))}"
    )


@pytest.mark.skipif(not IPYNB.exists(), reason="notebook not in this checkout")
def test_notebook_captions_come_from_the_helper() -> None:
    """Captions must be show() arguments, not hand-written markdown cells."""
    cells = json.loads(IPYNB.read_text())["cells"]
    stray = [
        i
        for i, c in enumerate(cells)
        if c["cell_type"] == "markdown"
        and re.match(r"\*\*Figure \d+\.", "".join(c["source"]))
    ]
    assert not stray, f"hand-written caption cells remain at {stray}"


@pytest.mark.skipif(not IPYNB.exists(), reason="notebook not in this checkout")
def test_notebook_figures_are_described_and_captioned() -> None:
    """Each show() call passes a description and a caption, both non-empty."""
    cells = json.loads(IPYNB.read_text())["cells"]
    calls = []
    for c in cells:
        if c["cell_type"] != "code":
            continue
        src = "".join(c["source"])
        if "def show(" in src:
            continue
        calls += re.findall(r"show\(fig,\s*(.*?)\)\n", src + "\n", re.S)
    assert len(calls) == EXPECTED_FIGURES, f"expected 9 show() calls, found {len(calls)}"
    for args in calls:
        quoted = re.findall(r"'((?:[^'\\]|\\.)*)'", args)
        assert len(quoted) == 2, f"show() needs a description and a caption: {args!r}"
        assert all(len(q.strip()) > 20 for q in quoted), f"stub text in {args!r}"

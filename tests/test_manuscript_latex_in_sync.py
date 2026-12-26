"""The LaTeX is hand-maintained, so it can silently contradict the markdown.

There is no generator: `manuscript/latex/*.tex` is edited by hand beside
`manuscript/bioinformatics_draft.md`, and nothing checked that a claim
corrected in one was corrected in the other. It had already drifted -- the
markdown's Motivation was narrowed for Jay et al. 2026 while both .tex files
still carried the unqualified wording, and the extended dosage states were
qualified in the markdown first.

These tests pin only load-bearing claims: wording whose absence from the
submission source would mean submitting something the markdown already
retracts. They deliberately do not diff the documents, which differ in
structure by design.
"""

from __future__ import annotations

import pathlib
import re

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
#: Both paper-length markdown documents are checked. bioinformatics_draft.md is
#: the long draft; bioinformatics_original_paper.md is the submission source and
#: is what main_original_paper.tex is now a rendering of. Pinning only the long
#: draft left the submission pair unguarded, which is the drift these tests
#: exist to catch.
MARKDOWN_DOCS = (
    ROOT / "manuscript" / "bioinformatics_draft.md",
    ROOT / "manuscript" / "bioinformatics_original_paper.md",
)
LATEX = (
    ROOT / "manuscript" / "latex" / "main.tex",
    ROOT / "manuscript" / "latex" / "main_original_paper.tex",
)


def _flat(text: str) -> str:
    """Whitespace-insensitive: these documents hard-wrap at different widths,
    so a phrase can straddle a newline in one and not the other."""
    return re.sub(r"\s+", " ", text).lower()


def _texts() -> list[tuple[str, str]]:
    out = [
        (m.name, _flat(m.read_text(encoding="utf-8")))
        for m in MARKDOWN_DOCS
        if m.exists()
    ]
    for p in LATEX:
        if p.exists():
            out.append((p.name, _flat(p.read_text(encoding="utf-8"))))
    return out


@pytest.mark.parametrize("name,text", _texts())
def test_dosage_states_are_never_claimed_to_identify_copy_number(
    name: str, text: str
) -> None:
    """Measured at 0.009 accuracy for copy-number-identifiable states at CN=4.

    See data/validation/extended_dosage_calibration.md. Any document that
    introduces the extended states must also say they are fractions.
    """
    if "1/3, 2/3" not in text:
        pytest.skip(f"{name} does not introduce the extended states")
    assert "not a copy number" in text, (
        f"{name} introduces extended dosage states without the measured "
        "qualification that they name a fraction, not a copy number"
    )


@pytest.mark.parametrize("name,text", _texts())
def test_zygosity_is_not_claimed_unexamined(name: str, text: str) -> None:
    """Jay et al. 2026 described it; the claim narrowed to the database.

    A document asserting that nothing records zygosity must also acknowledge
    the population survey that described it, or it overclaims novelty
    against the group that maintains FungAMR.
    """
    if "none for zygosity" not in text:
        pytest.skip(f"{name} does not make the database claim")
    assert "jay" in text, (
        f"{name} claims zygosity is unrecorded without citing Jay et al. "
        "2026, which describes it across 1,153 isolates"
    )


@pytest.mark.parametrize("name,text", _texts())
def test_no_cross_species_telomere_confirmation_is_claimed(
    name: str, text: str
) -> None:
    """v1.21 returned burden +0.044 at Holm p = 1.0 under both nulls.

    The direction replicated; the registered test did not. Any document
    that raises the v1.21 prediction must also carry its outcome, or it
    implies a confirmation the data do not support.
    """
    if "v1.21" not in text:
        pytest.skip(f"{name} does not mention the registered prediction")
    assert "did not confirm" in text, (
        f"{name} raises the v1.21 cross-species prediction without its "
        "outcome; it did not confirm (Holm p = 1.0 under both nulls)"
    )

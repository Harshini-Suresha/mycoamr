"""Every \\cite key must resolve, and the built PDFs must contain no [? ].

This test exists because the check it replaces was broken for weeks. The old
audit grepped the rendered text for the literal string "[?]" and reported
"0 unresolved [?]" on every run. tectonic renders an undefined citation as
"[? ]" -- with a space before the bracket -- so the grep matched nothing and
0 meant "my pattern is wrong", not "the document is clean". A real undefined
citation (`poplin2018gatk`, cited in Supplementary S1 with no entry in
references.bib) sat in the submission PDF the whole time and was reported as
clean. Hence two independent checks here, neither depending on the other:

  1. source-level -- every key in a \\cite/\\citep/\\citet resolves to an
     @entry in references.bib. Catches the fault without building anything.
  2. render-level -- the built PDFs contain no "[?" inside brackets, matched
     with optional whitespace so the spacing cannot hide it again.

The render check skips when the PDF is absent or pdftotext is missing, so a
checkout without a LaTeX toolchain still runs the source check, which is the
one that would have caught this.
"""

from __future__ import annotations

import pathlib
import re
import shutil
import subprocess

import pytest

LATEX = pathlib.Path(__file__).resolve().parent.parent / "manuscript" / "latex"
TEX = ("main_original_paper.tex", "supplementary_original_paper.tex")
PDFS = ("main_original_paper.pdf", "supplementary.pdf")

CITE = re.compile(r"\\cite[tp]?\*?(?:\[[^\]]*\])*\{([^}]*)\}")
ENTRY = re.compile(r"@\w+\{([^,]+),")
# "[?]", "[? ]", "[ ?]" -- any undefined-citation rendering.
UNDEFINED = re.compile(r"\[\s*\?\s*\]")


def _bib_keys() -> set[str]:
    return {m.group(1).strip() for m in ENTRY.finditer((LATEX / "references.bib").read_text())}


def _cited(name: str) -> set[str]:
    path = LATEX / name
    if not path.exists():
        pytest.skip(f"{name} absent")
    keys: set[str] = set()
    for m in CITE.finditer(path.read_text()):
        keys.update(k.strip() for k in m.group(1).split(",") if k.strip())
    return keys


@pytest.mark.parametrize("name", TEX)
def test_every_cited_key_is_in_the_bibliography(name: str) -> None:
    missing = sorted(_cited(name) - _bib_keys())
    assert not missing, f"{name} cites keys with no entry in references.bib: {missing}"


def test_the_gatk_key_specifically_resolves() -> None:
    """The regression this file was written for; named so a re-break is obvious."""
    assert "poplin2018gatk" in _bib_keys()
    assert "poplin2018deepvariant" in _bib_keys()
    assert "poplin2018gatk" != "poplin2018deepvariant"


@pytest.mark.parametrize("name", PDFS)
def test_built_pdf_has_no_undefined_citation_marker(name: str) -> None:
    pdf = LATEX / name
    if not pdf.exists():
        pytest.skip(f"{name} not built")
    if shutil.which("pdftotext") is None:
        pytest.skip("pdftotext unavailable")
    text = subprocess.run(
        ["pdftotext", str(pdf), "-"], capture_output=True, text=True, check=False
    ).stdout
    hits = UNDEFINED.findall(text)
    assert not hits, f"{name} renders {len(hits)} undefined citation(s): {hits[:5]}"


def test_the_pattern_matches_what_tectonic_actually_emits() -> None:
    """Guards the guard: the old check missed '[? ]', so pin every spelling."""
    for rendering in ("[?]", "[? ]", "[ ?]", "[ ? ]"):
        assert UNDEFINED.search(rendering), rendering
    for innocent in ("[2]", "[12, 13]", "what? [4]", "[?x]"):
        assert not UNDEFINED.search(innocent), innocent

# --- broken \ref, which renders differently from a broken \cite -------------
# Moving Section 3.2 into the Supplementary Material left a \ref pointing at a
# label defined in the main document. A separate LaTeX document cannot resolve
# it, so it rendered as "??" -- and the citation checks above did not see it,
# because an undefined reference is not an undefined citation. tectonic also
# emitted no warning either build. Hence an explicit check.

BROKEN_REF = "??"


@pytest.mark.parametrize("name", PDFS)
def test_built_pdf_has_no_broken_reference(name: str) -> None:
    pdf = LATEX / name
    if not pdf.exists():
        pytest.skip(f"{name} not built")
    if shutil.which("pdftotext") is None:
        pytest.skip("pdftotext unavailable")
    text = subprocess.run(
        ["pdftotext", str(pdf), "-"], capture_output=True, text=True, check=False
    ).stdout
    assert BROKEN_REF not in text, f"{name} renders a broken \\ref as '??'"


def test_the_supplementary_does_not_reference_main_document_labels() -> None:
    """A supplementary built on its own cannot resolve the main text's labels."""
    supp = (LATEX / "supplementary_original_paper.tex")
    if not supp.exists():
        pytest.skip("supplementary absent")
    main_labels = set(
        re.findall(r"\\label\{(sec:(?!s\d)[^}]*)\}", (LATEX / "main_original_paper.tex").read_text())
    )
    referenced = set(re.findall(r"\\ref\{([^}]*)\}", supp.read_text()))
    leaked = sorted(main_labels & referenced)
    assert not leaked, f"supplementary references main-document labels: {leaked}"

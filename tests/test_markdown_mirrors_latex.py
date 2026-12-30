"""The markdown and the LaTeX must not disagree about retracted claims.

These two files are the same paper. The existing sync test pins load-bearing
claims and SKIPS when a trigger phrase is absent, which is right for section
moves but means a claim can be corrected in one file and left standing in the
other without any test noticing. That happened: "roughly fourfold", "about 3.9
times" and "0.381 rather than 0.097" were corrected in the LaTeX after v1.51
showed they compared two different cohorts, and sat in the markdown for a
further four commits.

So this test does not check that the files match -- they legitimately differ
in markup, wrapping and apparatus. It checks that specific retracted wordings
appear in NEITHER. Each entry is a claim this project has established is wrong;
re-introducing one in either file is a regression whatever else changed.
"""

from __future__ import annotations

import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
MD = ROOT / "manuscript" / "bioinformatics_original_paper.md"
TEX = ROOT / "manuscript" / "latex" / "main_original_paper.tex"

#: wording -> why it is wrong, quoted back in the failure
RETRACTED = {
    "complete truth set": (
        "named a report retained as history (six labels) while the shipped "
        "truth set evaluates 60 rows and 18 variant labels"),
    "roughly fourfold": (
        "divides the unresolved fraction by 0.097, a value measured on a "
        "different and laboratory-adjacent cohort; NCYC 4144's own resolved "
        "fraction is 0.2959 and the within-strain ratio is 1.29"
    ),
    "3.9 times": (
        "same cross-cohort comparison; the within-genome gap is +0.08 in each "
        "of the three genomes with assembly truth"
    ),
    "0.381 rather than 0.097": (
        "compares one strain's unresolved pairs against another cohort's "
        "resolved pairs"
    ),
    "the instrument has not": (
        "v1.50 validated the phasing instrument against long-read haplotype "
        "assemblies at 99.87% agreement on 312,655 pairs"
    ),
}


@pytest.mark.parametrize("doc", [MD, TEX], ids=["markdown", "latex"])
@pytest.mark.parametrize("phrase", sorted(RETRACTED))
def test_retracted_wording_is_absent(doc: pathlib.Path, phrase: str) -> None:
    if not doc.exists():
        pytest.skip(f"{doc.name} absent")
    assert phrase not in doc.read_text(), (
        f"{doc.name} still contains the retracted claim {phrase!r}: "
        f"{RETRACTED[phrase]}"
    )


@pytest.mark.parametrize(
    "phrase",
    ["+0.0785", "+0.0810", "0.2959"],
)
def test_the_replacement_claim_is_present_in_both(phrase: str) -> None:
    """The correction must actually be stated, not merely the error removed."""
    for doc in (MD, TEX):
        if not doc.exists():
            pytest.skip(f"{doc.name} absent")
        assert phrase in doc.read_text(), f"{doc.name} omits {phrase!r}"

"""Check that every headline number in the manuscript traces to an artefact.

The manuscript has been rewritten many times, and its abstract now carries
roughly a dozen specific figures. Each is quoted from an analysis that ran at
some point, but nothing until now checked that the figure in the text still
equals the figure in the committed artefact it came from. That is exactly the
drift a reviewer finds and an author does not.

This script does not recompute anything. It asks a narrower and more useful
question: **for each headline number, is there a committed artefact in this
repository that contains it?** A number with no such artefact cannot be
defended if challenged, whether it is wrong or merely undocumented, and that
is the finding worth having.

The claims are listed explicitly rather than scraped by regular expression, so
that what is being checked is a deliberate list someone can read and argue
with, and so a number that quietly disappears from the text is caught too.

    python examples/audit_manuscript_provenance.py
    python examples/audit_manuscript_provenance.py --verbose

Exits 1 if any claim is missing from the manuscript or untraceable.
"""

from __future__ import annotations

import argparse
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
MANUSCRIPT = ROOT / "manuscript" / "bioinformatics_original_paper.md"
LATEX = ROOT / "manuscript" / "latex" / "main_original_paper.tex"
# A claim moved into the Supplementary Material is still in the manuscript.
# Searching the main text alone reported two claims as untraceable the
# moment Section 3.2 moved to S13, which is a property of where the prose
# sits rather than of whether the number has an artefact behind it.
LATEX_SUPP = ROOT / "manuscript" / "latex" / "supplementary_original_paper.tex"
SEARCH_ROOTS = [ROOT / "data" / "validation", ROOT / "data" / "fan2023"]

#: (label, the string as it must appear in the manuscript, the forms an
#: artefact may spell it in). A claim is traced if any form is found.
CLAIMS: list[tuple[str, str, tuple[str, ...]]] = [
    ("trans asymptote", "0.097", ("0.097",)),
    ("assumed trans prior", "0.5", ("0.5",)),
    ("read-resolved pairs", "12 890 743", ("12890743", "12,890,743")),
    ("held-out error cut", "56%", ("56.1", "0.561")),
    ("conversion tract", "100 kb", ("100000", "100_000", "100 kb")),
    ("ECE lower", "0.003", ("0.003",)),
    ("ECE upper", "0.011", ("0.011",)),
    ("two-caller sites", "81 811", ("81811", "81,811")),
    ("hard-call disagreement", "6.3%", ("6.3", "0.063")),
    ("posterior agreement", "98.9%", ("98.9", "0.989")),
    ("v1.40 isolates", "28 of 28", ("28",)),
    ("v1.40 mean Brier difference", "0.0172", ("0.0172", "0.017176")),
    ("v1.40 CI lower", "0.0168", ("0.0168", "0.016845")),
    ("v1.40 CI upper", "0.0176", ("0.0176", "0.017569")),
    # The two replication arms. Added when they were scored, so the numbers
    # the abstract now leads with are traced like every other headline figure.
    ("v1.42 pooled asymptote", "0.1083", ("0.1083", "0.10829", "0.108290")),
    ("v1.42 pairs", "765 719", ("765719", "765,719")),
    ("v1.41 pooled asymptote", "0.1908", ("0.1908", "0.19078", "0.190785")),
    ("v1.41 pairs", "1 979 816", ("1979816", "1,979,816")),
    ("v1.38 cohort size", "119", ("119",)),
    ("v1.38 MDE", "1.125", ("1.125",)),
    # v1.54, exploratory. Traced like everything else precisely BECAUSE it is
    # the one unregistered number the paper reports as a positive: a reader
    # should be able to find where it came from without taking our word.
    ("v1.54 stratum effect", "+1.70", ("1.70", "1.698", "1.6976")),
    ("v1.54 stratum CI lower", "+0.78", ("0.78", "0.780", "0.7796")),
    ("v1.54 stratum CI upper", "+2.67", ("2.67", "2.673", "2.6729")),
    ("v1.54 stratum size", "30", ("30",)),
    ("v1.54 pooled-frame estimate", "+0.70", ("0.70", "0.700", "0.7001")),
    ("v1.54 intermediate carriers", "47 of 104", ("47",)),
]


def _norm(s: str) -> str:
    """Strip the spellings LaTeX and Markdown disagree on."""
    s = re.sub(r"\\[,!;]", "", s)        # thin and negative spaces
    s = s.replace("\\%", "%")            # escaped percent
    return re.sub(r"[\s,]", "", s)


def artefacts() -> list[pathlib.Path]:
    out: list[pathlib.Path] = []
    for root in SEARCH_ROOTS:
        if root.exists():
            out += [p for p in root.rglob("*")
                    if p.is_file() and p.suffix in {".json", ".md", ".tsv"}]
    return sorted(out)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verbose", action="store_true",
                    help="list every artefact each claim was found in")
    args = ap.parse_args()

    if not MANUSCRIPT.exists():
        print(f"missing manuscript: {MANUSCRIPT}", file=sys.stderr)
        return 1
    text = MANUSCRIPT.read_text()
    tex = LATEX.read_text() if LATEX.exists() else ""
    tex += LATEX_SUPP.read_text() if LATEX_SUPP.exists() else ""

    files = artefacts()
    blobs = {}
    for p in files:
        try:
            blobs[p] = p.read_text(errors="replace")
        except OSError:
            continue
    print(f"searching {len(blobs)} committed artefacts "
          f"under {', '.join(r.name for r in SEARCH_ROOTS)}\n")

    bad = 0
    for label, in_text, forms in CLAIMS:
        in_md = in_text in text
        # The LaTeX mirror spells the same number differently: thin spaces
        # as "\,", and percent as "\%". Normalise both sides to digits and
        # bare punctuation before comparing, or every percentage in the
        # abstract reports as drift -- which is exactly what this checker did
        # on its first run, and the drift was the checker's.
        in_tex = (not tex) or _norm(in_text) in _norm(tex)
        hits = [p for p, b in blobs.items()
                if any(f in b for f in forms)]
        status = "ok"
        if not in_md:
            status, bad = "NOT IN MANUSCRIPT", bad + 1
        elif not hits:
            status, bad = "UNTRACEABLE", bad + 1
        elif not in_tex:
            status, bad = "NOT IN LATEX MIRROR", bad + 1
        print(f"  {status:<20} {label:<32} {in_text:<12} "
              f"{len(hits)} artefact(s)")
        if args.verbose and hits:
            for p in hits[:4]:
                print(f"{'':<23}  - {p.relative_to(ROOT)}")
            if len(hits) > 4:
                print(f"{'':<23}  - ... and {len(hits) - 4} more")

    print(f"\n{len(CLAIMS) - bad} of {len(CLAIMS)} claims traced")
    if bad:
        print("A claim that is UNTRACEABLE is not necessarily wrong; it is "
              "undocumented, which is the problem.", file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Check every reference's title against the DOI registry.

Six of this manuscript's fifteen references once carried titles that did not
match their DOI, two of them with wrong author first names and one crediting
a three-author paper to a "consortium". A reviewer who spot-checks two
references would have hit one. Nothing in a LaTeX build catches this: the
citation resolves, the bibliography renders, and the entry is simply wrong.

This resolves each DOI through doi.org (which redirects to the registration
agency's metadata) and compares the registered title to the one in the .bib,
reporting any that disagree. Only the DOI is sent; no local data leaves.

Usage: python examples/check_references.py [--bib PATH] [--threshold 0.9]
"""

from __future__ import annotations

import argparse
import difflib
import json
import pathlib
import re
import subprocess
import sys

BIB = pathlib.Path(__file__).resolve().parent.parent / "manuscript" / "latex" / "references.bib"
ACCEPT = "Accept: application/vnd.citationstyles.csl+json"


def normalise(title: str) -> str:
    """Strip LaTeX and HTML markup so the comparison is about words."""
    title = re.sub(r"<[^>]+>", "", title)
    title = re.sub(r"\\it |\\emph|[{}\\]", "", title)
    return re.sub(r"\s+", " ", title).strip().lower()


def registered_title(doi: str, timeout: int) -> str | None:
    out = subprocess.run(
        ["curl", "-sL", "-H", ACCEPT, "--max-time", str(timeout), f"https://doi.org/{doi}"],
        capture_output=True,
        text=True,
        check=False,
    )
    try:
        title = json.loads(out.stdout).get("title")
    except (json.JSONDecodeError, AttributeError):
        return None
    if isinstance(title, list):
        title = title[0] if title else None
    return title if isinstance(title, str) else None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bib", type=pathlib.Path, default=BIB)
    parser.add_argument("--threshold", type=float, default=0.90)
    parser.add_argument("--timeout", type=int, default=25)
    args = parser.parse_args(argv)

    text = args.bib.read_text()
    problems = 0
    for key, body in re.findall(r"@\w+\{([^,]+),(.*?)\n\}", text, re.S):
        doi = re.search(r"doi\s*=\s*\{([^}]+)\}", body)
        mine = re.search(r"title\s*=\s*\{(.*?)\},\n", body, re.S)
        if not doi or not mine:
            print(f"{key:<24} no DOI to check against")
            continue
        theirs = registered_title(doi.group(1).strip(), args.timeout)
        if theirs is None:
            print(f"{key:<24} DOI did not resolve")
            problems += 1
            continue
        ratio = difflib.SequenceMatcher(None, normalise(mine.group(1)), normalise(theirs)).ratio()
        if ratio >= args.threshold:
            print(f"{key:<24} ok")
        else:
            problems += 1
            print(f"{key:<24} MISMATCH ({ratio:.2f})\n    bib:        {normalise(mine.group(1))}\n    registered: {normalise(theirs)}")
    print(f"\n{problems} reference(s) disagree with the registry")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())

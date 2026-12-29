"""Generate a Colab notebook from the working v1.40 retry kernel.

    python colab/make_colab_notebook.py [SRR... ...]

Everything that was hard to get right is reused rather than rewritten: the
containerless DeepVariant install (micromamba, GNU parallel, and the zipapp
PYTHON_BINARY patch), the pinned SRA toolkit, the prefetch/fasterq-dump fetch,
alignment and calling. Only two things differ from Kaggle:

* the reference comes from NCBI instead of a dataset mount, with a digest
  assert so it cannot silently be a different build;
* results are zipped and downloaded instead of written to /kaggle/working,
  because Colab has no output store and mounting Drive is what broke the
  earlier attempt.

With no accessions given the RUNS list is left empty for the user to fill in.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SRC = REPO / "kaggle" / "v140_retry_1" / "deepvariant.ipynb"
CELLS = REPO / "colab"
OUT = CELLS / "v140_colab.ipynb"


def main(argv: list[str]) -> int:
    runs = [a for a in argv if re.fullmatch(r"[SED]RR\d+", a)]
    if len(runs) != len(argv):
        raise SystemExit(f"not run accessions: {[a for a in argv if a not in runs]}")

    nb = json.loads(SRC.read_text())
    cells = nb["cells"]
    if "ctrop.fa not found under /kaggle/input" not in "".join(cells[2]["source"]):
        raise SystemExit("cell 2 is not the Kaggle reference-locating cell")
    cells[2]["source"] = [(CELLS / "ref_cell.py.txt").read_text()]

    # The Kaggle cell just replaced was the only consumer of `glob` in the
    # setup cell, so leaving that import makes it unused until the DeepVariant
    # cell re-imports it, which is ruff F811 and would fail CI. Drop it here:
    # the DeepVariant cell imports glob and runs before anything needs it.
    c1 = "".join(cells[1]["source"])
    if "import glob, os," in c1:
        cells[1]["source"] = [c1.replace("import glob, os,", "import os,", 1)]


    # The run list. The kernel defines RUNS in TWO cells and the later one
    # wins, so every occurrence is rewritten and then checked; setting only the
    # first is a bug that already shipped once in the Kaggle retry kernel.
    lit = ("RUNS = [\n"
           + "".join(f'    "{r}",\n' for r in runs)
           + ("" if runs else "    # paste accessions here, one per line\n")
           + "]")
    rewritten = 0
    for cell in cells:
        if cell["cell_type"] != "code":
            continue
        body = "".join(cell["source"])
        if re.search(r"^RUNS = \[", body, re.M):
            body, n = re.subn(r"^RUNS = \[[^\]]*\]", lit, body, flags=re.M)
            cell["source"] = [body]
            rewritten += n
    if rewritten == 0:
        raise SystemExit("no RUNS definition found in the kernel")
    cells[1]["source"] = ["".join(cells[1]["source"]).rstrip()
                          + "\nprint('isolates:', ' '.join(RUNS)"
                            " or '(none - fill in RUNS)')\n"
                            "assert RUNS, 'fill in RUNS before running'\n"]

    # The cleanup comment names Kaggle's disk cap; Colab's /content is smaller
    # still (~70-110 GB, less on a free runtime), so the deletion matters more,
    # not less. Reword rather than leave a stale platform reference behind.
    for cell in cells:
        if cell["cell_type"] != "code":
            continue
        body = "".join(cell["source"])
        if "/kaggle/working is capped" in body:
            new_note = ("# Colab's /content is limited and smaller on a free "
                        "runtime, so full-length FASTQs and the")
            cell["source"] = [body.replace(
                "# /kaggle/working is capped near 20 GB; full-length FASTQs and the",
                new_note, 1)]

    cells.append({"cell_type": "code", "metadata": {}, "execution_count": None,
                  "outputs": [], "source": [(CELLS / "download_cell.py.txt").read_text()]})

    cells[0]["source"] = [(
        "# mycoamr - v1.40 orthogonal calling on Colab\n\n"
        "Generated from `kaggle/v140_retry_1` by `colab/make_colab_notebook.py`;\n"
        "edit that, not this. Reads come from **NCBI SRA**, not ENA, because every\n"
        "fetch failure in this project has been ENA's.\n\n"
        "**Run this in your own browser.** It never mounts Drive: the earlier Colab\n"
        "attempt failed on a blocked OAuth pop-up. Keep the tab open; a free runtime\n"
        "stops when the tab closes. Fill in `RUNS`, then Runtime > Run all, and the\n"
        "last cell downloads a zip of the VCFs.\n")]

    nb["metadata"] = {"accelerator": "None",
                      "colab": {"provenance": [], "toc_visible": True},
                      "kernelspec": {"display_name": "Python 3", "name": "python3"},
                      "language_info": {"name": "python"}}
    OUT.write_text(json.dumps(nb, indent=1) + "\n")

    body = "".join("".join(c["source"]) for c in cells if c["cell_type"] == "code")
    defs = [sorted(set(re.findall(r"SRR\d+", m.group(1))))
            for m in re.finditer(r"RUNS = \[([^\]]*)\]", body)]
    if not defs or any(d != sorted(runs) for d in defs):
        raise SystemExit(f"RUNS definitions disagree: {defs}")
    print(f"  {len(defs)} RUNS definition(s), all equal")
    for probe, why in [("prefetch --max-size", "lost the SRA fetch"),
                       ("fasterq-dump", "lost the SRA extraction"),
                       ("run_deepvariant", "lost DeepVariant"),
                       ("PYTHON_BINARY", "lost the zipapp interpreter patch"),
                       ("ab3ff7d089c5089d", "lost the reference digest check"),
                       ("v140_colab_vcfs.zip", "lost the download step")]:
        if probe not in body:
            raise SystemExit(f"generated notebook {why}")
    if "/kaggle/input" in body or "/kaggle/working" in body:
        raise SystemExit("generated notebook still refers to Kaggle paths")
    # Check code, not prose: the download cell explains in a comment why Drive
    # is not mounted, and a substring test on the whole body flags that comment.
    code_only = "\n".join(line for line in body.split("\n")
                          if not line.lstrip().startswith("#"))
    if "drive.mount" in code_only or "from google.colab import drive" in code_only:
        raise SystemExit("generated notebook mounts Drive")
    print(f"{OUT.relative_to(REPO)}: {len(cells)} cells, "
          f"{len(runs)} accession(s) prefilled")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

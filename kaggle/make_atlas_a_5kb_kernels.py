"""Generate the 5-kb sensitivity kernels for the C. albicans atlas, partition A.

``data/validation/window_sensitivity/`` shows the concentration holds at 10,
20 and 50 kb, and ANALYSIS_PLAN.md records that 5 kb is *not evaluable* from
the committed 10-kb tables: splitting a count would invent data. It requires
re-calling from reads, which the deposited workflow provides. These kernels
do that re-call over the frozen partition-A run list.

Nothing else changes. The template is ``kaggle/loh_atlas_a/loh_atlas.ipynb``
with ``WINDOW`` set to 5,000; every window-dependent line of the pipeline
already reads ``WINDOW`` (the depth aggregation, the VCF binning and the
80%-of-true-length assessability test), so no other code differs. The 45-run
list is split across two kernels, disjoint and in the template's order, so
the union is the same 45 runs and the two fit the free concurrency slots.
The outputs are a sensitivity: they are not a new partition and do not
replace the registered 10-kb atlas.

Run from the repository root; it writes ``kaggle/loh_atlas_a_5kb_<n>/`` and
pushes nothing.
"""

from __future__ import annotations

import json
import pathlib
import re

REPO = pathlib.Path(__file__).resolve().parent.parent
TEMPLATE = REPO / "kaggle" / "loh_atlas_a" / "loh_atlas.ipynb"
USERNAME = "harshinisuresha"
KERNELS = 2
WINDOW = 5_000


def build(index: int, runs: list[tuple[str, str]]) -> dict:
    notebook = json.loads(TEMPLATE.read_text())
    for cell in notebook["cells"]:
        if cell["cell_type"] != "code":
            continue
        text = "".join(cell["source"])
        if "RUN_STUDY = [" not in text:
            continue
        run_lines = "\n".join(f'    ("{run}", "{study}"),' for run, study in runs)
        text = re.sub(
            r"RUN_STUDY = \[.*?\n\]",
            f"RUN_STUDY = [\n{run_lines}\n]",
            text,
            count=1,
            flags=re.S,
        )
        text = text.replace('KERNEL = "A"', f'KERNEL = "A-5kb-{index}"', 1)
        text = text.replace(
            "WINDOW = 10_000            # window in bp; matches the cohort LOH scan",
            "WINDOW = 5_000             # window in bp; 5-kb sensitivity "
            "(re-called from reads; not a registered partition)",
            1,
        )
        cell["source"] = [text]
    for cell in notebook["cells"]:
        if cell["cell_type"] != "markdown":
            continue
        text = "".join(cell["source"])
        text = text.replace("per-10-kb-window", "per-5-kb-window")
        text = text.replace("per-run 10-kb window table", "per-run 5-kb window table")
        text = text.replace(
            "# mycoamr — LOH-prone atlas pilot, kernel A",
            "# mycoamr — LOH atlas, 5-kb sensitivity, kernel A-5kb",
        )
        cell["source"] = [text]
    first_markdown = next(
        cell for cell in notebook["cells"] if cell["cell_type"] == "markdown"
    )
    first = "".join(first_markdown["source"])
    note = (
        "> **5-kb sensitivity, not a new partition.** This kernel re-runs the"
        " frozen partition-A run list at 5-kb windows, because 5 kb is not"
        " evaluable from the committed 10-kb tables. It is registered as a"
        " sensitivity only and does not replace the 10-kb atlas.\n\n"
    )
    first_markdown["source"] = [note + first]
    return notebook


def main() -> int:
    notebook = json.loads(TEMPLATE.read_text())
    text = "\n".join(
        "".join(cell["source"]) for cell in notebook["cells"] if cell["cell_type"] == "code"
    )
    match = re.search(r"RUN_STUDY = \[(.*?)\n\]", text, re.S)
    if match is None:
        raise SystemExit("RUN_STUDY not found in the template")
    runs = re.findall(r'\("([A-Z]+\d+)", "([A-Z]+\d+)"\)', match.group(1))
    size = -(-len(runs) // KERNELS)
    chunks = [runs[i : i + size] for i in range(0, len(runs), size)]

    for index, chunk in enumerate(chunks, start=1):
        directory = REPO / "kaggle" / f"loh_atlas_a_5kb_{index}"
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "loh_atlas.ipynb").write_text(
            json.dumps(build(index, chunk), indent=1) + "\n"
        )
        (directory / "kernel-metadata.json").write_text(
            json.dumps(
                {
                    "id": f"{USERNAME}/mycoamr-loh-atlas-a-5kb-{index}",
                    "title": f"mycoamr LOH atlas A 5kb {index}",
                    "code_file": "loh_atlas.ipynb",
                    "language": "python",
                    "kernel_type": "notebook",
                    "is_private": True,
                    "enable_gpu": False,
                    "enable_internet": True,
                    "dataset_sources": [f"{USERNAME}/calb-sc5314-reference"],
                    "competition_sources": [],
                    "kernel_sources": [],
                },
                indent=2,
            )
            + "\n"
        )
        print(f"   kernel {index}: {len(chunk)} runs -> {directory.name}")

    print(f"   {len(runs)} runs across {len(chunks)} kernels at {WINDOW:,} bp windows")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

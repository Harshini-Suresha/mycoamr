"""Generate the C. tropicalis LOH atlas kernels.

Four kernels over the 39 runs frozen in ``data/ctropicalis_atlas_manifest.tsv``
by ``examples/build_ctropicalis_atlas_manifest.py``, under ANALYSIS_PLAN.md
v1.16 as corrected by v1.17. Written as a generator for the same reason the
cohort kernels are: hand-edited notebooks drift, and a drifted atlas kernel
would be invisible in the output.

The template is the C. albicans atlas kernel, deliberately. The two atlases
have to be processed identically or their window statistics are not
comparable, and the surest way to keep them identical is to change only the
reference and the run list.

What differs from the template, and all that differs:

``BASE`` and the reference basenames
    *C. tropicalis* MYA-3404, ``GCF_000006335.3`` (ASM633v3), named
    ``ctrop.fa``/``ctrop.gff``, from the Kaggle Dataset
    ``ctropicalis-mya3404-reference`` with the NCBI FTP path as fallback --
    the same source and the same fallback the cohort kernels use, so atlas
    and cohort are in one coordinate frame. ``CONTIG_LEN`` is read from the
    ``.fai`` rather than hardcoded, so nothing else has to change for a
    different assembly.

``RUN_STUDY``
    One run per study, from the frozen manifest. Ten runs in each of the
    first three kernels and nine in the fourth. The split is by position in
    the manifest, which is sorted by accession, so it carries no information
    about depth, study or anything else that could stratify the atlas.

``READ_PAIR_CAP``
    Unchanged at 3,000,000. The manifest's floor exists to guarantee every
    run can reach it; the shallowest selected run carries 74x, so all 39 are
    capped to the same depth rather than merely being stratified afterwards.

``WINDOW``
    Unchanged at 10,000 bp, which is what makes a window frequency from this
    atlas usable as the predictor in the registered architecture test.

Run it from the repository root; it writes ``kaggle/ctropicalis_atlas_<n>/``.
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys

REPO = pathlib.Path(__file__).resolve().parent.parent
TEMPLATE = REPO / "kaggle" / "loh_atlas_a" / "loh_atlas.ipynb"
MANIFEST = REPO / "data" / "ctropicalis_atlas_manifest.tsv"
KERNELS = 4
USERNAME = "harshinisuresha"

HEADER = '''KERNEL = "{kernel}"

# {count} of the 39 C. tropicalis atlas runs, one run per study, frozen in
# data/ctropicalis_atlas_manifest.tsv under ANALYSIS_PLAN.md v1.16 as
# corrected by v1.17. Selection: paired Illumina WGS for taxon 5482 with at
# least 900 Mb of bases - what the 3,000,000 read-pair ceiling below needs,
# so every run is capped to the same depth - excluding the 83 Keighley
# cohort accessions and the whole of their study PRJNA865384, then the
# deepest run of each remaining study, ties by ascending accession. No
# random seed: given the frozen ENA snapshot the list is a pure function of
# that rule. No study contributes a run to any other kernel, and no atlas
# run shares a study with a cohort isolate, so this atlas is independent of
# the cohort it will be used to predict by construction rather than by a
# split.
RUN_STUDY = [
{rows}
]
'''


def _config_cell(kernel: str, members: list[tuple[str, str]], template: str) -> str:
    """Rewrite the template's config cell for one C. tropicalis kernel."""
    tail = template.split("]", 1)[1]
    rows = "\n".join(f'    ("{run}", "{study}"),' for run, study in members)
    return HEADER.format(kernel=kernel, count=len(members), rows=rows) + tail


def build(kernel: str, members: list[tuple[str, str]]) -> dict[str, object]:
    notebook = json.loads(TEMPLATE.read_text())
    cells = notebook["cells"]

    config = "".join(cells[2]["source"])
    cells[2]["source"] = _config_cell(kernel, members, config).splitlines(keepends=True)

    for cell in cells:
        source = "".join(cell["source"])
        # Replaced in pieces, not as one URL. The template splits the URL
        # across two string literals, so the joined source carries a quote
        # and an indent in the middle of it and a whole-URL replacement
        # silently matches nothing. The bare accession is replaced too: it
        # appears again in the report prose, where leaving it would have
        # printed the C. tropicalis strain name beside the C. albicans
        # accession -- a false provenance line in the atlas's own output.
        source = source.replace("GCF/000/182/965/", "GCF/000/006/335/")
        source = source.replace(
            "GCF_000182965.3_ASM18296v3", "GCF_000006335.3_ASM633v3"
        )
        source = source.replace("GCF_000182965.3", "GCF_000006335.3")
        source = source.replace("calb-sc5314-reference", "ctropicalis-mya3404-reference")
        source = source.replace("calb.fa", "ctrop.fa").replace("calb.gff", "ctrop.gff")
        source = source.replace("C. albicans", "C. tropicalis")
        source = source.replace("SC5314", "MYA-3404")
        source = source.replace("kernel A", f"kernel {kernel}")
        cell["source"] = source.splitlines(keepends=True)

    return notebook


def main() -> int:
    if not TEMPLATE.exists():
        raise SystemExit(f"template not found: {TEMPLATE}")
    if not MANIFEST.exists():
        raise SystemExit(
            f"manifest not found: {MANIFEST} -- run "
            "examples/build_ctropicalis_atlas_manifest.py first"
        )

    rows = list(csv.DictReader(MANIFEST.read_text().splitlines(), delimiter="\t"))
    members = [(r["run"], r["study"]) for r in rows]
    if len({s for _r, s in members}) != len(members):
        raise SystemExit("manifest has two runs from one study; selection is broken")

    size = -(-len(members) // KERNELS)
    chunks = [members[i:i + size] for i in range(0, len(members), size)]

    for index, chunk in enumerate(chunks, start=1):
        kernel = f"T{index}"
        directory = REPO / "kaggle" / f"ctropicalis_atlas_{index}"
        directory.mkdir(parents=True, exist_ok=True)
        (directory / f"ctropicalis_atlas_{index}.ipynb").write_text(
            json.dumps(build(kernel, chunk), indent=1) + "\n"
        )
        (directory / "kernel-metadata.json").write_text(
            json.dumps(
                {
                    "id": f"{USERNAME}/mycoamr-c-tropicalis-loh-atlas-{index}",
                    "title": f"mycoamr C. tropicalis LOH atlas {index}",
                    "code_file": f"ctropicalis_atlas_{index}.ipynb",
                    "language": "python",
                    "kernel_type": "notebook",
                    "is_private": True,
                    "enable_gpu": False,
                    "enable_internet": True,
                    "dataset_sources": [f"{USERNAME}/ctropicalis-mya3404-reference"],
                    "competition_sources": [],
                    "kernel_sources": [],
                },
                indent=2,
            )
            + "\n"
        )
        print(f"   kernel {index}: {len(chunk)} runs -> {directory.name}")

    print(f"   {len(members)} runs across {len(chunks)} kernels")
    return 0


if __name__ == "__main__":
    sys.exit(main())

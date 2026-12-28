"""Generate the Keighley 2022 *C. tropicalis* calling kernels.

Seven kernels, twelve isolates each, derived from the Ford/McTaggart
notebook so the pipeline is the same one every other cohort in this
repository was called with. Written as a generator rather than seven
hand-edited notebooks: the earlier cohorts' kernels drifted from one another
(the repair kernels predate the 2026-12-11 subsampling fix and their VCFs
must not be used), and eighty-three isolates is too many to keep in step by
hand.

What differs from the template, and why:

``BASE`` / reference
    *C. tropicalis* MYA-3404, ``GCF_000006335.3`` (ASM633v3), from the
    private Kaggle Dataset ``ctropicalis-mya3404-reference``. This is the
    assembly Keighley et al. used, so the paper's Table S3 coordinates and
    our calls are in the same frame.

``READ_PAIR_CAP``
    4,200,000 rather than the template's 7,000,000. This cohort's runs carry
    4.28M to 10.80M pairs, a 2.5-fold spread, and the template's cap would
    leave most isolates untouched -- so heterozygous-site density, which the
    endpoint is built from, would partly track sequencing effort. A ceiling
    below the cohort minimum makes every isolate the same. At ~150 bp paired
    reads that is about 86x over 14.63 Mb, well above the 10x a base needs to
    count as sequenced. Recorded in ANALYSIS_DEVIATIONS.md.

``GENOME_BP``
    14,630,139, measured from the ASM633v3 FASTA.

Run it from the repository root; it writes ``kaggle/ctropicalis_call_<n>/``.
"""

from __future__ import annotations

import copy
import csv
import json
import pathlib
import sys

REPO = pathlib.Path(__file__).resolve().parent.parent
TEMPLATE = REPO / "kaggle" / "mctaggart_call" / "mctaggart_call.ipynb"
MANIFEST = REPO / "data" / "keighley2022_ctropicalis_mic.tsv"

BATCH_SIZE = 12
GENOME_BP = 14_630_139
READ_PAIR_CAP = 4_200_000
DATASET = "harshinisuresha/ctropicalis-mya3404-reference"
REF_STEM = "ctrop"

# The assembly name appears TWICE: once as the directory, once as the file
# stem. Omitting the directory gives a 404 -- verified 2026-12-28, 404 without
# it and 200 with it. The C. albicans template this was derived from had the
# same omission, which stayed invisible on Kaggle because the reference came
# from a mounted dataset and the download branch was dead code. It surfaced
# the moment the pipeline ran anywhere without that mount: first on CREATE,
# where it failed 20 array tasks, and again on Colab.
NCBI_BASE = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/006/335/"
    "GCF_000006335.3_ASM633v3/GCF_000006335.3_ASM633v3"
)

HEADER_MD = """\
# mycoamr — Keighley 2022 *C. tropicalis* cohort, batch {batch} of {total}

Builds consequence-annotated VCFs for the cross-sectional replication
registered in `ANALYSIS_PLAN.md` v1.13: 83 *C. tropicalis* bloodstream
isolates from BioProject `PRJNA865384`, against per-isolate fluconazole MICs
from the paper's Supplementary Table S1.

**This notebook does not use a GPU.** `bwa`, `samtools` and `bcftools` are CPU
and I/O bound, so an accelerator would sit idle. Choose a **CPU** session.

### Before you run

1. **Settings → Internet → On.** Reads come from ENA.
2. **Settings → Accelerator → None (CPU).**
3. Run All. About 4–5 hours against the 12-hour session cap.
4. **Save Version** when it finishes.

### Reference

*C. tropicalis* MYA-3404, `GCF_000006335.3` (ASM633v3), from the private
Dataset `ctropicalis-mya3404-reference`, with an NCBI fallback. This is the
assembly Keighley et al. called against, so their Table S3 gene coordinates
and ours are in one frame.

**The GFF leaves three panel genes unnamed.** For *FKS1*, *CDR1* and *FLU1*
it repeats the locus tag in `Name=`, so `bcftools csq` reports `CTRG_04661`,
`CTRG_02526` and `CTRG_04985` as the gene. `mycoamr.panels.genes`
.`SYSTEMATIC_ALIASES` maps them back; without it those variants would be
dropped, silently, and the panel would shrink from fifteen genes to twelve.

### Subsampling

`READ_PAIR_CAP` is 4,200,000 here, below this cohort's minimum of 4,280,479
pairs, so **every** isolate is downsampled to the same ceiling. The
template's 7,000,000 would have left most of the cohort untouched across a
2.5-fold spread in depth, and heterozygous-site density — which the endpoint
is built from — depends on depth.
"""


REFERENCE_MD = """\
## 2. Reference

*C. tropicalis* MYA-3404, NCBI `GCF_000006335.3` (ASM633v3). Indexed once and
reused for every isolate in the batch.

The FASTA and GFF come from the private Kaggle Dataset
`ctropicalis-mya3404-reference`, pinned for the same reason the *C. albicans*
template pins its own: NCBI answered that URL with a 404 for 24 minutes during
its 2026-12-10 republish and killed a run. If the dataset is not attached, the
download falls back to NCBI, with retries and a gzip check.

**The GFF matters more here than it did there.** `bcftools csq` needs it to
translate, and this assembly declines to name three of the fifteen panel
genes: *FKS1* is `CTRG_04661`, *CDR1* is `CTRG_02526` and *FLU1* is
`CTRG_04985`, with the locus tag repeated in `Name=`. Those are the
identifiers that reach the VCF. `mycoamr` maps them back, but only because it
was taught them -- see `SYSTEMATIC_ALIASES` and
`data/reference/ctropicalis_panel_loci.tsv`, which records every panel gene's
interval in this assembly and agrees with the paper's Table S3 on fourteen of
the fifteen.
"""



def check_ncbi_url(code: str, where: str) -> None:
    """Reject a reference URL that omits NCBI's assembly directory.

    NCBI repeats the assembly name: once as a directory, once as the file
    stem. Dropping the directory gives a 404. This went unnoticed for weeks
    because every Kaggle run mounted the reference as a dataset, leaving the
    download branch dead code; it failed 20 CREATE array tasks and then a
    Colab run before being fixed at source.
    """
    import re as _re
    for url in _re.findall(r"GCF/\d{3}/\d{3}/\d{3}/[^\s\"']*", code):
        tail = url.split("/", 4)[-1]
        if tail and not tail.startswith("GCF_"):
            continue
        if "_genomic" in tail and "/" not in tail:
            raise SystemExit(
                f"{where}: reference URL omits the assembly directory: {url}"
            )

def runs_for_cohort() -> list[tuple[str, str]]:
    """``(run_accession, isolate_id)`` for all 83, in manifest order."""
    with MANIFEST.open(newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return [(r["run_accession"], r["isolate_id"]) for r in rows]


def batches(runs: list[tuple[str, str]]) -> list[list[tuple[str, str]]]:
    return [runs[i : i + BATCH_SIZE] for i in range(0, len(runs), BATCH_SIZE)]


def retarget(source: str) -> str:
    """Point one cell's code at the *C. tropicalis* reference."""
    source = source.replace(
        '"GCF_000182965.3_ASM18296v3"', f'"{NCBI_BASE.rsplit("/", 1)[1]}"'
    )
    source = source.replace(
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/182/965/",
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/006/335/"
        "GCF_000006335.3_ASM633v3/",
    )
    source = source.replace("calb-sc5314-reference", DATASET.split("/", 1)[1])
    source = source.replace("calb.fa", f"{REF_STEM}.fa")
    source = source.replace("calb.gff", f"{REF_STEM}.gff")
    source = source.replace(
        "GENOME_BP = 14_282_666  # C. albicans SC5314, GCF_000182965.3",
        f"GENOME_BP = {GENOME_BP:_}  # C. tropicalis MYA-3404, GCF_000006335.3",
    )
    return source


def config_cell(batch: int, total: int, members: list[tuple[str, str]]) -> str:
    listing = "\n".join(
        f"#   {run}  {isolate}" for run, isolate in members
    )
    return f"""\
BATCH = {batch}  # Keighley 2022 C. tropicalis, batch {batch} of {total}

# Below this cohort's minimum of 4,280,479 pairs, so every isolate is
# downsampled to the same ceiling rather than only the deepest ones. See
# kaggle/make_ctropicalis_kernels.py for why the template's 7M is wrong here.
READ_PAIR_CAP = {READ_PAIR_CAP:_}
THREADS = 4
WINDOW = 10_000  # coverage window; matches the LOH scan default
MIN_DEPTH = 10  # a base counts as sequenced at this depth
MIN_FRACTION = 0.8  # share of a window that must reach MIN_DEPTH

# No BAMs: 83 isolates at ~1.5 GB each would not fit the working-disk cap,
# and no truth set depends on this cohort. Phase is therefore unresolved for
# every isolate, so the unbuffered count is a LOWER bound -- two heterozygous
# variants in trans leave no wild-type copy while both genotypes still read
# heterozygous. The registered endpoint uses the hard count; the v1.3 trans
# prior handles the rest as a labelled sensitivity.
KEEP_BAMS = set()

# This batch's runs, with the paper's isolate identifiers:
{listing}
BATCHES = {{
    {batch}: "{" ".join(run for run, _ in members)}",
}}
RUNS = BATCHES[BATCH].split()
print(f"batch {{BATCH}}: {{len(RUNS)}} isolates")
print(" ".join(RUNS))
"""


def build(batch: int, total: int, members: list[tuple[str, str]]) -> dict[str, object]:
    notebook = json.loads(TEMPLATE.read_text())
    cells = copy.deepcopy(notebook["cells"])

    cells[0]["source"] = [HEADER_MD.format(batch=batch, total=total)]
    cells[1]["source"] = [config_cell(batch, total, members)]
    cells[4]["source"] = [REFERENCE_MD]
    # The template's prose on the annotator and on BAM-derived prefixes names
    # C. albicans. Both points hold here -- this cohort is a diploid called at
    # ploidy 2, and its FASTQs come from the same archive -- so only the
    # species is corrected rather than the argument rewritten.
    for cell in cells:
        if cell["cell_type"] == "markdown" and cell["source"] is not cells[0]["source"]:
            cell["source"] = [
                "".join(cell["source"])
                .replace("*C. albicans*", "*C. tropicalis*")
                .replace("C. albicans SC5314", "C. tropicalis MYA-3404")
            ]
    for cell in cells:
        if cell["cell_type"] != "code":
            continue
        cell["source"] = [retarget("".join(cell["source"]))]
        cell["outputs"] = []
        cell["execution_count"] = None

    notebook["cells"] = cells
    return notebook


def main() -> int:
    if not TEMPLATE.exists():
        raise SystemExit(f"template not found: {TEMPLATE}")
    runs = runs_for_cohort()
    groups = batches(runs)
    total = len(groups)
    print(f"{len(runs)} isolates -> {total} kernels of up to {BATCH_SIZE}")

    for index, members in enumerate(groups, 1):
        # Kaggle derives the slug from the title, not from the id, and warns
        # (then ignores the id) when the two disagree. Batch 1 was pushed with
        # a mismatched pair and landed at the title's slug, so the id is
        # spelled the way the title resolves.
        slug = f"mycoamr-c-tropicalis-keighley-2022-batch-{index}"
        directory = REPO / "kaggle" / f"ctropicalis_call_{index}"
        directory.mkdir(parents=True, exist_ok=True)
        name = f"ctropicalis_call_{index}.ipynb"
        (directory / name).write_text(
            json.dumps(build(index, total, members), indent=1) + "\n"
        )
        (directory / "kernel-metadata.json").write_text(
            json.dumps(
                {
                    "id": f"harshinisuresha/{slug}",
                    "title": (
                        f"mycoamr C. tropicalis Keighley 2022 batch {index}"
                    ),
                    "code_file": name,
                    "language": "python",
                    "kernel_type": "notebook",
                    "is_private": True,
                    "enable_gpu": False,
                    "enable_internet": True,
                    "dataset_sources": [DATASET],
                    "competition_sources": [],
                    "kernel_sources": [],
                },
                indent=1,
            )
            + "\n"
        )
        print(f"  {directory.name}: {len(members)} isolates -> {slug}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

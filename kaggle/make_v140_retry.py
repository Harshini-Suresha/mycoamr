"""Build v1.40's transport retry kernel.

    python examples/../kaggle/make_v140_retry.py

v1.40 batch 4 lost SRR23915232 to `curl rc=18`, a truncated transfer, and
batch 5 lost all four of its isolates to `RuntimeError: no FASTQ URLs`, the
ENA portal API returning nothing through six attempts and path probing. All
five have two paired FASTQs on ENA; the reads were never missing.

Because the API lookup is the step that failed, this kernel carries the URLs
and md5 checksums resolved locally in data/v140/retry_urls.tsv rather than
asking the API again, and verifies each download against its checksum. Nothing
else about the pipeline changes: same reference, aligner, DeepVariant build
and model.

Governed by data/validation/transport_retry_policy.md, which must exist.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "kaggle" / "deepvariant_v140_1" / "deepvariant.ipynb"
META = REPO / "kaggle" / "deepvariant_v140_1" / "kernel-metadata.json"
# WAVE "h" is the tail hedge: a subset of an in-flight wave's accessions that
# the 12-hour ceiling may cut, pre-emptively called in an otherwise idle slot.
# data/validation/v140_tail_hedge.md fixes in advance that the parent wave's
# result is authoritative and the hedge's copy counts only where the parent
# produced none. A hedge may never introduce an accession of its own.
# Hedge "h" carries retry 1's tail, the isolates the ceiling may cut. Hedge
# "h2" carries the rest of retry 1's payload: with v1.40 at 23 of 28 and a
# registered floor of 24, retry 1 is a single point of failure for the whole
# endpoint, and v1.40 has already lost isolates in three of its seven batches.
HEDGE_SETS = {
    "h": ["SRR23915261", "SRR23915264"],
    "h2": ["SRR23915232", "SRR23915244", "SRR23915258"],
}
HEDGE_PARENT = "1"

WAVE = sys.argv[1] if len(sys.argv) > 1 else "1"
IS_HEDGE = WAVE in HEDGE_SETS
HEDGE_RUNS = HEDGE_SETS.get(WAVE, [])
URLS = (REPO / "data" / "v140" /
        ("retry_urls.tsv" if WAVE == "1" or WAVE in HEDGE_SETS
         else f"retry_urls_{WAVE}.tsv"))
POLICY = REPO / "data" / "validation" / "transport_retry_policy.md"
SRC = REPO / "kaggle" / "v140_retry_src"
_SUFFIX = "" if WAVE == "h" else f"_{WAVE}"
OUT = REPO / "kaggle" / (f"v140_tail_hedge{_SUFFIX}" if IS_HEDGE
                         else f"v140_retry_{WAVE}")
SLUG = ((f"harshinisuresha/mycoamr-v140-tail-hedge{_SUFFIX.replace('_', '-')}")
        if IS_HEDGE else f"harshinisuresha/mycoamr-v140-retry-{WAVE}")
HEDGE_RULE = REPO / "data" / "validation" / "v140_tail_hedge.md"


def load_urls() -> dict[str, list[tuple[str, str]]]:
    table: dict[str, list[tuple[str, str]]] = {}
    with URLS.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            run = row["run_accession"].strip()
            paths = [p for p in row["fastq_ftp"].split(";") if p.strip()]
            md5s = [m for m in row["fastq_md5"].split(";") if m.strip()]
            if len(paths) != 2 or len(md5s) != 2:
                raise SystemExit(f"{run}: expected 2 FASTQs, got {len(paths)}")
            table[run] = [("https://" + p.strip(), m.strip())
                          for p, m in zip(paths, md5s, strict=True)]
    return table


def main() -> int:
    if not POLICY.exists():
        raise SystemExit(f"the retry policy must be registered first: {POLICY}")
    table = load_urls()
    if IS_HEDGE:
        if not HEDGE_RULE.exists():
            raise SystemExit(f"the hedge rule must be registered first: {HEDGE_RULE}")
        parent = sorted(table)
        missing_urls = [r for r in HEDGE_RUNS if r not in table]
        if missing_urls:
            raise SystemExit(f"no resolved URLs for {missing_urls}")
        # A hedge may only duplicate accessions its parent wave already
        # carries; introducing one of its own would be a cohort change
        # wearing a retry's clothes.
        extra = [r for r in HEDGE_RUNS if r not in parent]
        if extra:
            raise SystemExit(
                f"hedge carries accessions wave {HEDGE_PARENT} does not: {extra}")
        table = {r: table[r] for r in HEDGE_RUNS}
    runs = sorted(table)

    # The accessions must be exactly those v1.40 is missing a call for, derived
    # from the pinned list rather than restated, so this cannot drift.
    plan = (REPO / "ANALYSIS_PLAN.md").read_text()
    blk = plan.split("The 28 are pinned here to remove any remaining "
                     "ambiguity:")[1].split("That cohort is currently")[0]
    pinned = re.findall(r"SRR\d+", blk)
    have = {p.name.split(".")[0]
            for p in (REPO / "data" / "v140" / "calling").rglob("*.deepvariant.vcf.gz")}
    # Accessions covered by the OTHER retry waves are already in flight or
    # pulled, so they are not this wave's job. Wave 1 additionally excluded
    # batch 7, which was still running when it was built; batch 7 has since
    # finished and contributed SRR23915302, so `have` now covers it.
    elsewhere: set[str] = set()
    for other in (REPO / "data" / "v140").glob("retry_urls*.tsv"):
        if other == URLS:
            continue
        with other.open() as fh:
            elsewhere |= {row["run_accession"].strip()
                          for row in csv.DictReader(fh, delimiter="\t")}
    want = sorted(a for a in pinned if a not in have and a not in elsewhere)
    if IS_HEDGE:
        # The hedge's accessions are in flight, so they are legitimately NOT in
        # `want`; what must hold is that none of them has already been called.
        called = sorted(r for r in runs if r in have)
        if called:
            raise SystemExit(f"hedge would re-run isolates already called: {called}")
    elif runs != want:
        raise SystemExit(f"accession mismatch: kernel has {runs}, missing is {want}")

    nb = json.loads(TEMPLATE.read_text())
    cells = nb["cells"]

    # 1. the run list. The batch template defines RUNS TWICE -- once in the
    #    setup cell and again in the calling cell -- and the later definition
    #    wins, so every occurrence is rewritten and then checked. The first
    #    build of this kernel set only the first one and would have re-called
    #    batch 1's four isolates instead of the five that are missing.
    lit = "RUNS = [" + ", ".join(f'"{r}"' for r in runs) + "]"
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
        raise SystemExit("no RUNS definition found in the template")
    cells[1]["source"] = ["".join(cells[1]["source"]).rstrip() + "\n\n" + lit + "\n"] \
        if not re.search(r"^RUNS = \[", "".join(cells[1]["source"]), re.M) else cells[1]["source"]

    # 2. resolved URLs replace the API lookup, with md5 verification
    c4 = "".join(cells[4]["source"])
    inject = ("RESOLVED = " + json.dumps({k: [list(t) for t in v]
                                          for k, v in table.items()}, indent=4)
              + "\n\n")
    c4 = inject + c4
    old = "def ena_urls(run):"
    new = ("def ena_urls(run):\n"
           "    # data/validation/transport_retry_policy.md: the API lookup is the\n"
           "    # step that failed, so use URLs resolved locally when we have them.\n"
           "    if run in RESOLVED:\n"
           "        return [u for u, _ in RESOLVED[run]]\n")
    if old not in c4:
        raise SystemExit("ena_urls not found in the template")
    c4 = c4.replace(old, new, 1)

    # NCBI SRA replaces ENA as the source of the bytes. Both v1.40 failure
    # modes were ENA's, and resolved URLs fix only the API one, so prefetch is
    # tried first and the ENA downloader is kept as the fallback.
    if "\ndef fetch(run, dest_dir):" not in c4:
        raise SystemExit("fetch() not found in the template")
    c4 = c4.replace("\ndef fetch(run, dest_dir):",
                    "\ndef fetch_ena(run, dest_dir):", 1)
    c4 = c4.rstrip() + "\n" + (SRC / "fetch_sra.py.txt").read_text()
    cells[4]["source"] = [c4]

    # the pinned NCBI toolkit, installed before the fetch cell runs
    cells.insert(4, {"cell_type": "code", "metadata": {},
                     "execution_count": None, "outputs": [],
                     "source": [(SRC / "toolkit_cell.py.txt").read_text()]})

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "deepvariant.ipynb").write_text(json.dumps(nb, indent=1) + "\n")
    meta = json.loads(META.read_text())
    meta["id"] = SLUG
    meta["title"] = (("mycoamr " + OUT.name.replace("_", " ")) if IS_HEDGE
                     else f"mycoamr v140 retry {WAVE}")
    meta["code_file"] = "deepvariant.ipynb"
    (OUT / "kernel-metadata.json").write_text(json.dumps(meta, indent=2) + "\n")

    body = "".join("".join(c["source"]) for c in cells)
    defs = [sorted(set(re.findall(r"SRR\d+", m.group(1))))
            for m in re.finditer(r"RUNS = \[([^\]]*)\]", body)]
    if not defs or any(d != runs for d in defs):
        raise SystemExit(f"RUNS definitions disagree with the plan: {defs}")
    print(f"  {len(defs)} RUNS definition(s), all equal to the planned set")
    for probe, why in [("run_deepvariant", "lost DeepVariant"),
                       ("ctrop", "lost the C. tropicalis reference"),
                       ("prefetch", "lost the SRA fetch"),
                       ("fasterq-dump", "lost the SRA extraction"),
                       ("fetch_ena", "lost the ENA fallback")]:
        if probe not in body:
            raise SystemExit(f"retry kernel {why}")
    if "calb" in body:
        raise SystemExit("retry kernel carries a C. albicans remnant")
    print(f"{OUT.name}: {len(runs)} isolates, SRA prefetch first, "
          "ENA fallback, DeepVariant kept")
    print("  " + " ".join(runs))
    return 0


if __name__ == "__main__":
    sys.exit(main())

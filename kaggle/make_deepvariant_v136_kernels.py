"""Build the v1.36 DeepVariant kernels: 24 isolates, 4 per kernel.

The batch4 notebook already does the whole job -- pull FASTQ from ENA, align
with bwa, call with DeepVariant against the SC5314 reference dataset -- for a
hard-coded list of four runs. This copies it once per batch and swaps only that
list, so the calling path is byte-identical to the one that produced the four
isolates already in the manuscript. Nothing else about the notebook changes.

The isolate set is fixed by ANALYSIS_PLAN.md v1.36: the first 24 by sorted
accession among the 69 scaled-benchmark isolates without DeepVariant calls.
It is recomputed here from the same artifact rather than pasted, so a mismatch
with the registration is a crash and not a silent substitution.

Usage:
    python kaggle/make_deepvariant_v136_kernels.py
"""

from __future__ import annotations

import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "kaggle" / "deepvariant_batch4"
SCALED = REPO / "data" / "validation" / "missed_calls_benchmark_scaled.json"
ALREADY_CALLED = ("SRR1542425", "SRR1544598", "SRR1544616", "SRR1544621")
PER_KERNEL = 4
N_ISOLATES = 24


def registered_runs() -> list[str]:
    """The 24 accessions v1.36 fixes, by the rule the plan states."""
    rows = json.loads(SCALED.read_text(encoding="utf-8"))["per_isolate"]
    ids = sorted(row["isolate"] for row in rows)
    available = [i for i in ids if i not in ALREADY_CALLED]
    if len(available) < N_ISOLATES:
        raise SystemExit(f"only {len(available)} isolates available")
    return available[:N_ISOLATES]


def build(runs: list[str]) -> list[Path]:
    nb = json.loads((TEMPLATE / "deepvariant.ipynb").read_text(encoding="utf-8"))
    meta = json.loads((TEMPLATE / "kernel-metadata.json").read_text(encoding="utf-8"))

    old = 'RUNS = ["SRR1542425", "SRR1544598", "SRR1544616", "SRR1544621"]\n'
    hits = [
        (ci, li)
        for ci, cell in enumerate(nb["cells"])
        if cell["cell_type"] == "code"
        for li, line in enumerate(cell["source"])
        if line == old
    ]
    if len(hits) != 1:
        raise SystemExit(f"expected one RUNS line in the template, found {len(hits)}")
    cell_i, line_i = hits[0]

    written = []
    for batch_i in range(0, len(runs), PER_KERNEL):
        batch = runs[batch_i : batch_i + PER_KERNEL]
        tag = batch_i // PER_KERNEL + 1
        out = REPO / "kaggle" / f"deepvariant_v136_{tag}"
        out.mkdir(exist_ok=True)

        this_nb = json.loads(json.dumps(nb))
        listed = ", ".join(f'"{r}"' for r in batch)
        this_nb["cells"][cell_i]["source"][line_i] = f"RUNS = [{listed}]\n"
        (out / "deepvariant.ipynb").write_text(
            json.dumps(this_nb, indent=1) + "\n", encoding="utf-8"
        )

        this_meta = dict(meta)
        # The id must match the slug Kaggle derives from the title, or the
        # push silently creates the kernel at the title's slug and every later
        # status query against the id is denied as a missing kernel.
        this_meta["id"] = f"harshinisuresha/mycoamr-deepvariant-v136-batch-{tag}"
        this_meta["title"] = f"mycoamr DeepVariant v136 batch {tag}"
        (out / "kernel-metadata.json").write_text(
            json.dumps(this_meta, indent=1) + "\n", encoding="utf-8"
        )
        written.append(out)
        print(f"  {out.name}: {' '.join(batch)}")
    return written


if __name__ == "__main__":
    runs = registered_runs()
    print(f"{len(runs)} isolates, {PER_KERNEL} per kernel")
    build(runs)

"""Build the v1.38 kernels: 119 Fan 2023 C. tropicalis runs, 12 per kernel.

The ctropicalis_call_1 notebook already does the whole job -- pull FASTQ from
ENA, align with bwa against the MYA-3404 reference dataset, call with bcftools,
and write per-window coverage. This copies it once per batch and swaps only the
BATCHES dict, so the calling path stays byte-identical to the one behind every
C. tropicalis number in this project. Nothing else about the notebook changes.

Twelve runs per kernel is the batch size that notebook already used, kept so
runtime per kernel stays inside what has been shown to finish here.

The cohort is fixed by ANALYSIS_PLAN.md v1.38 and read from
data/fan2023/v138_cohort_resolved.tsv rather than pasted, so a mismatch with
the registration is a crash and not a silent substitution.

All ten batches are GPU-flagged, at the user's explicit instruction after the
trade-off was put to them. Not for speed: the pipeline is bwa, samtools and
bcftools and none of the three has a GPU code path, so per-run wall-clock is
identical either way. Kaggle meters GPU as a separate session pool from the
CPU cap, so this lets the wave start while the CPU cap is held by v1.36 and
v1.37, which is a start-time gain and not a throughput one.

The known risk, accepted: if the weekly GPU quota runs out mid-wave, a
GPU-flagged kernel cannot fall back to a CPU slot and simply waits. The
recovery is to set GPU_BATCHES lower and regenerate, which re-flags the
not-yet-pushed batches to CPU; kernels already pushed are unaffected.

Usage:
    python kaggle/make_v138_kernels.py
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "kaggle" / "ctropicalis_call_1"
COHORT = REPO / "data" / "fan2023" / "v138_cohort_resolved.tsv"
PER_KERNEL = 12
EXPECTED_RUNS = 119
GPU_BATCHES = 10


def registered_runs() -> list[str]:
    """The accessions v1.38 fixes, checked against the registration."""
    with COHORT.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    runs = sorted({r["resolved_run"].strip() for r in rows})
    if len(runs) != EXPECTED_RUNS:
        raise SystemExit(f"cohort has {len(runs)} runs; v1.38 registers {EXPECTED_RUNS}")
    return runs


def build(runs: list[str]) -> list[Path]:
    """Copy the template once per batch, swapping only BATCH and the run list.

    Cells hold their whole block as one string, so the swap is done on the
    joined cell text rather than line by line.
    """
    nb_text = (TEMPLATE / "ctropicalis_call_1.ipynb").read_text(encoding="utf-8")
    meta = json.loads((TEMPLATE / "kernel-metadata.json").read_text(encoding="utf-8"))

    batches = [runs[i : i + PER_KERNEL] for i in range(0, len(runs), PER_KERNEL)]
    written: list[Path] = []
    for n, batch in enumerate(batches, start=1):
        doc = json.loads(nb_text)
        swapped = 0
        for cell in doc["cells"]:
            if cell["cell_type"] != "code":
                continue
            text = "".join(cell["source"])
            if not re.search(r"^BATCH\s*=\s*\d+", text, re.M):
                continue
            text, a = re.subn(
                r"^BATCH\s*=\s*\d+.*$",
                f"BATCH = 1  # v1.38 batch {n} of {len(batches)}, "
                f"ANALYSIS_PLAN.md v1.38",
                text,
                count=1,
                flags=re.M,
            )
            # Drop the template's per-isolate comment block, which names
            # Keighley identifiers that do not apply here.
            text = re.sub(
                r"# This batch's runs.*?(?=BATCHES = \{)", "", text, flags=re.S
            )
            text, b = re.subn(
                r'^\s*1\s*:\s*"[^"]*",\s*$',
                '    1: "' + " ".join(batch) + '",',
                text,
                count=1,
                flags=re.M,
            )
            swapped += a + b
            cell["source"] = text.splitlines(keepends=True)
        if swapped < 2:
            raise SystemExit(
                f"batch {n}: expected to swap BATCH and the run list, swapped {swapped}"
            )

        out_dir = REPO / "kaggle" / f"v138_batch_{n}"
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "ctropicalis_call_1.ipynb").write_text(
            json.dumps(doc, indent=1) + "\n", encoding="utf-8"
        )
        kernel_meta = dict(meta)
        kernel_meta["id"] = f"harshinisuresha/mycoamr-v138-batch-{n}"
        kernel_meta["title"] = f"mycoamr v138 batch {n}"
        # See the module docstring: GPU here buys a separate queue pool,
        # not speed. Lower GPU_BATCHES and regenerate to push the
        # remaining batches to CPU instead if GPU quota runs out.
        kernel_meta["enable_gpu"] = n <= GPU_BATCHES
        (out_dir / "kernel-metadata.json").write_text(
            json.dumps(kernel_meta, indent=1) + "\n", encoding="utf-8"
        )
        written.append(out_dir)
        print(f"  {out_dir.relative_to(REPO)}: {len(batch)} runs")
    return written


def main() -> int:
    runs = registered_runs()
    print(f"{len(runs)} registered runs, {PER_KERNEL} per kernel")
    written = build(runs)
    print(f"wrote {len(written)} kernels")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

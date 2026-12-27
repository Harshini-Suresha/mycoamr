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

GPU_BATCHES is 4: batches 1-4 GPU, 5-10 CPU. The history matters, because it
is the whole argument for that number.

GPU is not faster here and never was: bwa, samtools and bcftools have no GPU
code path, so per-run wall-clock is identical and the card idles. The real
argument was always that Kaggle meters GPU as a separate session pool from the
CPU cap, so GPU kernels can run while the five CPU sessions are held.

That argument held, but slowly. Batches 1 and 2 sat QUEUED for about 80
minutes before both started, which looked at the time like exhausted quota --
it was not, it was a long queue, and calling it a failure at 63 minutes was
wrong.

Hence the split rather than all-GPU or all-CPU. The GPU pool appears to run
two sessions at once and the CPU cap is five, so a split uses both at once:
all-GPU would leave CPU slots unusable by this wave, and all-CPU would leave
the GPU pool idle. Batches 3 and 4 are GPU so they backfill that pool when 1
and 2 finish; 5-10 are CPU so they take CPU slots as the v1.36 and v1.37 waves
end.

The failure mode that argued against all-GPU still stands: a GPU-flagged
kernel cannot fall back to a CPU slot, so if the weekly quota ever is
exhausted it waits rather than failing visibly. Keeping most of the wave on
CPU bounds that exposure to two batches.

Measured, so nobody has to retry it: Kaggle enforces 5 concurrent CPU
sessions and 2 concurrent GPU sessions, and a push beyond either cap is
REJECTED, not queued. "Maximum batch GPU session count of 2 reached" and
"Maximum batch CPU session count of 5 reached" are push errors. There is
therefore no way to hand Kaggle a backlog and walk away -- seven jobs can be
in flight at once and the rest must be pushed by something still running as
slots free. That is why queue_v138.py exists and why it has to stay alive.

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
GPU_BATCHES = 4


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

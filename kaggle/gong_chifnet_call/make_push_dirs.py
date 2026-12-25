#!/usr/bin/env python3
"""Write one push directory per batch, ready for `kaggle kernels push`.

Each directory holds a copy of the notebook with BATCH set to that batch's
number, and the kernel-metadata.json the CLI requires. Nine copies of a 23 KB
notebook are not worth tracking, so this script is tracked and the directories
it writes are ignored -- regenerate them whenever the notebook changes.

Deliberately does not push. Pushing runs against the user's own Kaggle account
with their credentials, and that step is theirs.

Accelerator: CPU. A GPU would not touch this workload -- bwa, samtools and
bcftools have no CUDA path and the job is network-bound -- and on Kaggle a GPU
session is capped at 9 hours against a weekly quota where a CPU session gets 12
with none. The worst batch is projected at 9.8 hours, which fits the CPU limit
and would overrun the GPU one.
"""
from __future__ import annotations

import json
import pathlib
import re
import shutil
import sys

HERE = pathlib.Path(__file__).resolve().parent
NOTEBOOK = HERE / "gong_chifnet_call.ipynb"
USER = "harshinisuresha"
N_BATCHES = 9

BATCH_LINE = re.compile(r"^BATCH = \d+(\s*#.*)?$", re.M)


def main() -> int:
    nb = json.loads(NOTEBOOK.read_text(encoding="utf-8"))
    # locate the one cell that declares BATCH, and fail loudly if it moved
    targets = [
        i for i, c in enumerate(nb["cells"])
        if c.get("cell_type") == "code" and BATCH_LINE.search("".join(c["source"]))
    ]
    if len(targets) != 1:
        print(f"expected exactly one cell declaring BATCH, found {len(targets)}")
        return 1
    cell = targets[0]

    for b in range(1, N_BATCHES + 1):
        d = HERE / "push" / f"b{b}"
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)

        patched = json.loads(json.dumps(nb))  # deep copy
        src = "".join(patched["cells"][cell]["source"])
        src, n = BATCH_LINE.subn(f"BATCH = {b}  # set by make_push_dirs.py", src, count=1)
        if n != 1:
            print(f"batch {b}: BATCH line did not substitute")
            return 1
        patched["cells"][cell]["source"] = src.splitlines(keepends=True)
        # a pushed kernel should carry no stale output from a local run
        for c in patched["cells"]:
            if c.get("cell_type") == "code":
                c["outputs"] = []
                c["execution_count"] = None

        (d / "gong_chifnet_call.ipynb").write_text(
            json.dumps(patched, indent=1, ensure_ascii=False) + "\n", encoding="utf-8"
        )
        (d / "kernel-metadata.json").write_text(
            json.dumps(
                {
                    "id": f"{USER}/gong-chifnet-call-b{b}",
                    "title": f"gong-chifnet-call-b{b}",
                    "code_file": "gong_chifnet_call.ipynb",
                    "language": "python",
                    "kernel_type": "notebook",
                    "is_private": True,
                    "enable_gpu": False,
                    "enable_tpu": False,
                    "enable_internet": True,
                    # The notebook prefers an attached reference dataset and
                    # only falls back to downloading from NCBI. Every other
                    # calling kernel here attaches this; gong's did not, which
                    # is why b1-b5 fell through to the download and died on a
                    # bad URL. calb.fa and calb.gff are what REF_DS looks for.
                    "dataset_sources": ["harshinisuresha/calb-sc5314-reference"],
                    "competition_sources": [],
                    "model_sources": [],
                    "kernel_sources": [],
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
        print(f"  push/b{b}  BATCH = {b}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

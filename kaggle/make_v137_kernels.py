"""Build the v1.37 kernels: 51 C. albicans runs from PRJNA1394484, 4 per kernel.

The ``deepvariant_batch4`` notebook already does the whole job -- pull FASTQ
from ENA, align with bwa, call with DeepVariant against the SC5314 reference
dataset. These lineages are SN95 derivatives of SC5314, so that is the correct
reference and the calling path is byte-identical to the one behind every
DeepVariant number in the manuscript. This copies the notebook once per batch
and swaps only the run list. Nothing else about the notebook changes.

The cohort is fixed by ANALYSIS_PLAN.md v1.37 and read from
``data/validation/v137_cohort.json`` rather than pasted here, so a mismatch
with the registration is a crash and not a silent substitution.

Batches are filled in sorted-accession order, so which run lands in which
kernel is determined by the accessions and not by anything about the data.

Usage:
    python kaggle/make_v137_kernels.py
"""

from __future__ import annotations

import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "kaggle" / "deepvariant_batch4"
COHORT = REPO / "data" / "validation" / "v137_cohort.json"
PER_KERNEL = 4
EXPECTED_EVOLVED = 47
EXPECTED_PARENTS = 4

OLD_RUNS = 'RUNS = ["SRR1542425", "SRR1544598", "SRR1544616", "SRR1544621"]\n'


def registered_runs() -> list[str]:
    """The 51 accessions v1.37 fixes, checked against the registration."""
    payload = json.loads(COHORT.read_text(encoding="utf-8"))
    runs = payload["runs"]
    evolved = [r for r in runs if r["arm"] == "evolved"]
    parents = [r for r in runs if r["arm"] == "parent"]
    if len(evolved) != EXPECTED_EVOLVED or len(parents) != EXPECTED_PARENTS:
        raise SystemExit(
            f"cohort has {len(evolved)} evolved and {len(parents)} parents; "
            f"v1.37 registers {EXPECTED_EVOLVED} and {EXPECTED_PARENTS}"
        )
    return sorted(r["run"] for r in runs)


def build(runs: list[str]) -> list[Path]:
    nb_text = (TEMPLATE / "deepvariant.ipynb").read_text(encoding="utf-8")
    meta = json.loads((TEMPLATE / "kernel-metadata.json").read_text(encoding="utf-8"))

    encoded_old = json.dumps(OLD_RUNS)[1:-1]
    if nb_text.count(encoded_old) != 1:
        raise SystemExit(
            f"expected exactly one RUNS line in the template, found "
            f"{nb_text.count(encoded_old)}"
        )

    batches = [runs[i : i + PER_KERNEL] for i in range(0, len(runs), PER_KERNEL)]
    written: list[Path] = []
    for n, batch in enumerate(batches, start=1):
        new_runs = "RUNS = " + json.dumps(batch) + "\n"
        encoded_new = json.dumps(new_runs)[1:-1]
        out_dir = REPO / "kaggle" / f"v137_batch_{n}"
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "deepvariant.ipynb").write_text(
            nb_text.replace(encoded_old, encoded_new), encoding="utf-8"
        )
        kernel_meta = dict(meta)
        kernel_meta["id"] = f"harshinisuresha/mycoamr-v137-batch-{n}"
        kernel_meta["title"] = f"mycoamr v137 batch {n}"
        kernel_meta["enable_gpu"] = False
        (out_dir / "kernel-metadata.json").write_text(
            json.dumps(kernel_meta, indent=1) + "\n", encoding="utf-8"
        )
        written.append(out_dir)
        print(f"  {out_dir.relative_to(REPO)}: {' '.join(batch)}")
    return written


def main() -> int:
    runs = registered_runs()
    print(f"{len(runs)} registered runs, {PER_KERNEL} per kernel")
    written = build(runs)
    print(f"wrote {len(written)} kernels")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Build v1.40's DeepVariant kernels: 28 C. tropicalis isolates, 4 per kernel.

    python kaggle/make_deepvariant_v140_kernels.py

v1.40 needs an orthogonal caller on the Fan 2023 cohort. Those isolates are
called by bcftools alone today, and scoring a posterior built from bcftools'
own read counts against bcftools' own genotypes would be circular.

This copies the DeepVariant notebook that produced the manuscript's four
original isolates and swaps exactly two things: the run list, and the
reference from C. albicans SC5314 to C. tropicalis MYA-3404. The calling path
-- bwa, the WGS model, the shard count, the failure reporting -- is otherwise
byte-identical, so the comparison is not confounded by a changed pipeline.

The accessions are recomputed from the cohort file and cross-checked against
the list pinned in ANALYSIS_PLAN.md v1.40, so drift between the plan and the
kernels is a crash rather than a silent substitution.
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "kaggle" / "deepvariant_batch4"
COHORT = REPO / "data" / "fan2023" / "v138_cohort_resolved.tsv"
PLAN = REPO / "ANALYSIS_PLAN.md"
PER_KERNEL = 4
N_ISOLATES = 28
DATASET = "harshinisuresha/ctropicalis-mya3404-reference"


def registered_runs() -> list[str]:
    """The 28 accessions v1.40 fixes, by the rule the plan states."""
    with COHORT.open(encoding="utf-8") as fh:
        runs = sorted(r["resolved_run"] for r in csv.DictReader(fh, delimiter="\t")
                      if r["resolved_run"])
    chosen = runs[:N_ISOLATES]
    if len(chosen) < N_ISOLATES:
        raise SystemExit(f"only {len(chosen)} resolved runs in the cohort")

    # Cross-check against the plan's pinned block: the registration is the
    # authority, and a mismatch means one of the two has moved.
    plan = PLAN.read_text(encoding="utf-8")
    section = plan[plan.index("## v1.40"):]
    pinned = re.findall(r"\bSRR\d+\b", section[:section.index("### The test")])
    if sorted(set(pinned)) != sorted(chosen):
        raise SystemExit(
            f"plan pins {len(set(pinned))} accessions, cohort gives "
            f"{len(chosen)}; symmetric difference "
            f"{sorted(set(pinned) ^ set(chosen))[:6]}")
    return chosen


def build(runs: list[str]) -> list[Path]:
    nb_text = (TEMPLATE / "deepvariant.ipynb").read_text(encoding="utf-8")
    meta = json.loads((TEMPLATE / "kernel-metadata.json").read_text(encoding="utf-8"))

    # C. albicans -> C. tropicalis. The template takes its reference only from
    # the mounted dataset, so there is no download URL to correct here.
    # The dataset slug is named inside the notebook as well as in the
    # metadata, so both must move or the kernel mounts C. albicans and then
    # looks for a C. tropicalis file in it.
    swapped = nb_text.replace("calb-sc5314-reference",
                              DATASET.split("/", 1)[1])
    swapped = swapped.replace("calb.fa", "ctrop.fa")
    if "calb" in swapped:
        raise SystemExit("a C. albicans reference survived the swap")
    if swapped.count("ctrop.fa") != nb_text.count("calb.fa") or \
            swapped.count(DATASET.split("/", 1)[1]) != 1:
        raise SystemExit("reference swap changed the number of references")
    nb = json.loads(swapped)

    old = 'RUNS = ["SRR1542425", "SRR1544598", "SRR1544616", "SRR1544621"]\n'
    hits = [(ci, li)
            for ci, cell in enumerate(nb["cells"]) if cell["cell_type"] == "code"
            for li, line in enumerate(cell["source"]) if line == old]
    if len(hits) != 1:
        raise SystemExit(f"expected one RUNS line, found {len(hits)}")
    cell_i, line_i = hits[0]

    written = []
    for start in range(0, len(runs), PER_KERNEL):
        batch = runs[start:start + PER_KERNEL]
        tag = start // PER_KERNEL + 1
        out = REPO / "kaggle" / f"deepvariant_v140_{tag}"
        out.mkdir(exist_ok=True)

        this_nb = json.loads(json.dumps(nb))
        listed = ", ".join(f'"{r}"' for r in batch)
        this_nb["cells"][cell_i]["source"][line_i] = f"RUNS = [{listed}]\n"
        (out / "deepvariant.ipynb").write_text(
            json.dumps(this_nb, indent=1) + "\n", encoding="utf-8")

        this_meta = dict(meta)
        this_meta["id"] = f"harshinisuresha/mycoamr-deepvariant-v140-batch-{tag}"
        this_meta["title"] = f"mycoamr DeepVariant v140 batch {tag}"
        this_meta["dataset_sources"] = [DATASET]
        (out / "kernel-metadata.json").write_text(
            json.dumps(this_meta, indent=1) + "\n", encoding="utf-8")

        code = "".join("".join(c["source"]) for c in this_nb["cells"]
                       if c["cell_type"] == "code")
        for keep in ("--model_type=WGS", "num_shards", "bwa", "ctrop.fa"):
            if keep not in code:
                raise SystemExit(f"{out.name}: lost {keep}")
        found = set(re.findall(r"\bSRR\d+\b", code))
        if found != set(batch):
            raise SystemExit(f"{out.name}: accessions {found} != {set(batch)}")

        written.append(out)
        print(f"  {out.name}: {' '.join(batch)}")
    return written


if __name__ == "__main__":
    chosen = registered_runs()
    print(f"{len(chosen)} isolates, {PER_KERNEL} per kernel, "
          f"reference C. tropicalis MYA-3404")
    built = build(chosen)
    print(f"  wrote {len(built)} kernels; the plan's pinned list matches the cohort")

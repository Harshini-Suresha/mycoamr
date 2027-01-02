"""Generate Kaggle kernels that call the v1.58 CHIF-NET arms.

Outcome is the per-window homozygous fraction, so the atlas notebook is the
right engine: it already emits per-run ``<run>.windows.tsv`` with het and hom
counts at the registered parameters (window 10 kb, MIN_DEPTH 10,
MIN_FRACTION 0.8, MIN_QUAL 30, MIN_VAR_DP 10). Nothing about the analysis
lives here; this only selects isolates and splits them into batches.

Arms, per ANALYSIS_PLAN.md v1.58:
  A  48 isolates carrying a functionally supported ERG11 substitution
  B  96 of 218 carrying a substitution without functional support, sampled
     with the registered seed
  C 104 ERG11 wild-type

Run from the repository root.
"""

from __future__ import annotations

import csv
import json
import pathlib
import random
import re
import sys

REPO = pathlib.Path(__file__).resolve().parents[1]
TEMPLATE_DIR = REPO / "kaggle" / "loh_atlas_a"
MANIFEST = REPO / "data" / "gong2023" / "gong2023_manifest.tsv"
CARRIERS = REPO / "data" / "gong2023" / "gong2023_erg11_cohort.tsv"
STUDY = "PRJNA689765"

SEED = 20270102          # registered in v1.58, fixed before any call
ARM_B_SAMPLE = 96        # registered
BATCH_SIZE = 12
SLUG = "mycoamr-v158-chifnet-loh"


def arms() -> dict[str, list[str]]:
    carriers = {
        r["run_accession"].strip()
        for r in csv.DictReader(CARRIERS.open(encoding="utf-8"), delimiter="\t")
    }
    rows = list(csv.DictReader(MANIFEST.open(encoding="utf-8"), delimiter="\t"))
    a, b, c = [], [], []
    for r in rows:
        run = r["run_accession"].strip()
        if not run:
            continue
        if run in carriers:
            a.append(run)
        elif r["erg11"].strip() == "WT":
            c.append(run)
        else:
            b.append(run)
    a.sort(), b.sort(), c.sort()
    # Sampled, not truncated: the draw is seeded and fixed in the plan.
    rng = random.Random(SEED)
    b_sample = sorted(rng.sample(b, ARM_B_SAMPLE))
    return {"A": a, "B": b_sample, "C": c, "_B_full": b}


def main() -> int:
    groups = arms()
    # Interleave the arms so every batch carries all three. A batch that
    # fails or is cancelled then costs a slice of each arm rather than a
    # whole arm, and a partial cohort stays balanced instead of becoming
    # arm-shaped. Deterministic: same seed, same order, every time.
    rng_order = random.Random(SEED + 1)
    pools = {k: list(groups[k]) for k in ("A", "B", "C")}
    for v in pools.values():
        rng_order.shuffle(v)
    runs = []
    while any(pools.values()):
        for k in ("A", "B", "C"):
            if pools[k]:
                runs.append(pools[k].pop())
    assert len(runs) == len(set(runs)), "duplicate run accession"
    print(f"arm A {len(groups['A'])}, arm B {len(groups['B'])} "
          f"of {len(groups['_B_full'])}, arm C {len(groups['C'])}")
    print(f"total isolates to call: {len(runs)}")

    template = json.loads((TEMPLATE_DIR / "loh_atlas.ipynb").read_text())
    meta_t = json.loads((TEMPLATE_DIR / "kernel-metadata.json").read_text())

    batches = [runs[i:i + BATCH_SIZE]
               for i in range(0, len(runs), BATCH_SIZE)]
    total = len(batches)
    print(f"{total} batches of up to {BATCH_SIZE}")

    arm_of = {}
    for name in ("A", "B", "C"):
        for r in groups[name]:
            arm_of[r] = name

    for n, batch in enumerate(batches, 1):
        nb = json.loads(json.dumps(template))
        block = "RUN_STUDY = [\n" + "".join(
            f'    ("{r}", "{STUDY}"),  # arm {arm_of[r]}\n' for r in batch
        ) + "]"
        replaced = 0
        for cell in nb["cells"]:
            if cell.get("cell_type") != "code":
                continue
            src = "".join(cell["source"])
            if "RUN_STUDY = [" not in src:
                continue
            src, k = re.subn(r"RUN_STUDY = \[.*?\n\]", block, src,
                             count=1, flags=re.S)
            replaced += k
            cell["source"] = src.splitlines(keepends=True)
        assert replaced == 1, f"RUN_STUDY block not found once (got {replaced})"

        out = REPO / "kaggle" / f"v158_chifnet_{n}"
        out.mkdir(parents=True, exist_ok=True)
        (out / "loh_atlas.ipynb").write_text(json.dumps(nb, indent=1) + "\n")
        meta = dict(meta_t)
        meta["id"] = f"harshinisuresha/{SLUG}-{n}"
        meta["title"] = f"mycoamr v158 chifnet loh {n}"
        meta["code_file"] = "loh_atlas.ipynb"
        meta["enable_gpu"] = False
        meta["enable_internet"] = True
        (out / "kernel-metadata.json").write_text(
            json.dumps(meta, indent=1) + "\n")
    print(f"wrote {total} kernel directories: kaggle/v158_chifnet_1..{total}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

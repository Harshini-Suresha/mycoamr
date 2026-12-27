"""Split v1.36 batch 1 into four single-isolate kernels.

    python kaggle/make_v136_retry_kernels.py

Batch 1 packs four isolates into one Kaggle session and they do not fit. They
are the only Illumina MiSeq runs in the 28, ~470-530 bp per read against ~300
elsewhere, so bwa mem and make_examples both do more work per base and the
session reaches the 12 h ceiling before finishing. The ceiling cannot be
raised, so give each isolate its own session: 3-4 h of 12 instead of four
isolates sharing one.

This changes nothing the registration fixes. Same four accessions, same
notebook, same reference dataset, same pipeline, same test. Only the number of
isolates per session differs, which is scheduling and is invisible to the
result. Permitted explicitly by data/validation/v136_retry_rule.md, written
before any verdict existed.

CPU, not GPU: the 30-hour weekly GPU quota is spent, so a GPU-flagged kernel
cannot be pushed at all this week.
"""

import json
import pathlib
import shutil

REPO = pathlib.Path(__file__).resolve().parents[1]
TEMPLATE = REPO / "kaggle" / "deepvariant_v136_1"
RUNS = ["SRR11235415", "SRR11235420", "SRR11235431", "SRR11235432"]
OLD_LINE = 'RUNS = ["SRR11235415", "SRR11235420", "SRR11235431", "SRR11235432"]'


def main() -> int:
    nb_path = next(TEMPLATE.glob("*.ipynb"))
    meta = json.loads((TEMPLATE / "kernel-metadata.json").read_text())
    if meta.get("enable_gpu"):
        raise SystemExit("template is GPU-flagged; the weekly GPU quota is spent")

    written = []
    for n, run in enumerate(RUNS, start=1):
        out = REPO / "kaggle" / f"v136_b1_retry_{n}"
        if out.exists():
            shutil.rmtree(out)
        out.mkdir(parents=True)

        nb = json.loads(nb_path.read_text())
        hits = 0
        for cell in nb["cells"]:
            if cell["cell_type"] != "code":
                continue
            src = "".join(cell["source"])
            if OLD_LINE in src:
                src = src.replace(
                    OLD_LINE,
                    "# One isolate per session: see kaggle/make_v136_retry_kernels.py.\n"
                    f'RUNS = ["{run}"]',
                )
                cell["source"] = src.splitlines(keepends=True)
                hits += 1
        if hits != 1:
            raise SystemExit(f"expected exactly 1 RUNS line, found {hits}")

        name = f"mycoamr-v136-b1-retry-{n}"
        (out / f"{name}.ipynb").write_text(json.dumps(nb, indent=1) + "\n")
        km = dict(meta)
        km["id"] = f"harshinisuresha/{name}"
        km["title"] = f"mycoamr v136 b1 retry {n}"
        km["code_file"] = f"{name}.ipynb"
        km["enable_gpu"] = False
        (out / "kernel-metadata.json").write_text(json.dumps(km, indent=1) + "\n")
        written.append((out.name, run))

    seen = {r for _, r in written}
    if seen != set(RUNS):
        raise SystemExit(f"accession mismatch: {seen} != {set(RUNS)}")
    for d, r in written:
        print(f"  {d}: {r}")
    print(f"  {len(written)} kernels, one isolate each, all CPU")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

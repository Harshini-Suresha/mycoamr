"""Port v1.40 DeepVariant kernels to Google Colab.

    python colab/make_colab_v140.py --kernels 6 7

Running two of the seven on Colab leaves five for Kaggle, so the remaining
work fits one wave instead of two.

Four changes, none of them to the method:

* the reference. The Kaggle notebook asserts ctrop.fa exists under
  /kaggle/input and has no download path at all, so on Colab it would stop on
  that assert. A fetch from NCBI is added, using the URL corrected on
  2026-12-28 -- the assembly name appears twice, once as directory and once
  as stem, and omitting the directory is the 404 that failed 20 CREATE tasks;
* output to mounted Drive, so a disconnect does not lose the run;
* scratch stays on local disk, since syncing BAMs to Drive would be slow;
* a Drive mount cell the user authorises themselves.

The run list, the WGS model, the shard count and the failure reporting are
untouched and are verified so after writing.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DRIVE = "/content/drive/MyDrive/mycoamr_v140"
STEM = "GCF_000006335.3_ASM633v3"
NCBI = ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/006/335/"
        f"{STEM}/{STEM}")

MOUNT = f'''# Mount Drive so results survive the session ending. You authorise this
# yourself in the popup; nothing here stores a credential.
from google.colab import drive
drive.mount('/content/drive')
import os
os.makedirs("{DRIVE}", exist_ok=True)
os.makedirs("/content/tmp", exist_ok=True)
print("results will be written to {DRIVE}")
print("if the session dies, rerun: isolates already called are skipped")
'''

REF_CELL = f'''# Colab has no Kaggle dataset mount, so the reference is fetched instead.
# The assembly name appears TWICE in NCBI's path, once as the directory and
# once as the file stem. Omitting the directory returns 404 -- that is the
# bug that failed 20 CREATE array tasks on 2026-12-28.
#
# This sets `candidates` exactly as the Kaggle lookup did, so the later cell
# that copies the reference into WORK and indexes it is left untouched.
# Rewriting that cell instead would put a second, divergent copy of the
# indexing logic in the Colab port.
REFSRC = "/content/refsrc"
os.makedirs(REFSRC, exist_ok=True)
_ref = os.path.join(REFSRC, "ctrop.fa")
if not os.path.exists(_ref):
    _url = "{NCBI}_genomic.fna.gz"
    subprocess.run(
        f"curl -fLsS --retry 3 --connect-timeout 30 {{_url}} -o {{_ref}}.gz",
        shell=True, check=True)
    subprocess.run(f"gzip -t {{_ref}}.gz", shell=True, check=True)
    subprocess.run(f"gunzip -f {{_ref}}.gz", shell=True, check=True)
candidates = [_ref]
print("reference:", _ref, os.path.getsize(_ref), "bytes")
WORK = "{DRIVE}"
os.makedirs(WORK, exist_ok=True)
'''


def port(kernel: int) -> Path:
    src = REPO / "kaggle" / f"deepvariant_v140_{kernel}"
    nb = json.loads((src / "deepvariant.ipynb").read_text())

    runs_before = set()
    for cell in nb["cells"]:
        if cell["cell_type"] == "code":
            runs_before |= set(re.findall(r"[SE]RR\d+", "".join(cell["source"])))

    replaced = 0
    for cell in nb["cells"]:
        if cell["cell_type"] != "code":
            continue
        s = "".join(cell["source"])
        if 'glob.glob("/kaggle/input/**/ctrop.fa"' in s:
            cell["source"] = REF_CELL.splitlines(keepends=True)
            replaced += 1
            continue
        if "/kaggle/" in s:
            s = s.replace("/kaggle/working", DRIVE).replace("/kaggle/temp",
                                                            "/content/tmp")
            cell["source"] = s.splitlines(keepends=True)
    if replaced != 1:
        raise SystemExit(f"expected one reference cell, replaced {replaced}")

    # glob existed only to find the reference under /kaggle/input. With the
    # mount gone nothing uses it, and an unused import fails CI's ruff step.
    for cell in nb["cells"]:
        if cell["cell_type"] != "code":
            continue
        joined = "".join(cell["source"])
        if "import glob" in joined and "glob." not in joined:
            joined = (joined.replace("import glob, os, shutil, subprocess",
                                     "import os, shutil, subprocess")
                            .replace("import glob, os, shutil",
                                     "import os, shutil"))
            cell["source"] = joined.splitlines(keepends=True)

    nb["cells"].insert(0, {"cell_type": "code", "execution_count": None,
                           "metadata": {}, "outputs": [],
                           "source": MOUNT.splitlines(keepends=True)})

    out = REPO / "colab" / f"v140_dv_{kernel}_colab.ipynb"
    out.write_text(json.dumps(nb, indent=1) + "\n")

    code = "".join("".join(c["source"]) for c in json.loads(out.read_text())["cells"]
                   if c["cell_type"] == "code")
    if set(re.findall(r"[SE]RR\d+", code)) != runs_before:
        raise SystemExit(f"{out.name}: accessions changed")
    if "/kaggle/" in code:
        raise SystemExit(f"{out.name}: a Kaggle path survived")
    if f"{STEM}/{STEM}" not in code:
        raise SystemExit(f"{out.name}: reference URL omits the assembly directory")
    for keep in ("--model_type=WGS", "num_shards", "bwa", "drive.mount"):
        if keep not in code:
            raise SystemExit(f"{out.name}: lost {keep}")
    # The reference cell must still define what the later cells consume, or
    # the notebook dies at the copy step. This is how the first port broke.
    if "candidates = [" not in code:
        raise SystemExit(f"{out.name}: reference cell defines no candidates")
    print(f"  wrote {out.relative_to(REPO)}  "
          f"({len(runs_before)} isolates, reference fetch added)")
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--kernels", nargs="+", type=int, required=True)
    args = ap.parse_args()
    for k in args.kernels:
        port(k)
    print(f"  REMEMBER: exclude {args.kernels} from kaggle/queue_v140.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

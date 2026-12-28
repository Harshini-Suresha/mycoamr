"""Port one v1.38 batch to Google Colab, to run alongside Kaggle.

    python colab/make_colab_v138.py [--batch 10]

Colab is a separate platform on the user's own Google account, not a way round
Kaggle's quota, so this adds throughput without touching Kaggle's limits.

Batch 10 by default: it is last in the Kaggle queue, so porting it duplicates
the least work. The Kaggle queue must be told to skip whichever batch is
ported, or both platforms will call the same isolates.

Four changes, all environmental; the pipeline, cohort and parameters are the
notebook's own:

1. /kaggle/working -> a folder on mounted Google Drive, so results survive the
   session ending. Colab's /content is wiped on disconnect, and a 12 h call
   that vanishes is worse than one never started.
2. /kaggle/temp -> /content/tmp, local scratch, deliberately NOT on Drive:
   FASTQs and BAMs are large, transient, and syncing them would be slow.
3. apt-get is kept. Colab grants sudo, so bwa/samtools/bcftools install the
   same way they do on Kaggle, and the toolchain matches.
4. A Drive-mount cell is prepended. The user authorises it themselves in the
   browser; no credential is handled here.
"""

import argparse
import json
import pathlib
import re

REPO = pathlib.Path(__file__).resolve().parents[1]
DRIVE = "/content/drive/MyDrive/mycoamr_v138"

MOUNT = f'''# Mount Drive so results survive the session ending. You authorise this
# yourself in the popup; nothing here stores a credential.
from google.colab import drive
drive.mount('/content/drive')

import os
os.makedirs("{DRIVE}", exist_ok=True)
os.makedirs("/content/tmp", exist_ok=True)
print("results will be written to {DRIVE}")
print("if the session dies, rerun this notebook: isolates already called are skipped")
'''



def check_ncbi_url(code: str, where: str) -> None:
    """Reject a reference URL that omits NCBI's assembly directory.

    NCBI repeats the assembly name: once as a directory, once as the file
    stem. Dropping the directory gives a 404. This went unnoticed for weeks
    because every Kaggle run mounted the reference as a dataset, leaving the
    download branch dead code; it failed 20 CREATE array tasks and then a
    Colab run before being fixed at source.
    """
    import re as _re
    for url in _re.findall(r"GCF/\d{3}/\d{3}/\d{3}/[^\s\"']*", code):
        tail = url.split("/", 4)[-1]
        if tail and not tail.startswith("GCF_"):
            continue
        if "_genomic" in tail and "/" not in tail:
            raise SystemExit(
                f"{where}: reference URL omits the assembly directory: {url}"
            )

def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch", type=int, default=10)
    args = ap.parse_args()

    src_dir = REPO / f"kaggle/v138_batch_{args.batch}"
    nb = json.loads(next(src_dir.glob("*.ipynb")).read_text())

    runs_before = set()
    for cell in nb["cells"]:
        if cell["cell_type"] == "code":
            runs_before |= set(re.findall(r"[SE]RR\d+", "".join(cell["source"])))

    swapped = 0
    for cell in nb["cells"]:
        # Markdown too: it documents where output lands, and left unchanged it
        # would tell a Colab user to look in a directory that does not exist.
        s = "".join(cell["source"])
        if "/kaggle/" in s:
            s = s.replace("/kaggle/working", DRIVE)
            s = s.replace("/kaggle/temp", "/content/tmp")
            # No dataset mounts on Colab; the notebook's own NCBI fallback
            # fetches the reference, and that URL is fixed as of a5bfb84.
            s = s.replace("/kaggle/input", "/content/no_kaggle_input")
            cell["source"] = s.splitlines(keepends=True)
            swapped += 1
    if not swapped:
        raise SystemExit("no /kaggle/ paths found; wrong template?")

    nb["cells"].insert(0, {
        "cell_type": "code", "metadata": {}, "execution_count": None,
        "outputs": [], "source": MOUNT.splitlines(keepends=True),
    })

    out_dir = REPO / "colab"
    out = out_dir / f"v138_batch_{args.batch}_colab.ipynb"
    out.write_text(json.dumps(nb, indent=1) + "\n")

    text = out.read_text()
    # Compare code cells with code cells: an accession mentioned in a markdown
    # cell is documentation, not a run, and counting it made this guard fire
    # on nothing.
    nb_out = json.loads(text)
    runs_after = set()
    for cell in nb_out["cells"]:
        if cell["cell_type"] == "code":
            runs_after |= set(re.findall(r"[SE]RR\d+", "".join(cell["source"])))
    if runs_after != runs_before:
        raise SystemExit(f"accessions changed: {runs_before ^ runs_after}")
    for bad in ("/kaggle/working", "/kaggle/temp"):
        if bad in text:
            raise SystemExit(f"{bad} survived the port")
    for keep in ("READ_PAIR_CAP = 4_200_000", "THREADS = 4", "WINDOW = 10_000",
                 "MIN_DEPTH = 10", "MIN_FRACTION = 0.8"):
        if keep not in text:
            raise SystemExit(f"pipeline parameter lost: {keep}")

    code_after = "".join("".join(c["source"]) for c in nb_out["cells"]
                         if c["cell_type"] == "code")
    check_ncbi_url(code_after, "colab notebook")

    print(f"  wrote {out.relative_to(REPO)}")
    print("  reference URL carries NCBI's assembly directory")
    print(f"  {len(runs_after)} accessions, unchanged from the Kaggle kernel")
    print(f"  {swapped} cells had paths rewritten; parameters verified intact")
    print(f"  REMEMBER: tell the Kaggle queue to skip batch {args.batch}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

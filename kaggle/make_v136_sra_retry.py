"""Attempt 2 for SRR11235432: same isolate, reads from NCBI instead of EBI.

    python kaggle/make_v136_sra_retry.py

Attempt 1 (v136_b1_retry_4) failed on the download, not the pipeline: ENA's
FTP truncated the transfer twelve times over ~75 minutes with curl rc=18 and
left a 66 MB .part file. No reads arrived, so nothing was aligned or called.

This kernel fetches the same accession from NCBI SRA with prefetch and
fasterq-dump -- the fetch already written and used in hpc/call_deepvariant.py.
Permitted by the amendment in data/validation/v136_retry_rule.md, which was
written before this kernel and explains why a mirror is not the method: same
accession, same submitted reads, alignment and calling untouched, and a
transport error offers no number to steer towards.

Attempt 2 of 2. If this fails, SRR11235432 is a reported failure, is not
replaced, and v1.36 scores on 27.
"""

import json
import pathlib
import re
import shutil

REPO = pathlib.Path(__file__).resolve().parents[1]
SRC = REPO / "kaggle" / "v136_b1_retry_4"
OUT = REPO / "kaggle" / "v136_b1_sra"
RUN = "SRR11235432"
NAME = "mycoamr-v136-b1-sra"

SRA_FETCH = '''
def fetch(run, dest_dir):
    """Fetch this isolate's reads from NCBI SRA rather than EBI.

    Replaces the ENA fetch, which truncated twelve times for this accession.
    Same reads, different mirror; see data/validation/v136_retry_rule.md.
    Keeps the original's signature and sorted-pair return, so the run loop
    below is untouched.
    """
    import glob as _glob
    os.makedirs(dest_dir, exist_ok=True)
    r1 = os.path.join(dest_dir, run + "_1.fastq.gz")
    r2 = os.path.join(dest_dir, run + "_2.fastq.gz")
    if all(os.path.exists(p) and subprocess.run(
            ["gzip", "-t", p], capture_output=True).returncode == 0
            for p in (r1, r2)):
        return [r1, r2]
    sra = os.path.join(dest_dir, run + ".sra")
    if not os.path.exists(sra):
        subprocess.run(["prefetch", "--max-size", "50G", "-O", dest_dir, run],
                       check=True)
        hit = _glob.glob(os.path.join(dest_dir, "**", run + ".sra"),
                         recursive=True)
        if not hit:
            raise RuntimeError("prefetch produced no .sra for " + run)
        sra = hit[0]
    subprocess.run(["fasterq-dump", "--split-files", "--threads", "4",
                    "-O", dest_dir, sra], check=True)
    for mate in (1, 2):
        plain = os.path.join(dest_dir, f"{run}_{mate}.fastq")
        if not os.path.exists(plain):
            raise RuntimeError(f"fasterq-dump gave no mate {mate} for {run}")
        subprocess.run(["gzip", "-f", plain], check=True)
    os.remove(sra)
    return [r1, r2]
'''


def main() -> int:
    nb = json.loads(next(SRC.glob("*.ipynb")).read_text())
    meta = json.loads((SRC / "kernel-metadata.json").read_text())

    swapped_fetch = swapped_env = 0
    for cell in nb["cells"]:
        if cell["cell_type"] != "code":
            continue
        s = "".join(cell["source"])
        if "def ena_urls(run):" in s and "def fetch(run, dest_dir):" in s:
            head = s[:s.index("def ena_urls(run):")]
            cell["source"] = (head + SRA_FETCH).splitlines(keepends=True)
            swapped_fetch += 1
        elif "micromamba create" in s:
            # sra-tools joins the env rather than arriving via apt: this
            # notebook builds its whole toolchain with micromamba, and mixing
            # a system sra-toolkit with the env's python risks the same
            # interpreter mismatch the zipapp fix exists to prevent.
            old = "python=3.10 bwa samtools parallel"
            if old not in s:
                raise SystemExit("micromamba env line not as expected")
            cell["source"] = s.replace(
                old, old + " sra-tools").splitlines(keepends=True)
            swapped_env += 1
    if swapped_fetch != 1:
        raise SystemExit(f"expected 1 fetch cell, rewrote {swapped_fetch}")
    if swapped_env != 1:
        raise SystemExit(f"expected 1 env cell, rewrote {swapped_env}")

    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True)
    (OUT / f"{NAME}.ipynb").write_text(json.dumps(nb, indent=1) + "\n")
    meta.update({"id": f"harshinisuresha/{NAME}", "title": "mycoamr v136 b1 sra",
                 "code_file": f"{NAME}.ipynb", "enable_gpu": False})
    (OUT / "kernel-metadata.json").write_text(json.dumps(meta, indent=1) + "\n")

    text = (OUT / f"{NAME}.ipynb").read_text()
    code = "".join("".join(c["source"]) for c in json.loads(text)["cells"]
                   if c["cell_type"] == "code")
    accs = set(re.findall(r"[SE]RR\d+", code))
    if accs != {RUN}:
        raise SystemExit(f"accessions wrong: {accs}")
    if "ftp.sra.ebi.ac.uk" in code:
        raise SystemExit("ENA fetch survived")
    for keep in ("sra-tools", "prefetch", "fasterq-dump", "--model_type=WGS",
                 "num_shards=4", "deepvariant_failures.tsv"):
        if keep not in code:
            raise SystemExit(f"lost: {keep}")
    print(f"  wrote {OUT.relative_to(REPO)}")
    print(f"  single accession {RUN}, SRA fetch in, ENA fetch out")
    print("  deepvariant invocation and failure reporting intact")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

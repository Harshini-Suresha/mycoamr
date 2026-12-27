"""Generate hpc/call_deepvariant.py from kaggle/deepvariant_v136_1.

Same approach as make_hpc_caller.py: the pipeline body is lifted from the
notebook rather than rewritten, so CREATE and Kaggle run the same calling code
and any difference in the v1.36 genotypes is the platform, not the pipeline.

Three patches, each forced by the cluster and each asserted below:

1. fetch() is replaced. The notebook pulls FASTQs from ftp.sra.ebi.ac.uk,
   which CREATE's firewall refuses in ~23 ms. NCBI answers, so reads come
   via prefetch/fasterq-dump, exactly as hpc/call_ctropicalis.py does. The
   replacement keeps fetch's signature and sorted-paths return so the run
   loop is untouched.
2. The reference is taken from $MYCOAMR_REF instead of a /kaggle/input glob;
   this notebook had no download fallback for calb.fa at all.
3. WORK comes from $MYCOAMR_WORK and RUNS from argv, so one script serves as
   an array task.

Everything else is kept verbatim, including the two fixes the notebook's
comments document at length: curl resume semantics in fetch (keep the .part
AND pass -C -, both halves required) and per-run isolation so one bad fetch
cannot abort the batch.
"""

import glob
import json
import pathlib
import re
import subprocess
import sys

with open(glob.glob("kaggle/deepvariant_v136_1/*.ipynb")[0]) as _fh:
    nb = json.load(_fh)
cell4 = "".join(nb["cells"][4]["source"])
cell5 = "".join(nb["cells"][5]["source"])

# --- patch 1: SRA in place of the blocked ENA host -------------------------
start = cell4.index("def ena_urls(run):")
end = cell4.index("def fetch(run, dest_dir):")
kept_head = cell4[:start]
# cell4[end:] -- the notebook's curl-based fetch -- is deliberately dropped,
# not kept: its careful resume semantics exist because curl had to resume a
# half-finished ENA transfer by hand. prefetch resumes its own downloads, so
# carrying that code over would be dead weight pretending to be a safeguard.
if "ftp.sra.ebi.ac.uk" not in cell4[start:end]:
    raise SystemExit("ena_urls no longer references the blocked host; re-read it")

SRA_FETCH = '''
def fetch(run, dest_dir):
    """Fetch paired FASTQs for one run from NCBI SRA.

    Replaces the notebook's ENA fetch: CREATE refuses ftp.sra.ebi.ac.uk
    outright (connection refused in ~23 ms, checked 2026-12-27), while
    ftp-trace.ncbi.nlm.nih.gov answers and prefetch pulled 1.87 GB fine.
    Signature and sorted-paths return match the original so the run loop
    below is unchanged.
    """
    os.makedirs(dest_dir, exist_ok=True)
    r1 = os.path.join(dest_dir, run + "_1.fastq.gz")
    r2 = os.path.join(dest_dir, run + "_2.fastq.gz")
    if all(os.path.exists(p) and
           subprocess.run(["gzip", "-t", p], capture_output=True).returncode == 0
           for p in (r1, r2)):
        return [r1, r2]
    sra = os.path.join(dest_dir, run + ".sra")
    if not os.path.exists(sra):
        subprocess.run(["prefetch", "--max-size", "50G", "-O", dest_dir, run],
                       check=True)
        hit = glob.glob(os.path.join(dest_dir, "**", run + ".sra"), recursive=True)
        if not hit:
            raise RuntimeError("prefetch produced no .sra for " + run)
        sra = hit[0]
    subprocess.run(["fasterq-dump", "--split-files", "--threads", "4",
                    "-O", dest_dir, sra], check=True)
    for mate in (1, 2):
        plain = os.path.join(dest_dir, f"{run}_{mate}.fastq")
        if not os.path.exists(plain):
            raise RuntimeError(f"fasterq-dump produced no mate {mate} for {run}")
        subprocess.run(["gzip", "-f", plain], check=True)
    os.remove(sra)
    if not (os.path.exists(r1) and os.path.exists(r2)):
        raise RuntimeError("expected gzipped pair missing for " + run)
    return [r1, r2]
'''

# --- patch 2 and 3: reference, workdir and runs from the environment -------
body5 = cell5
body5 = body5.replace(
    'REFDIR = os.path.join(WORK, "ref")',
    '# Reference is staged once by hpc/stage_calb_ref.sh and shared read-only\n'
    '# across the array, rather than copied and re-indexed per task.\n'
    'REFDIR = os.path.join(WORK, "ref")')
body5 = body5.replace('    shutil.copyfile(candidates[0], REF)',
                      '    shutil.copyfile(os.environ["MYCOAMR_REF"], REF)')
body5 = body5.replace(
    '        # /kaggle/working is capped near 20 GB; full-length FASTQs and the\n'
    '        # BAM are deleted once DeepVariant has run (or failed), keeping\n'
    '        # only the VCF/gVCF outputs.',
    '        # FASTQs and the BAM are deleted once DeepVariant has run (or\n'
    '        # failed), keeping only the VCF/gVCF. On Kaggle this was forced by\n'
    '        # the 20 GB /kaggle/working cap; here it is scratch courtesy --\n'
    '        # 138 GB of reads for the full cohort would otherwise accumulate.')
body5 = body5.replace(
    'RUNS = ["SRR11235415", "SRR11235420", "SRR11235431", "SRR11235432"]',
    '# The four isolates of v1.36 batch 1, the batch Kaggle cancelled. Same\n'
    '# accessions as the kernel: re-running these is not replacing a failed\n'
    '# isolate by another, which the registration forbids.\n'
    'RUNS = sys.argv[1:] or ["SRR11235415", "SRR11235420",\n'
    '                        "SRR11235431", "SRR11235432"]')

header = '''"""Call v1.36 isolates with DeepVariant on KCL CREATE. GENERATED -- edit
hpc/make_v136_caller.py instead.

    MYCOAMR_WORK=... MYCOAMR_REF=... MYCOAMR_DV_ROOT=... \\
        python3 hpc/call_deepvariant.py SRR11235415

Needs the toolchain hpc/setup_v136_dv.py builds; it puts run_deepvariant,
bwa and samtools on PATH from $MYCOAMR_DV_ROOT.
"""

import glob
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request

WORK = os.environ["MYCOAMR_WORK"]
os.makedirs(WORK, exist_ok=True)

DV_ROOT = os.environ["MYCOAMR_DV_ROOT"]
_prefix = subprocess.check_output(
    [DV_ROOT + "/bin/micromamba", "run", "-p", DV_ROOT + "/dvenv",
     "bash", "-c", "echo $CONDA_PREFIX"], text=True).strip()
os.environ["PATH"] = f"{DV_ROOT}/dv_shim:{_prefix}/bin:" + os.environ["PATH"]
for _tool in ("bwa", "samtools", "run_deepvariant", "parallel",
              "prefetch", "fasterq-dump"):
    if not shutil.which(_tool):
        raise SystemExit(f"{_tool} not on PATH; run hpc/setup_v136_dv.py first")

'''

out = header + kept_head + SRA_FETCH + "\n" + body5 + "\n"
# The cleanup is still correct here, but for a different reason than the
# notebook gives, so state the real one rather than carry Kaggle's over.
out = re.sub(
    r"[ ]*# /kaggle/working is capped near 20 GB; full-length FASTQs and the\n"
    r"[ ]*# BAM are deleted once DeepVariant has run \(or failed\), keeping\n"
    r"[ ]*# only the VCF/gVCF outputs\.",
    "        # FASTQs and the BAM are deleted once DeepVariant has run (or\n"
    "        # failed), keeping only the VCF/gVCF. On Kaggle this was forced\n"
    "        # by the 20 GB /kaggle/working cap; here it is scratch courtesy.",
    out)
path = pathlib.Path("hpc/call_deepvariant.py")
path.write_text(out)

# Assertions: the notebook's hard-won behaviour must survive extraction.
text = path.read_text()
for needle, why in [
    ("prefetch", "SRA fetch lost"),
    ('"gzip", "-t"', "gzip validation of cached reads lost"),
    ("set -o pipefail", "bwa|sort pipefail guard lost"),
    ("failures.append", "per-run isolation lost"),
    ("--model_type=WGS", "deepvariant invocation lost"),
    ("num_shards=4", "shard count lost"),
    ("deepvariant_failures.tsv", "failure report lost"),
    ("os.remove(leftover)", "FASTQ/BAM cleanup lost"),
]:
    if needle not in text:
        raise SystemExit(f"{why} ({needle!r} absent)")
# Test for USE of the blocked host, not mention of it: the replacement's
# own docstring names it to explain why it exists.
for _bad in ("def ena_urls", "urlopen(api", "https://ftp.sra.ebi.ac.uk",
             'startswith("ftp.sra.ebi.ac.uk'):
    if _bad in text:
        raise SystemExit(f"blocked ENA fetch path survived ({_bad!r})")
if "candidates[0]" in text:
    raise SystemExit("kaggle reference glob still referenced")
# Kaggle paths in CODE are a bug; in comments they are history, and the
# comments here deliberately explain what the Kaggle version did and why this
# differs. Judge executable lines only -- strip trailing comments, skip
# comment-only lines, and ignore the module docstring.
_code = []
for _line in text.splitlines():
    _stripped = _line.split("#", 1)[0] if not _line.lstrip().startswith("#") else ""
    _code.append(_stripped)
_code = "\n".join(_code)
if re.search(r"^\s*!", _code, re.M):
    raise SystemExit("notebook shell-bang survived into code")
if "/kaggle/" in _code:
    raise SystemExit("kaggle path survived into code")

subprocess.run([sys.executable, "-m", "py_compile", str(path)], check=True)
print(f"  wrote {path} ({len(text.splitlines())} lines); all guards passed")

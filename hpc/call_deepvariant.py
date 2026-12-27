"""Call v1.36 isolates with DeepVariant on KCL CREATE. GENERATED -- edit
hpc/make_v136_caller.py instead.

    MYCOAMR_WORK=... MYCOAMR_REF=... MYCOAMR_DV_ROOT=... \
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

import time, urllib.request

def run_bash(cmd):
    # Pipelines must run under bash: /bin/sh (dash) rejects `set -o pipefail`.
    subprocess.run(cmd, shell=True, executable="/bin/bash", check=True)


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

# Copy the reference into WORK and index once: the dataset mount is
# read-only, and re-indexing per run (the old behaviour) is wasted work.
# Reference is staged once by hpc/stage_calb_ref.sh and shared read-only
# across the array, rather than copied and re-indexed per task.
REFDIR = os.path.join(WORK, "ref")
os.makedirs(REFDIR, exist_ok=True)
REF = os.path.join(REFDIR, "calb.fa")
if not os.path.exists(REF):
    shutil.copyfile(os.environ["MYCOAMR_REF"], REF)
if not os.path.exists(REF + ".bwt"):
    subprocess.run(f"bwa index {REF}", shell=True, check=True)
if not os.path.exists(REF + ".fai"):
    subprocess.run(f"samtools faidx {REF}", shell=True, check=True)

# The four isolates of v1.36 batch 1, the batch Kaggle cancelled. Same
# accessions as the kernel: re-running these is not replacing a failed
# isolate by another, which the registration forbids.
RUNS = sys.argv[1:] or ["SRR11235415", "SRR11235420",
                        "SRR11235431", "SRR11235432"]
failures = []
for run in RUNS:
    vcf = os.path.join(WORK, run + ".deepvariant.vcf.gz")
    gvcf = os.path.join(WORK, run + ".deepvariant.gvcf.gz")
    if os.path.exists(vcf) and os.path.exists(gvcf):
        print(run, "already called, skipping", flush=True)
        continue
    print("====", run, flush=True)
    fastqs = []
    bam = os.path.join(WORK, run + ".bam")
    try:
        fastqs = fetch(run, os.path.join(WORK, run))
        assert len(fastqs) >= 2, (run, fastqs)
        r1, r2 = fastqs[0], fastqs[1]
        run_bash(f"set -o pipefail; bwa mem -t 4 {REF} {r1} {r2} | samtools sort -@ 4 -o {bam} -")
        subprocess.run(f"samtools index {bam}", shell=True, check=True)
        print(run, "bam ready", flush=True)
        cmd = (f"run_deepvariant --model_type=WGS --ref={REF} --reads={bam} "
               f"--output_vcf={vcf} --output_gvcf={gvcf} --num_shards=4")
        print("RUNNING", run, flush=True)
        dvlog = os.path.join(WORK, run + ".deepvariant.log")
        with open(dvlog, "w") as _lf:
            _rc = subprocess.run(cmd + f" > {dvlog} 2>&1", shell=True).returncode
        if _rc != 0:
            print(open(dvlog).read()[-4000:], flush=True)
            raise RuntimeError(f"deepvariant exit {_rc} for {run}; log tail above, full log in {dvlog}")
        print(run, "done", flush=True)
    except Exception as err:
        # Per-run isolation: one bad fetch/call no longer aborts the batch.
        failures.append((run, f"{type(err).__name__}: {err}"))
        print(run, "FAILED", failures[-1][1], flush=True)
    finally:
        # FASTQs and the BAM are deleted once DeepVariant has run (or
        # failed), keeping only the VCF/gVCF. On Kaggle this was forced by
        # the 20 GB /kaggle/working cap; here it is scratch courtesy --
        # 138 GB of reads for the full cohort would otherwise accumulate.
        for leftover in fastqs + [bam, bam + ".bai"]:
            if os.path.exists(leftover):
                os.remove(leftover)

with open(os.path.join(WORK, "deepvariant_failures.tsv"), "w") as fh:
    fh.write("run\terror\n")
    for run, err in failures:
        fh.write(f"{run}\t{err}\n")
print(f"failures: {[r for r, _ in failures]}", flush=True)


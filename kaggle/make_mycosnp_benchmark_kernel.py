"""Build the Kaggle kernel that RUNS MycoSNP-NF and measures its genotypes.

Why Kaggle: the local attempt got through reference indexing and five conda
environments before dying on `bad CPU type in executable`. MycoSNP-NF pins
`conda-forge::sed=4.7` and `conda-forge::python=3.8.3`, neither of which has
an osx-arm64 build, so every binary has to come from osx-64, and Rosetta 2 is
not installed on the Mac. All three specs have linux-64 builds, which is what
a Kaggle worker is, so the blocker disappears rather than being worked around.

What it measures: the GT field of MycoSNP-NF's own output VCF. Table 1 claims
no compared tool retains heterozygosity; the pipeline's defaults say so
(`sample_ploidy = 1`, and `--min_percent_alt_in_AD 0.8` in
`gatkgenotypes_filter`), and this counts the genotypes actually emitted. A
count of zero 0/1 calls confirms it. A non-zero count would REFUTE the
corrected Table 1 row and must be reported as such -- the point of running it
is that it can come out either way.

The pipeline is not modified. `-with-conda` is passed because its own conda
profile sets only `params.enable_conda` and never `conda.enabled`, which
Nextflow has required since 22.08; that is a runtime flag, not an edit.
"""
from __future__ import annotations

import json
import pathlib

USERNAME = "harshinisuresha"
# The two smallest complete pairs already used for the ChroQueTas comparison,
# so the three tools are compared on identical data rather than on whatever
# each happened to be given.
RUNS = ("SRR1544621", "SRR1544598")

SCRIPT = r'''
import os, subprocess, glob, json, pathlib, shutil

def sh(cmd, timeout=None, check=True):
    """Run under pipefail. A pipeline reports only its LAST command's status,
    so without this a dead downloader followed by a happy writer exits 0."""
    r = subprocess.run(["/bin/bash", "-o", "pipefail", "-c", cmd],
                       capture_output=True, text=True, timeout=timeout)
    print(f"$ {cmd[:160]}\n  rc={r.returncode}")
    if r.stdout.strip(): print("  out:", r.stdout[-1500:])
    if r.stderr.strip(): print("  err:", r.stderr[-1500:])
    if check and r.returncode != 0:
        raise RuntimeError(f"failed rc={r.returncode}: {cmd[:120]}")
    return r.stdout

# /tmp, not /kaggle/working: Kaggle saves the working directory as the
# kernel's output, and version 2 duly tried to save a whole Miniconda
# installation plus 1.6 GB of conda environments. Only the measurement
# JSON belongs in /kaggle/working.
WORK = pathlib.Path("/tmp/mycosnp"); WORK.mkdir(parents=True, exist_ok=True)
os.chdir(WORK)
RUNS = __RUNS__

print("=== 1. miniconda, java, nextflow ===", flush=True)
# Kaggle images ship pip and apt, NOT conda: `conda install` returns 127. The
# first version of this kernel assumed conda was present and died in 9
# seconds. Nextflow's conda profile needs a real conda on PATH, so install
# Miniconda before anything else.
# Miniforge, not Miniconda: Miniconda-latest now ships conda 26.10.0, which
# refuses the `defaults` channel behind Anaconda's terms-of-service gate, so
# version 3 of this kernel died in the channel configuration before it ever
# reached a package. Miniforge carries conda-forge only -- no defaults, no
# gate. Every solve below also passes --override-channels so a stray
# `defaults` in any inherited config cannot put the gate back.
MC = WORK / "miniconda"
if not (MC / "bin" / "conda").exists():
    sh("curl -fsSL -o /tmp/mc.sh https://github.com/conda-forge/miniforge/"
       "releases/latest/download/Miniforge3-Linux-x86_64.sh", timeout=1800)
    sh(f"bash /tmp/mc.sh -b -p {MC} 2>&1 | tail -5", timeout=2400)
os.environ["PATH"] = f"{MC}/bin:" + os.environ["PATH"]
sh("conda --version")
sh("conda install -y -q --override-channels -c conda-forge openjdk=17 "
   "2>&1 | tail -40", timeout=3600)
sh("java -version 2>&1 | head -2")
sh("curl -fsSL https://get.nextflow.io -o nextflow && chmod +x nextflow", timeout=900)
# 24.10.5: 26.x cannot parse this pipeline's Groovy config functions, and
# 23.10.1 emits `conda create --mkdir`, which conda >=25 rejects.
os.environ["NXF_VER"] = "24.10.5"
os.environ["NXF_CONDA_CACHEDIR"] = str(WORK / "conda_cache")

# The --mkdir shim. Nextflow <=24.10.5 emits `conda create --mkdir ...`;
# conda >=25 removed that flag, so every environment creation fails with
# "unrecognized arguments: --mkdir" and the pipeline produces no VCF. That is
# exactly how version 6 of this kernel died: it ran, then emitted nothing.
# --prefix already creates the directory, so dropping the flag is inert.
# REAL is an absolute path on purpose: resolving `conda` through PATH would
# find this wrapper and exec itself forever (that bug cost 35 minutes locally).
SHIM = WORK / "shim"; SHIM.mkdir(exist_ok=True)
_shim = "\n".join([
    "#!/bin/bash",
    f"REAL={MC}/bin/conda",
    'if [ ! -x "$REAL" ]; then echo "shim: $REAL missing" >&2; exit 127; fi',
    'args=()',
    'for a in "$@"; do if [ "$a" != "--mkdir" ]; then args+=("$a"); fi; done',
    'exec "$REAL" "${args[@]}"',
    "",
])
(SHIM / "conda").write_text(_shim)
(SHIM / "conda").chmod(0o755)
os.environ["PATH"] = f"{SHIM}:" + os.environ["PATH"]
sh("which conda && conda --version")
sh("conda create --mkdir --yes --quiet --prefix /tmp/shimtest python=3.12 2>&1 | tail -3",
   timeout=900, check=False)
sh("./nextflow -version 2>&1 | grep -i version | head -2", timeout=900)

print("=== 2. conda channels ===", flush=True)
sh("conda config --remove channels defaults", check=False)
for ch in ("bioconda", "conda-forge"):
    sh(f"conda config --add channels {ch}", check=False)
sh("conda config --set channel_priority strict", check=False)
sh("conda config --show channels")

print("=== 3. reference ===", flush=True)
cands = sorted(glob.glob("/kaggle/input/**/*.fa", recursive=True)
               + glob.glob("/kaggle/input/**/*.fasta", recursive=True)
               + glob.glob("/kaggle/input/**/*.fna", recursive=True))
print("  candidates:", cands[:8])
ref = None
for c in cands:
    if os.path.getsize(c) > 5_000_000:   # a genome, not a plasmid or an index
        ref = c; break
if ref is None:
    raise SystemExit("no reference FASTA found in /kaggle/input")
shutil.copy(ref, WORK / "calb.fa")
print("  using:", ref, os.path.getsize(ref), "bytes")

print("=== 4. reads from ENA ===", flush=True)
# ENA's directory layout is NOT derivable from the accession by arithmetic.
# An earlier version guessed `0` + last two digits for 11-character
# accessions and no subdirectory otherwise; SRR1544621 is 10 characters and
# lives under 001 while SRR1544598 lives under 008, so the guess 404'd and
# the kernel stopped before running anything. Ask ENA for the exact paths
# instead of computing them.
# Paths verified against the ENA filereport API on 2026-12-23. The API call
# below is tried first so the kernel stays correct for other accessions, but
# EBI refuses connections from Kaggle workers intermittently (curl 35, 52, 7),
# so a verified fallback is baked in rather than letting the run die at the
# first network hiccup.
KNOWN_ENA_PATHS = {
    "SRR1544621": ("vol1/fastq/SRR154/001/SRR1544621/SRR1544621_1.fastq.gz",
                   "vol1/fastq/SRR154/001/SRR1544621/SRR1544621_2.fastq.gz"),
    "SRR1544598": ("vol1/fastq/SRR154/008/SRR1544598/SRR1544598_1.fastq.gz",
                   "vol1/fastq/SRR154/008/SRR1544598/SRR1544598_2.fastq.gz"),
}

def ena_fastq_urls(run: str) -> list[str]:
    api = ("https://www.ebi.ac.uk/ena/portal/api/filereport"
           f"?accession={run}&result=read_run&fields=fastq_ftp")
    r = subprocess.run(["curl", "-fsSL", "--retry", "6", "--retry-delay", "10",
                        "--retry-all-errors", "--max-time", "180", api],
                       capture_output=True, text=True)
    paths: list[str] = []
    if r.returncode == 0:
        rows = [ln for ln in r.stdout.strip().splitlines()[1:] if ln.strip()]
        if rows:
            paths = [p for p in rows[0].split("\t")[-1].split(";") if p.strip()]
    if len(paths) != 2:
        if run not in KNOWN_ENA_PATHS:
            raise SystemExit(
                f"ENA filereport failed for {run} (rc={r.returncode}) and no "
                f"verified fallback path is recorded for it")
        print(f"  {run}: ENA API unreachable (rc={r.returncode}); "
              f"using verified fallback paths", flush=True)
        paths = [f"ftp.sra.ebi.ac.uk/{p}" for p in KNOWN_ENA_PATHS[run]]
    # Two schemes, FTP first. The atlas kernels fetched ENA from Kaggle over
    # plain FTP and succeeded; switching to HTTPS here produced rc=52 (empty
    # reply) and rc=7 (failed to connect) from Kaggle workers, so HTTPS to
    # EBI appears unreliable from that network. Each path is tried as FTP,
    # then HTTPS.
    return [(f"ftp://{p}", f"https://{p}") for p in paths]

reads = WORK / "reads"; reads.mkdir(exist_ok=True)
for run in RUNS:
    urls = ena_fastq_urls(run)
    for mate, schemes in zip((1, 2), urls, strict=True):
        dest = reads / f"{run}_{mate}.fastq.gz"
        if dest.exists() and dest.stat().st_size > 1_000_000:
            print(f"  {dest.name}: already present"); continue
        codes = []
        for u in schemes:
            r = subprocess.run(["curl", "-fsSL", "--retry", "8", "--retry-delay", "15",
                                "--retry-all-errors", "--max-time", "3600",
                                "-o", str(dest), u],
                               capture_output=True, text=True)
            codes.append(f"{u.split(':')[0]}=rc{r.returncode}")
            if r.returncode == 0 and dest.exists() and dest.stat().st_size > 1_000_000:
                break
        else:
            raise SystemExit(f"could not fetch {run} mate {mate}: {'; '.join(codes)}")
        print(f"  {dest.name}: {dest.stat().st_size/1e6:.0f} MB ({codes[-1]})", flush=True)

with open(WORK / "samplesheet.csv", "w") as fh:
    fh.write("sample,fastq_1,fastq_2\n")
    for run in RUNS:
        fh.write(f"{run},{reads}/{run}_1.fastq.gz,{reads}/{run}_2.fastq.gz\n")
print(open(WORK / "samplesheet.csv").read())

print("=== 5. run MycoSNP-NF (unmodified) ===", flush=True)
# -with-conda because the pipeline's conda profile sets only
# params.enable_conda and never conda.enabled, so every module's conda
# directive would otherwise be silently ignored.
cmd = (f"./nextflow run CDCgov/mycosnp-nf -profile conda -with-conda true "
       f"--input {WORK}/samplesheet.csv --fasta {WORK}/calb.fa "
       f"--outdir {WORK}/out --max_cpus 4 --max_memory '12.GB' "
       f"-w {WORK}/work 2>&1 | tail -60")
try:
    sh(cmd, timeout=34000, check=False)
except Exception as exc:
    print("  pipeline raised:", exc)

print("=== 6. MEASURE: genotypes in MycoSNP-NF's own VCF ===", flush=True)
vcfs = sorted(glob.glob(f"{WORK}/out/**/*.vcf.gz", recursive=True)
              + glob.glob(f"{WORK}/out/**/*.vcf", recursive=True))
print("  VCFs found:", vcfs)
result = {"runs": list(RUNS), "vcfs": vcfs, "genotype_counts": {}, "verdict": None}
if vcfs:
    sh("conda install -y -q -c bioconda bcftools 2>&1 | tail -2", check=False, timeout=2400)
    for v in vcfs:
        out = sh(f"bcftools query -f '[%GT\\n]' {v} 2>/dev/null | sort | uniq -c | sort -rn | head -20",
                 check=False, timeout=3600)
        counts = {}
        for line in out.strip().splitlines():
            parts = line.split()
            if len(parts) == 2 and parts[0].isdigit():
                counts[parts[1]] = int(parts[0])
        result["genotype_counts"][v] = counts
        print(f"  {v}: {counts}")
    het = sum(n for c in result["genotype_counts"].values()
              for gt, n in c.items()
              if gt in ("0/1", "1/0", "0|1", "1|0", "1/2", "1|2"))
    total = sum(n for c in result["genotype_counts"].values() for n in c.values())
    result["heterozygous_calls"] = het
    result["total_calls"] = total
    result["verdict"] = ("no heterozygous genotypes emitted -- Table 1 row confirmed"
                         if het == 0 else
                         f"{het} heterozygous genotypes emitted -- Table 1 row REFUTED")
    print("\n  VERDICT:", result["verdict"])
else:
    result["verdict"] = "pipeline produced no VCF; nothing measured"
    print("\n  VERDICT:", result["verdict"])

pathlib.Path("/kaggle/working/mycosnp_genotype_measurement.json").write_text(
    json.dumps(result, indent=2) + "\n")
print("\nwrote /kaggle/working/mycosnp_genotype_measurement.json")
'''


def main() -> int:
    directory = pathlib.Path(__file__).resolve().parent / "mycosnp_benchmark"
    directory.mkdir(parents=True, exist_ok=True)
    source = SCRIPT.replace("__RUNS__", repr(list(RUNS)))
    notebook = {
        "cells": [{
            "cell_type": "code",
            "metadata": {},
            "execution_count": None,
            "outputs": [],
            "source": source.splitlines(keepends=True),
        }],
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python",
                           "name": "python3"},
            "language_info": {"name": "python", "version": "3.10.0"},
        },
        "nbformat": 4,
        "nbformat_minor": 4,
    }
    (directory / "mycosnp_benchmark.ipynb").write_text(
        json.dumps(notebook, indent=1) + "\n")
    (directory / "kernel-metadata.json").write_text(
        json.dumps({
            "id": f"{USERNAME}/mycoamr-mycosnp-genotype-benchmark",
            "title": "mycoamr MycoSNP genotype benchmark",
            "code_file": "mycosnp_benchmark.ipynb",
            "language": "python",
            "kernel_type": "notebook",
            "is_private": True,
            "enable_gpu": False,
            "enable_internet": True,
            "dataset_sources": [f"{USERNAME}/calb-sc5314-reference"],
            "competition_sources": [],
            "kernel_sources": [],
        }, indent=2) + "\n")
    print(f"   wrote {directory}/mycosnp_benchmark.ipynb ({len(RUNS)} runs)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

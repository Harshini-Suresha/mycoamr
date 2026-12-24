"""Build the Kaggle kernel that runs snippy 4.6.0 and measures its genotypes.

Why snippy and not TheiaEuk itself: TheiaEuk is WDL and every task is a
container image, so running the workflow needs Cromwell plus a container
runtime, which a Kaggle notebook does not have. But TheiaEuk's heterozygosity
behaviour is not decided by its orchestration -- it is decided entirely by the
variant caller it invokes. `task_snippy_variants.wdl` pins
`staphb/snippy:4.6.0` and passes `--mapqual --basequal --mincov --minfrac
--minqual --maxsoft`, with no ploidy option, because snippy has none. So
running snippy 4.6.0 with those same parameters measures the component that
determines the Table 1 row.

**This is not a run of TheiaEuk, and the artifact must not claim it is.** It
is a run of the caller TheiaEuk delegates to, at the version TheiaEuk pins,
with the arguments TheiaEuk passes. What it can establish is whether that
caller emits heterozygous genotypes. What it cannot establish is anything
about TheiaEuk's own filtering, reporting or downstream steps.

The verdict is written to come out either way: zero heterozygous calls
confirms the row, any non-zero count refutes it and says so in those words.
"""
from __future__ import annotations

import json
import pathlib

USERNAME = "harshinisuresha"
RUNS = ("SRR1544621", "SRR1544598")

SCRIPT = r'''
import os, subprocess, glob, json, pathlib, shutil

def sh(cmd, timeout=None, check=True):
    r = subprocess.run(["/bin/bash", "-o", "pipefail", "-c", cmd],
                       capture_output=True, text=True, timeout=timeout)
    print(f"$ {cmd[:150]}\n  rc={r.returncode}")
    if r.stdout.strip(): print("  out:", r.stdout[-1200:])
    if r.stderr.strip(): print("  err:", r.stderr[-1200:])
    if check and r.returncode != 0:
        raise RuntimeError(f"failed rc={r.returncode}: {cmd[:120]}")
    return r.stdout

# /tmp, not /kaggle/working: Kaggle saves the working directory as the
# kernel's output, so a Miniconda tree placed there becomes the output.
# Only the measurement JSON belongs in /kaggle/working.
WORK = pathlib.Path("/tmp/snippy"); WORK.mkdir(parents=True, exist_ok=True)
os.chdir(WORK)
RUNS = __RUNS__

print("=== 1. miniconda (Kaggle images have no conda) ===", flush=True)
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
sh("conda config --remove channels defaults", check=False)
for ch in ("bioconda", "conda-forge"):
    sh(f"conda config --add channels {ch}", check=False)
sh("conda config --set channel_priority flexible", check=False)

print("=== 2. snippy 4.6.0, the version TheiaEuk pins ===", flush=True)
sh("conda create -y -q -n snippy --override-channels -c bioconda -c conda-forge "
   "snippy=4.6.0 2>&1 | tail -40", timeout=5400)
# `conda run -n snippy`, not the binary's absolute path: snippy is a Perl
# script, and invoking it directly left PERL5LIB unset, so Perl searched the
# system 5.38 tree and died with "Can't locate Bio/SeqIO.pm" even though
# BioPerl was installed in the environment. Activation sets the env's
# PERL5LIB; nothing about snippy's own behaviour changes.
SB = f"{MC}/bin/conda run --no-capture-output -n snippy"
sh(f"{SB} snippy --version 2>&1 | head -2")

print("=== 3. reference ===", flush=True)
cands = sorted(glob.glob("/kaggle/input/**/*.fa", recursive=True)
               + glob.glob("/kaggle/input/**/*.fasta", recursive=True)
               + glob.glob("/kaggle/input/**/*.fna", recursive=True))
ref = next((c for c in cands if os.path.getsize(c) > 5_000_000), None)
if ref is None:
    raise SystemExit(f"no reference FASTA in /kaggle/input; saw {cands[:8]}")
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

print("=== 5. snippy with TheiaEuk's exact defaults ===", flush=True)
# From tasks/gene_typing/variant_detection/task_snippy_variants.wdl:
# map_qual 60, base_quality 13, min_coverage 10, min_frac 0, min_quality 100,
# maxsoft 10 -- each commented there as mirroring the v4.6.0 default.
# No ploidy argument, because snippy has none.
for run in RUNS:
    sh(f"{SB} snippy --reference {WORK}/calb.fa --outdir {WORK}/{run} "
       f"--R1 {reads}/{run}_1.fastq.gz --R2 {reads}/{run}_2.fastq.gz "
       f"--cpus 4 --ram 12 --prefix {run} "
       f"--mapqual 60 --basequal 13 --mincov 10 --minfrac 0 --minqual 100 "
       f"--maxsoft 10 2>&1 | tail -25", timeout=25000, check=False)

print("=== 6. MEASURE: genotypes snippy actually emitted ===", flush=True)
result = {"caller": "snippy 4.6.0", "parameters_from": "TheiaEuk task_snippy_variants.wdl",
          "runs": list(RUNS), "genotype_counts": {}, "verdict": None,
          "scope": ("snippy is the caller TheiaEuk delegates to; this is NOT a run of "
                    "TheiaEuk and says nothing about its own filtering or reporting")}
vcfs = sorted(glob.glob(f"{WORK}/*/*.vcf"))
print("  VCFs:", vcfs)
if vcfs:
    for v in vcfs:
        out = sh(f"grep -v '^##' {v} | awk 'NR>1 {{print $10}}' | cut -d: -f1 "
                 f"| sort | uniq -c | sort -rn | head -20", check=False, timeout=1800)
        counts = {}
        for line in out.strip().splitlines():
            parts = line.split()
            if len(parts) == 2 and parts[0].isdigit():
                counts[parts[1]] = int(parts[0])
        result["genotype_counts"][v] = counts
        print(f"  {v}: {counts}")
    # Snippy writes several VCFs per sample and they are not interchangeable:
    # snps.raw.vcf is freebayes' unfiltered output, snps.filt.vcf and
    # snps.subs.vcf are intermediate views, and snps.vcf is what snippy
    # actually reports. The claim under test is about what a user of snippy
    # (or TheiaEuk, which wraps it) receives, so only snps.vcf can answer it.
    # Pooling them, as this did before, both double-counts the homozygous
    # calls that appear in three files and imports the raw heterozygous calls
    # that snippy deliberately discards -- which inverted the verdict: the
    # pooled figure said 135,987 of 251,712 "REFUTED", while the reported
    # output contains zero heterozygous genotypes in 27,355 calls. The raw
    # stage is kept and reported separately, because the contrast is the
    # finding: the heterozygosity is detected and then filtered away, not
    # missed.
    HET_GT = ("0/1", "1/0", "0|1", "1|0", "1/2", "1|2")

    def _tally(predicate):
        het = tot = 0
        for path, counts in result["genotype_counts"].items():
            if not predicate(path):
                continue
            for gt, n in counts.items():
                tot += n
                if gt in HET_GT:
                    het += n
        return het, tot

    def _is_reported(path):
        name = os.path.basename(path)
        return name.endswith(".vcf") and not any(
            s in name for s in (".raw.", ".filt.", ".subs.", ".consensus."))

    het, total = _tally(_is_reported)
    raw_het, raw_total = _tally(lambda p: p.endswith(".raw.vcf"))
    result["heterozygous_calls"] = het
    result["total_calls"] = total
    result["reported_vcfs"] = sorted(
        p for p in result["genotype_counts"] if _is_reported(p))
    result["caller_level"] = {"heterozygous_calls": raw_het,
                              "total_calls": raw_total}
    if total == 0:
        result["verdict"] = ("no reported VCF found; nothing measured "
                             "(raw-stage files are not a substitute)")
    elif het == 0:
        result["verdict"] = (
            f"0 of {total} reported calls are heterozygous -- TheiaEuk row "
            f"CONFIRMED. The caller emitted {raw_het} of {raw_total} "
            f"heterozygous at the raw stage, so snippy detects heterozygosity "
            f"and filters it out rather than missing it")
    else:
        result["verdict"] = (f"{het} of {total} reported calls are "
                             f"heterozygous -- TheiaEuk row REFUTED")
else:
    result["verdict"] = "snippy produced no VCF; nothing measured"
print("\n  VERDICT:", result["verdict"])

pathlib.Path("/kaggle/working/snippy_genotype_measurement.json").write_text(
    json.dumps(result, indent=2) + "\n")
print("wrote /kaggle/working/snippy_genotype_measurement.json")
'''


def main() -> int:
    directory = pathlib.Path(__file__).resolve().parent / "snippy_benchmark"
    directory.mkdir(parents=True, exist_ok=True)
    source = SCRIPT.replace("__RUNS__", repr(list(RUNS)))
    (directory / "snippy_benchmark.ipynb").write_text(json.dumps({
        "cells": [{"cell_type": "code", "metadata": {}, "execution_count": None,
                   "outputs": [], "source": source.splitlines(keepends=True)}],
        "metadata": {"kernelspec": {"display_name": "Python 3", "language": "python",
                                    "name": "python3"},
                     "language_info": {"name": "python", "version": "3.10.0"}},
        "nbformat": 4, "nbformat_minor": 4,
    }, indent=1) + "\n")
    (directory / "kernel-metadata.json").write_text(json.dumps({
        "id": f"{USERNAME}/mycoamr-snippy-genotype-benchmark",
        "title": "mycoamr snippy genotype benchmark",
        "code_file": "snippy_benchmark.ipynb",
        "language": "python", "kernel_type": "notebook", "is_private": True,
        "enable_gpu": False, "enable_internet": True,
        "dataset_sources": [f"{USERNAME}/calb-sc5314-reference"],
        "competition_sources": [], "kernel_sources": [],
    }, indent=2) + "\n")
    print(f"   wrote {directory}/snippy_benchmark.ipynb ({len(RUNS)} runs)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

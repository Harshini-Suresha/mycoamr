"""Build the kernel that benchmarks ONT-only het calling against Illumina truth.

The phase measurement currently needs BOTH platforms on the same isolate:
Illumina defines which sites are heterozygous, ONT resolves phase at them. That
requirement is what limits the study. Of 96 C. albicans BioSamples in ENA with
ONT WGS, only 9 carry an Illumina mate; 87 do not, and 40 of those sit at 30x or
better -- deep enough to call het sites from the ONT reads alone, if ONT calls
can be trusted for that purpose.

This kernel measures whether they can. On an isolate that has both platforms, it
calls het SNVs twice -- from Illumina with bcftools (the reference standard the
existing measurements already use) and from ONT with Clair3 -- and scores the
ONT call set against the Illumina one. The result decides whether the remaining
40 isolates are usable, and it is worth reporting either way: a poor score is a
concrete limit on ONT-only zygosity work, which nobody has published for this
species.

The honest risk is that Clair3's models are trained on human data. A diploid
14 Mb fungal genome with C. albicans's unusual het density (3.2-9.9 SNV/kb,
far above human) is out of that training distribution, and the caller may be
miscalibrated here in ways it is not for human samples. That is the hypothesis
under test, not an objection to running it.

    python kaggle/make_ont_het_calling_benchmark_kernel.py

GPU is requested because the CPU batch slots are occupied, not because a 14 Mb
genome demands one; Clair3 runs on CPU too. The kernel reports which device it
actually used rather than assuming.
"""

from __future__ import annotations

import json
import pathlib

USERNAME = "harshinisuresha"
SLUG = "mycoamr-ont-het-calling-benchmark"
TITLE = "mycoamr ONT het calling benchmark"

# Dual-platform isolates, deepest first. A benchmark resting on ONE isolate
# cannot distinguish a property of the caller from a property of that genome,
# which is the objection this project raises against its own single-isolate
# results elsewhere; so the same test runs on several. Depth is deliberately
# generous -- if ONT het calling fails at 105x it will not succeed at the 30x
# the result is meant to unlock.
SAMPLES = {
    "i": ("SAMN53807988", "SRR36382388", "SRR36379603"),  # ill 270x, ont 105x
    "j": ("SAMN53807987", "SRR36382389", "SRR36379475"),  # ill 208x, ont  79x
    "k": ("SAMN53807991", "SRR36382393", "SRR36379805"),  # ill 242x, ont  66x
    "l": ("SAMN17317142", "SRR13441295", "SRR13441294"),  # clinical, ont 343x
    # Added 2026-12-24, after i/j/k returned 0.8634, 0.9304 and 0.9296 against
    # the 0.90 bar. Two of three clearing it is not the criterion the plan
    # registered, and three points cannot say whether SAMN53807988's 0.8634 is
    # the outlier or the rule, so the same unchanged test runs on the remaining
    # dual-platform isolates. These four are the isolates the phase replication
    # already uses (its keys e, f, g, h), so each has matched Illumina and ONT
    # and a measured ONT depth well above the 30x the unlock concerns.
    "m": ("SAMN53807995", "SRR39217994", "SRR36381676"),  # phase e, ont ~62x
    "n": ("SAMN53807993", "SRR36382591", "SRR36379894"),  # phase f, ont ~61x
    "o": ("SAMN53807994", "SRR39217981", "SRR36380736"),  # phase g
    "p": ("SAMN53807997", "SRR36395028", "SRR36380814"),  # phase h
}

# Pre-committed before the data exist, so the verdict is not chosen afterwards.
UNLOCK_F1 = 0.90
PARTIAL_F1 = 0.75

SCRIPT = r'''
import os, subprocess, glob, json, pathlib, shutil

def sh(cmd, timeout=None, check=True):
    """Run under pipefail: a pipeline otherwise reports only its LAST stage,
    so a dead tool upstream of `tail` would look like success."""
    print(f"$ {cmd}", flush=True)
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd],
                       capture_output=True, text=True, timeout=timeout)
    print(f"  rc={r.returncode}", flush=True)
    if r.stdout.strip(): print("  out:", r.stdout.strip()[-3500:], flush=True)
    if r.stderr.strip(): print("  err:", r.stderr.strip()[-1800:], flush=True)
    if check and r.returncode != 0:
        raise SystemExit(f"failed rc={r.returncode}: {cmd}")
    return r.stdout

WORK = pathlib.Path("/tmp/onthet"); WORK.mkdir(parents=True, exist_ok=True)
SAMPLE, ILLUMINA, ONT = "__SAMPLE__", "__ILLUMINA__", "__ONT__"
UNLOCK_F1, PARTIAL_F1 = __UNLOCK__, __PARTIAL__

print("=== 0. device ===", flush=True)
gpu = sh("nvidia-smi --query-gpu=name,memory.total --format=csv,noheader "
         "2>/dev/null || echo 'no GPU visible'", check=False).strip()
print(f"  device: {gpu}", flush=True)

print("=== 1. toolchain ===", flush=True)
# Miniforge, not Miniconda: conda 26.x refuses the `defaults` channel behind
# Anaconda's ToS gate. Miniforge carries conda-forge only; every solve also
# passes --override-channels so a stray default cannot reintroduce the gate.
MC = WORK / "miniconda"
if not MC.exists():
    sh("curl -fsSL -o /tmp/mf.sh https://github.com/conda-forge/miniforge/"
       "releases/latest/download/Miniforge3-Linux-x86_64.sh", timeout=1800)
    sh(f"bash /tmp/mf.sh -b -p {MC} 2>&1 | tail -4", timeout=2400)
os.environ["PATH"] = f"{MC}/bin:" + os.environ["PATH"]
sh("conda config --remove channels defaults", check=False)
sh("conda create -y -q -n c3 --override-channels -c bioconda -c conda-forge "
   "clair3 minimap2 samtools bcftools 2>&1 | tail -25", timeout=5400)
CR = f"{MC}/bin/conda run --no-capture-output -n c3"

# FAIL FAST. Everything below this point is cheap; the 6 GB of downloads and two
# alignments are not. If Clair3 or its model is missing, find out in minutes.
print("=== 2. Clair3 and model present? (before any download) ===", flush=True)
sh(f"{CR} run_clair3.sh --version 2>&1 | head -3", check=False)
model_root = sh(f"ls -d {MC}/envs/c3/bin/models 2>/dev/null || true").strip()
models = sorted(os.listdir(model_root)) if model_root else []
print(f"  model dir: {model_root or 'ABSENT'}", flush=True)
print(f"  models: {models}", flush=True)
# Pick the model that matches the CHEMISTRY, not the first match alphabetically.
# Runs i/j/k selected sorted(...)[0], and because "ont" sorts before "r1041..."
# they all ran Clair3's generic R9-era model on R10.4.1 data. The reads here are
# R10.4.1 at median Q23.8 with a 15.5 kb mean length, measured directly from the
# FASTQ, which is sup-accuracy basecalling -- a regime the generic model was not
# trained for. That mismatch has the signature those runs showed: precision held
# up (0.913-0.937, the caller is right when it calls) while recall fell away
# (0.819 on one isolate), which is what a model trained on a noisier error
# profile does -- it misses real sites rather than inventing false ones.
# r1041_e82_400bps_sup_v430_bacteria_finetuned is deliberately excluded: it is
# tuned on haploid bacterial genomes, and a model fine-tuned where
# heterozygosity does not exist is the worst possible choice for a benchmark
# whose entire subject is heterozygous calls.
PREFERRED = [
    "r1041_e82_400bps_sup_v500",
    "r1041_e82_400bps_sup_v520",
    "r1041_e82_400bps_sup_v410",
    "r1041_e82_400bps_hac_v500",
]
ont_models = [m for m in models if "ont" in m.lower() or m.startswith("r10")
              or m.startswith("r94")]
if not ont_models:
    raise SystemExit(
        f"no ONT model bundled with Clair3 (saw {models}). The benchmark "
        f"cannot run without one; fetch a model explicitly before retrying.")
chosen = next((m for m in PREFERRED if m in models), None)
if chosen is None:
    chosen = ont_models[0]
    print(f"  WARNING: no chemistry-matched model present; falling back to "
          f"{chosen}. This measures the model as much as the data.", flush=True)
MODEL = f"{model_root}/{chosen}"
print(f"  chemistry-matched model selected: {chosen}", flush=True)
print(f"  using model: {MODEL}", flush=True)

print("=== 3. reference ===", flush=True)
cands = glob.glob("/kaggle/input/**/calb.fa", recursive=True)
if not cands:
    raise SystemExit("calb-sc5314-reference dataset not attached")
REF = WORK / "calb.fa"
if not REF.exists(): shutil.copy(cands[0], REF)
sh(f"{CR} samtools faidx {REF}")

print("=== 4. reads from ENA ===", flush=True)
# ENA's layout is not derivable by arithmetic (SRR1544621 sits under 001,
# SRR1544598 under 008), so always ask filereport. EBI also refuses Kaggle
# workers intermittently -- this project has seen rc 7, 22, 35, 52 and 78, and
# a rapid burst of requests draws 403s -- hence the retries and both schemes.
#
# Paths resolved on a local machine and baked in below. Benchmark L died at
# "ENA filereport failed for SRR13441295 (rc=35)" -- an SSL handshake refused
# to EBI -- AFTER eight retries with --retry-all-errors, so retrying harder is
# not the remedy. The download loop already falls back between ftp and https;
# this one call had no fallback of any kind, which made a single refused
# handshake fatal before a byte was fetched. A baked-in path removes the call
# from the critical path entirely. filereport is kept as the fallback, so a run
# with no entry here still works and a stale entry is not silently wrong: every
# baked path was verified to serve bytes (HTTP 206) before being written here.
PRERESOLVED = {
    "SRR13441295": ["ftp.sra.ebi.ac.uk/vol1/fastq/SRR134/095/SRR13441295/SRR13441295_1.fastq.gz",
                    "ftp.sra.ebi.ac.uk/vol1/fastq/SRR134/095/SRR13441295/SRR13441295_2.fastq.gz"],
    "SRR13441294": ["ftp.sra.ebi.ac.uk/vol1/fastq/SRR134/094/SRR13441294/SRR13441294_1.fastq.gz"],
}

def ena_fastq_urls(run):
    if run in PRERESOLVED:
        print(f"    {run}: using pre-resolved paths (no filereport call)", flush=True)
        return [(f"ftp://{p}", f"https://{p}") for p in PRERESOLVED[run]]
    api = ("https://www.ebi.ac.uk/ena/portal/api/filereport"
           f"?accession={run}&result=read_run&fields=fastq_ftp")
    r = subprocess.run(["curl", "-fsSL", "--retry", "8", "--retry-delay", "20",
                        "--retry-all-errors", "--max-time", "240", api],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"ENA filereport failed for {run} (rc={r.returncode})")
    rows = [ln for ln in r.stdout.strip().splitlines()[1:] if ln.strip()]
    if not rows: raise SystemExit(f"ENA returned no runs for {run}")
    paths = [p for p in rows[0].split("\t")[-1].split(";") if p.strip()]
    if not paths: raise SystemExit(f"{run}: ENA listed no fastq paths")
    return [(f"ftp://{p}", f"https://{p}") for p in paths]

reads = WORK / "reads"; reads.mkdir(exist_ok=True)
got = {}
for run in (ILLUMINA, ONT):
    got[run] = []
    for idx, schemes in enumerate(ena_fastq_urls(run), start=1):
        dest = reads / f"{run}_{idx}.fastq.gz"
        if dest.exists() and dest.stat().st_size > 1_000_000:
            got[run].append(dest); continue
        codes = []
        for u in schemes:
            r = subprocess.run(["curl", "-fsSL", "--retry", "8",
                                "--retry-delay", "20", "--retry-all-errors",
                                "--max-time", "5400", "-o", str(dest), u],
                               capture_output=True, text=True)
            codes.append(f"{u.split(':')[0]}=rc{r.returncode}")
            if r.returncode == 0 and dest.exists() and dest.stat().st_size > 1_000_000:
                break
        else:
            raise SystemExit(f"could not fetch {run} file {idx}: {'; '.join(codes)}")
        print(f"  {dest.name}: {dest.stat().st_size/1e9:.2f} GB ({codes[-1]})", flush=True)
        got[run].append(dest)

print("=== 5. Illumina het SNVs (the reference standard) ===", flush=True)
ill = " ".join(str(p) for p in got[ILLUMINA])
sh(f"{CR} minimap2 -ax sr -t 4 {REF} {ill} 2>/dev/null "
   f"| {CR} samtools sort -@ 2 -o {WORK}/ill.bam -", timeout=28000)
sh(f"{CR} samtools index {WORK}/ill.bam")
# FORMAT/DP must be requested explicitly: -a FORMAT/AD alone yields GT:PL:AD and
# a filter on FORMAT/DP then fails with "No such FORMAT field: DP".
sh(f"{CR} bcftools mpileup -f {REF} -q 20 -Q 20 -d 300 -a FORMAT/AD,FORMAT/DP "
   f"-Ou {WORK}/ill.bam | {CR} bcftools call -mv -Ou "
   f"| {CR} bcftools view -v snps -i 'GT=\"het\" && QUAL>=30 && FORMAT/DP>=10' "
   f"-Oz -o {WORK}/truth.vcf.gz", timeout=28000)
sh(f"{CR} bcftools index -t {WORK}/truth.vcf.gz")
n_truth = int(sh(f"{CR} bcftools view -H {WORK}/truth.vcf.gz | wc -l").strip())
print(f"  Illumina het SNVs: {n_truth}", flush=True)

print("=== 6. ONT alignment and Clair3 ===", flush=True)
ont = " ".join(str(p) for p in got[ONT])
sh(f"{CR} minimap2 -ax map-ont -t 4 {REF} {ont} 2>/dev/null "
   f"| {CR} samtools sort -@ 2 -o {WORK}/ont.bam -", timeout=30000)
sh(f"{CR} samtools index {WORK}/ont.bam")
outdir = WORK / "clair3"; outdir.mkdir(exist_ok=True)
sh(f"{CR} run_clair3.sh --bam_fn={WORK}/ont.bam --ref_fn={REF} "
   f"--threads=4 --platform=ont --model_path={MODEL} --output={outdir} "
   f"--include_all_ctgs 2>&1 | tail -30", timeout=32000, check=False)

cand = outdir / "merge_output.vcf.gz"
if not cand.exists():
    alt = sorted(outdir.glob("*.vcf.gz"))
    if not alt: raise SystemExit(f"Clair3 produced no VCF in {outdir}")
    cand = alt[0]
print(f"  Clair3 output: {cand.name}", flush=True)
sh(f"{CR} bcftools index -f -t {cand}", check=False)
sh(f"{CR} bcftools view -v snps -i 'GT=\"het\" && QUAL>=10' -Oz "
   f"-o {WORK}/ont_het.vcf.gz {cand}", timeout=3600)
sh(f"{CR} bcftools index -t {WORK}/ont_het.vcf.gz")
n_ont = int(sh(f"{CR} bcftools view -H {WORK}/ont_het.vcf.gz | wc -l").strip())
print(f"  ONT het SNVs: {n_ont}", flush=True)

print("=== 7. score ONT against Illumina ===", flush=True)
isec = WORK / "isec"
sh(f"{CR} bcftools isec -p {isec} -Oz {WORK}/truth.vcf.gz {WORK}/ont_het.vcf.gz",
   timeout=3600)
def count(path):
    p = isec / path
    return int(sh(f"{CR} bcftools view -H {p} | wc -l").strip()) if p.exists() else 0
fn, fp, tp = count("0000.vcf.gz"), count("0001.vcf.gz"), count("0002.vcf.gz")
prec = tp / (tp + fp) if tp + fp else 0.0
rec = tp / (tp + fn) if tp + fn else 0.0
f1 = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
print(f"  TP {tp}  FP {fp}  FN {fn}", flush=True)
print(f"  precision {prec:.4f}  recall {rec:.4f}  F1 {f1:.4f}", flush=True)

if f1 >= UNLOCK_F1:
    verdict = (f"UNLOCK: F1 {f1:.3f} >= {UNLOCK_F1}. ONT-only het calling is "
               f"good enough to extend the phase measurement to the 40 "
               f"ONT-only isolates at >=30x.")
elif f1 >= PARTIAL_F1:
    verdict = (f"PARTIAL: F1 {f1:.3f} in [{PARTIAL_F1}, {UNLOCK_F1}). Usable "
               f"only with the error rate carried explicitly into the phase "
               f"estimate; not a drop-in substitute for Illumina sites.")
else:
    verdict = (f"NO UNLOCK: F1 {f1:.3f} < {PARTIAL_F1}. ONT-only het calling "
               f"does not reproduce the Illumina call set on this species, so "
               f"the matched-platform requirement stands. This is a reportable "
               f"limit on ONT-only zygosity work in C. albicans.")
print(f"\n  VERDICT: {verdict}", flush=True)

result = {"sample": SAMPLE, "illumina_run": ILLUMINA, "ont_run": ONT,
          "device": gpu, "clair3_model": MODEL,
          "thresholds": {"unlock_f1": UNLOCK_F1, "partial_f1": PARTIAL_F1,
                         "pre_committed": True},
          "illumina_het_snvs": n_truth, "ont_het_snvs": n_ont,
          "tp": tp, "fp": fp, "fn": fn,
          "precision": round(prec, 4), "recall": round(rec, 4), "f1": round(f1, 4),
          "caveat": ("Clair3's models are trained on human data; C. albicans "
                     "het density is far above human, so a poor score may "
                     "reflect model domain rather than ONT data quality."),
          "verdict": verdict}
pathlib.Path(f"/kaggle/working/ont_het_benchmark_{SAMPLE}.json").write_text(
    json.dumps(result, indent=2) + "\n")
print(f"wrote /kaggle/working/ont_het_benchmark_{SAMPLE}.json", flush=True)
'''


def build(directory: pathlib.Path, key: str) -> None:
    sample, illumina, ont = SAMPLES[key]
    directory.mkdir(parents=True, exist_ok=True)
    source = (SCRIPT.strip("\n")
              .replace("__SAMPLE__", sample)
              .replace("__ILLUMINA__", illumina)
              .replace("__ONT__", ont)
              .replace("__UNLOCK__", repr(UNLOCK_F1))
              .replace("__PARTIAL__", repr(PARTIAL_F1)))
    assert "__SAMPLE__" not in source and "__UNLOCK__" not in source
    notebook = {
        "cells": [{"cell_type": "code", "execution_count": None, "metadata": {},
                   "outputs": [], "source": source.splitlines(keepends=True)}],
        "metadata": {"kernelspec": {"display_name": "Python 3",
                                    "language": "python", "name": "python3"},
                     "language_info": {"name": "python"}},
        "nbformat": 4, "nbformat_minor": 4,
    }
    (directory / "ont_het_benchmark.ipynb").write_text(
        json.dumps(notebook, indent=1) + "\n")
    (directory / "kernel-metadata.json").write_text(json.dumps({
        "id": f"{USERNAME}/{SLUG}-{key}", "title": f"{TITLE} {key.upper()}",
        "code_file": "ont_het_benchmark.ipynb", "language": "python",
        "kernel_type": "notebook", "is_private": True,
        "enable_gpu": True, "enable_internet": True,
        "dataset_sources": [f"{USERNAME}/calb-sc5314-reference"],
        "competition_sources": [], "kernel_sources": [],
    }, indent=2) + "\n")


if __name__ == "__main__":
    import sys
    for key in (sys.argv[1:] or sorted(SAMPLES)):
        if key not in SAMPLES:
            raise SystemExit(f"unknown sample {key!r}; have {sorted(SAMPLES)}")
        target = (pathlib.Path(__file__).resolve().parent
                  / f"ont_het_benchmark_{key}")
        build(target, key)
        print(f"wrote {target}  ({' '.join(SAMPLES[key])})")

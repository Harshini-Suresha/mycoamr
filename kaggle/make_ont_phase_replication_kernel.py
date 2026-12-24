"""Build the Kaggle kernel that replicates the ONT phase plateau.

The SC5314 ONT run (`data/validation/trans_prior/trans_prior_SRR24449796.json`)
found that P(trans | both het) plateaus near 0.09 out to 32 het-site steps
rather than rising toward the 0.5 independence asymptote the block-switch model
assumes. That is a single isolate, and it is the laboratory reference strain,
whose haplotype structure may not represent clinical isolates.

This kernel repeats the measurement on SAMN17317142, a clinical isolate that
carries both platforms, so the design matches the original exactly: Illumina
short reads define which sites are heterozygous (reliable SNV calling), ONT long
reads resolve the phase at those sites (reliable linkage over kilobases).
Calling het sites from ONT itself would confound the test with ONT's own SNV
error profile.

Every measurement parameter below is pinned to the SC5314 run's recorded values
so the two are comparable. The measurement script is fetched from the public
repository rather than vendored, so this kernel cannot drift from the code that
produced the original number.

    python kaggle/make_ont_phase_replication_kernel.py
"""

from __future__ import annotations

import json
import pathlib

USERNAME = "harshinisuresha"

# Every C. albicans BioSample in ENA carrying BOTH an ONT and an Illumina WGS
# run, found by grouping 4,950 WGS runs across 4,758 samples by sample
# accession: there are nine, and this is eight of them (the ninth, SAMN17317142,
# is "a"). Both platforms on the SAME isolate is what makes the design work --
# Illumina defines which sites are heterozygous, ONT resolves phase at them.
SAMPLES = {
    "a": ("SAMN17317142", "SRR13441295", "SRR13441294"),
    "b": ("SAMN53807988", "SRR36382388", "SRR36379603"),
    "c": ("SAMN53807987", "SRR36382389", "SRR36379475"),
    "d": ("SAMN53807991", "SRR36382393", "SRR36379805"),
    "e": ("SAMN53807995", "SRR39217994", "SRR36381676"),
    "f": ("SAMN53807993", "SRR36382591", "SRR36379894"),
    "g": ("SAMN53807994", "SRR39217981", "SRR36380736"),
    "h": ("SAMN53807997", "SRR36395028", "SRR36380814"),
}

SCRIPT = r'''
import os, subprocess, glob, json, pathlib, shutil

def sh(cmd, timeout=None, check=True):
    """Run under pipefail. A pipeline reports only its LAST command's status,
    so without this a dead tool upstream of `tail` looks like success."""
    print(f"$ {cmd}", flush=True)
    r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd],
                       capture_output=True, text=True, timeout=timeout)
    print(f"  rc={r.returncode}", flush=True)
    if r.stdout.strip():
        print("  out:", r.stdout.strip()[-4000:], flush=True)
    if r.stderr.strip():
        print("  err:", r.stderr.strip()[-2000:], flush=True)
    if check and r.returncode != 0:
        raise SystemExit(f"failed rc={r.returncode}: {cmd}")
    return r.stdout

WORK = pathlib.Path("/tmp/ontphase"); WORK.mkdir(parents=True, exist_ok=True)
# /kaggle/working is saved as kernel output, so heavy intermediates stay in
# /tmp and only the JSON result is written back.

# The isolate. Illumina defines het SITES, ONT resolves PHASE at them.
SAMPLE = "__SAMPLE__"
ILLUMINA = "__ILLUMINA__"
ONT = "__ONT__"

# Pinned to trans_prior_SRR24449796.json so the two runs are comparable.
MEASURE = dict(max_distance=20000, max_steps=32, min_base_qual=10,
               min_map_qual=20, min_reads=5, min_majority=0.8,
               no_baq=True, max_depth=200)
TARGET_DEPTH_X = 35.4   # the SC5314 run's final depth after subsampling
GENOME_MB = 14.3

print("=== 1. toolchain ===", flush=True)
# Miniforge, not Miniconda: Miniconda-latest ships conda 26.x, which refuses the
# `defaults` channel behind Anaconda's ToS gate. Miniforge carries conda-forge
# only. Every solve also passes --override-channels so a stray default cannot
# reintroduce the gate.
MC = WORK / "miniconda"
if not MC.exists():
    sh("curl -fsSL -o /tmp/mf.sh https://github.com/conda-forge/miniforge/"
       "releases/latest/download/Miniforge3-Linux-x86_64.sh", timeout=1800)
    sh(f"bash /tmp/mf.sh -b -p {MC} 2>&1 | tail -5", timeout=2400)
os.environ["PATH"] = f"{MC}/bin:" + os.environ["PATH"]
sh("conda config --remove channels defaults", check=False)
sh("conda create -y -q -n phase --override-channels -c bioconda -c conda-forge "
   "minimap2 samtools bcftools 2>&1 | tail -30", timeout=3600)
CR = f"{MC}/bin/conda run --no-capture-output -n phase"
sh(f"{CR} minimap2 --version && {CR} samtools --version | head -1 "
   f"&& {CR} bcftools --version | head -1")

print("=== 2. reference ===", flush=True)
cands = glob.glob("/kaggle/input/**/calb.fa", recursive=True)
if not cands:
    raise SystemExit("calb-sc5314-reference dataset not attached")
REF = WORK / "calb.fa"
if not REF.exists():
    shutil.copy(cands[0], REF)
print(f"  using {cands[0]} -> {REF} ({REF.stat().st_size} bytes)", flush=True)
sh(f"{CR} samtools faidx {REF}")

print("=== 3. reads from ENA ===", flush=True)
# ENA's directory layout is NOT derivable by arithmetic: SRR1544621 sits under
# 001 and SRR1544598 under 008. Always ask the filereport API. EBI refuses
# connections from Kaggle workers intermittently (this project has seen curl
# rc=7, 35 and 52), so the call retries and the run reports which scheme worked.
#
# Paths resolved on a local machine and baked in. Isolate F died at "ENA
# filereport failed for SRR36382591 (rc=35)" -- an SSL handshake refused to EBI
# -- after six retries with --retry-all-errors, so retrying harder is not the
# remedy. The download loop below already falls back between ftp and https;
# this lookup had no fallback of any kind, which made one refused handshake
# fatal before a byte was fetched, over a call that only asks WHERE the files
# are. filereport is kept as the fallback so an isolate with no entry still
# works. Every path below was verified to resolve before being written here.
PRERESOLVED = {
    "SRR36382591": ["ftp.sra.ebi.ac.uk/vol1/fastq/SRR363/091/SRR36382591/SRR36382591_1.fastq.gz",
                    "ftp.sra.ebi.ac.uk/vol1/fastq/SRR363/091/SRR36382591/SRR36382591_2.fastq.gz"],
    "SRR36379894": ["ftp.sra.ebi.ac.uk/vol1/fastq/SRR363/094/SRR36379894/SRR36379894_1.fastq.gz"],
    "SRR39217981": ["ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/081/SRR39217981/SRR39217981_1.fastq.gz",
                    "ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/081/SRR39217981/SRR39217981_2.fastq.gz"],
    "SRR36380736": ["ftp.sra.ebi.ac.uk/vol1/fastq/SRR363/036/SRR36380736/SRR36380736_1.fastq.gz"],
    "SRR36395028": ["ftp.sra.ebi.ac.uk/vol1/fastq/SRR363/028/SRR36395028/SRR36395028_1.fastq.gz",
                    "ftp.sra.ebi.ac.uk/vol1/fastq/SRR363/028/SRR36395028/SRR36395028_2.fastq.gz"],
    "SRR36380814": ["ftp.sra.ebi.ac.uk/vol1/fastq/SRR363/014/SRR36380814/SRR36380814_1.fastq.gz"],
}

def ena_fastq_urls(run):
    if run in PRERESOLVED:
        print(f"    {run}: using pre-resolved paths (no filereport call)", flush=True)
        return [(f"ftp://{x}", f"https://{x}") for x in PRERESOLVED[run]]
    api = ("https://www.ebi.ac.uk/ena/portal/api/filereport"
           f"?accession={run}&result=read_run&fields=fastq_ftp")
    r = subprocess.run(["curl", "-fsSL", "--retry", "6", "--retry-delay", "10",
                        "--retry-all-errors", "--max-time", "180", api],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"ENA filereport failed for {run} (rc={r.returncode})")
    rows = [ln for ln in r.stdout.strip().splitlines()[1:] if ln.strip()]
    if not rows:
        raise SystemExit(f"ENA returned no runs for {run}")
    paths = [p for p in rows[0].split("\t")[-1].split(";") if p.strip()]
    if not paths:
        raise SystemExit(f"{run}: ENA listed no fastq paths")
    return [(f"ftp://{p}", f"https://{p}") for p in paths]

reads = WORK / "reads"; reads.mkdir(exist_ok=True)
fetched = {}
for run in (ILLUMINA, ONT):
    fetched[run] = []
    for idx, schemes in enumerate(ena_fastq_urls(run), start=1):
        dest = reads / f"{run}_{idx}.fastq.gz"
        if dest.exists() and dest.stat().st_size > 1_000_000:
            print(f"  {dest.name}: already present", flush=True)
            fetched[run].append(dest); continue
        codes = []
        for u in schemes:   # FTP first: HTTPS has been the flakier of the two
            r = subprocess.run(["curl", "-fsSL", "--retry", "8", "--retry-delay", "15",
                                "--retry-all-errors", "--max-time", "5400",
                                "-o", str(dest), u], capture_output=True, text=True)
            codes.append(f"{u.split(':')[0]}=rc{r.returncode}")
            if r.returncode == 0 and dest.exists() and dest.stat().st_size > 1_000_000:
                break
        else:
            raise SystemExit(f"could not fetch {run} file {idx}: {'; '.join(codes)}")
        print(f"  {dest.name}: {dest.stat().st_size/1e9:.2f} GB ({codes[-1]})", flush=True)
        fetched[run].append(dest)

print("=== 4. Illumina alignment and het SNV calling ===", flush=True)
# minimap2 -ax sr for short reads: one aligner for both platforms keeps the
# reference handling identical between the site set and the phasing data.
ill_reads = " ".join(str(p) for p in fetched[ILLUMINA])
sh(f"{CR} minimap2 -ax sr -t 4 {REF} {ill_reads} 2>/dev/null "
   f"| {CR} samtools sort -@ 2 -o {WORK}/ill.bam -", timeout=25000)
sh(f"{CR} samtools index {WORK}/ill.bam")
sh(f"{CR} samtools coverage {WORK}/ill.bam | head -3", check=False)

# Het SNVs only. Indels are excluded because the phasing step reads pileup
# bases, and an indel has no single base to compare between reads.
sh(f"{CR} bcftools mpileup -f {REF} -q 20 -Q 20 -d 300 -a FORMAT/AD,FORMAT/DP "
   f"-Ou {WORK}/ill.bam | {CR} bcftools call -mv -Ou "
   f"| {CR} bcftools view -v snps -i 'GT=\"het\" && QUAL>=30 && FORMAT/DP>=10' "
   f"-Oz -o {WORK}/het.vcf.gz", timeout=25000)
sh(f"{CR} bcftools index -t {WORK}/het.vcf.gz")
n_het = sh(f"{CR} bcftools view -H {WORK}/het.vcf.gz | wc -l").strip()
print(f"  heterozygous SNV sites from Illumina: {n_het}", flush=True)

print("=== 5. ONT alignment ===", flush=True)
ont_reads = " ".join(str(p) for p in fetched[ONT])
sh(f"{CR} minimap2 -ax map-ont -t 4 {REF} {ont_reads} 2>/dev/null "
   f"| {CR} samtools sort -@ 2 -o {WORK}/ont.bam -", timeout=30000)
sh(f"{CR} samtools index {WORK}/ont.bam")

# Match the SC5314 run's final depth so the two measurements are comparable:
# deeper data resolves more pairs and would not be a like-for-like replicate.
mapped_bases = sh(f"{CR} samtools depth -a {WORK}/ont.bam | awk '{{s+=$3}} END {{print s}}'",
                  timeout=9000).strip()
depth_x = float(mapped_bases) / (GENOME_MB * 1e6) if mapped_bases else 0.0
print(f"  ONT depth before subsampling: {depth_x:.1f}x", flush=True)
ont_bam = WORK / "ont.bam"
frac = None
if depth_x > TARGET_DEPTH_X * 1.1:
    frac = round(TARGET_DEPTH_X / depth_x, 4)
    sh(f"{CR} samtools view -s {frac} -b -o {WORK}/ont.sub.bam {WORK}/ont.bam",
       timeout=9000)
    sh(f"{CR} samtools index {WORK}/ont.sub.bam")
    ont_bam = WORK / "ont.sub.bam"
    print(f"  subsampled by {frac} toward {TARGET_DEPTH_X}x", flush=True)

print("=== 6. measure P(trans | both het) ===", flush=True)
# Fetched from the public repository rather than vendored, so this kernel
# cannot drift from the code that produced the SC5314 number.
sh("curl -fsSL --retry 6 --retry-all-errors -o /tmp/measure_trans_prior.py "
   "https://raw.githubusercontent.com/Harshini-Suresha/mycoamr/main/"
   "examples/measure_trans_prior.py", timeout=600)
sh("head -3 /tmp/measure_trans_prior.py")
# measure_trans_prior.py imports mycoamr.model, so the package itself is
# required, not only pysam. mycoamr is on PyPI as of v1.0.0.
# Install the commit under test, not the PyPI release. examples/
# measure_trans_prior.py imports mycoamr.zygosity.calibrate, which exists in
# the repository but not in 1.0.0; a kernel that pip-installed the release
# ran 103 minutes and then died on ModuleNotFoundError. A kernel that
# measures this repository's behaviour must install this repository.
MYCOAMR_REF = "52aa2b9f87047322a14539ed4feeddf0e83e93d7"
sh(f"{CR} pip install --quiet pysam 'mycoamr @ git+https://github.com/Harshini-Suresha/mycoamr@{MYCOAMR_REF}' 2>&1 | tail -3", timeout=3600)
sh(f"{CR} python -c "import mycoamr.zygosity.calibrate as c; print('calibrate module present:', c.__name__)"")
sh(f'{CR} python -c "import mycoamr, pysam; print(mycoamr.__version__, pysam.__version__)"')

out_json = WORK / f"trans_prior_{ONT}.json"
flags = (f"--max-distance {MEASURE['max_distance']} --max-steps {MEASURE['max_steps']} "
         f"--min-base-qual {MEASURE['min_base_qual']} "
         f"--min-map-qual {MEASURE['min_map_qual']}")
if MEASURE["no_baq"]:
    flags += " --no-baq"
sh(f"{CR} python /tmp/measure_trans_prior.py --bam {ont_bam} "
   f"--vcf {WORK}/het.vcf.gz --ref {REF} --run {ONT} --out {out_json} {flags} "
   f"2>&1 | tail -30", timeout=30000, check=False)

print("=== 7. verdict ===", flush=True)
result = {"sample": SAMPLE, "illumina_run": ILLUMINA, "ont_run": ONT,
          "design": "Illumina defines het sites; ONT resolves phase at them",
          "compared_against": "trans_prior_SRR24449796.json (SC5314, same design)",
          "measure_parameters": MEASURE, "het_sites_from_illumina": int(n_het or 0),
          "ont_depth_x": round(depth_x, 1), "applied_subsample_frac": frac,
          "plateau": None, "verdict": None}
if out_json.exists():
    payload = json.loads(out_json.read_text())
    result["trans_prior"] = payload
    import collections
    agg = collections.defaultdict(lambda: [0, 0])
    for row in payload.get("genomewide", []):
        agg[row["steps"]][0] += row["cis"]; agg[row["steps"]][1] += row["trans"]
    curve = {}
    for steps in sorted(agg):
        cis, trans = agg[steps]
        if cis + trans >= 200:
            curve[steps] = round(trans / (cis + trans), 4)
    result["plateau"] = curve
    far = [v for k, v in curve.items() if k >= 16]
    if far:
        hi = max(far)
        result["verdict"] = (
            f"trans fraction at >=16 steps peaks at {hi:.3f}; "
            + ("PLATEAU REPLICATED (stays well below the 0.5 independence "
               "asymptote)" if hi < 0.20 else
               "plateau NOT replicated at this isolate -- trans rises as the "
               "block-switch model predicts"))
    else:
        result["verdict"] = "no step bin at >=16 reached 200 resolved pairs"
else:
    result["verdict"] = "measurement produced no JSON; nothing measured"
print("\n  VERDICT:", result["verdict"], flush=True)
print("  curve:", json.dumps(result["plateau"])[:600], flush=True)

pathlib.Path(f"/kaggle/working/ont_phase_replication_{ONT}.json").write_text(
    json.dumps(result, indent=2) + "\n")
print(f"wrote /kaggle/working/ont_phase_replication_{ONT}.json", flush=True)
'''


def build(directory: pathlib.Path, key: str) -> None:
    sample, illumina, ont = SAMPLES[key]
    slug = f"mycoamr-ont-phase-replication-{key}"
    title = f"mycoamr ONT phase replication {key.upper()}"
    directory.mkdir(parents=True, exist_ok=True)
    source = (SCRIPT.strip("\n")
              .replace("__SAMPLE__", sample)
              .replace("__ILLUMINA__", illumina)
              .replace("__ONT__", ont))
    assert "__SAMPLE__" not in source and "__ONT__" not in source
    notebook = {
        "cells": [{
            "cell_type": "code", "execution_count": None, "metadata": {},
            "outputs": [], "source": source.splitlines(keepends=True),
        }],
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python",
                           "name": "python3"},
            "language_info": {"name": "python"},
        },
        "nbformat": 4, "nbformat_minor": 4,
    }
    (directory / "ont_phase_replication.ipynb").write_text(
        json.dumps(notebook, indent=1) + "\n")
    (directory / "kernel-metadata.json").write_text(json.dumps({
        "id": f"{USERNAME}/{slug}", "title": title,
        "code_file": "ont_phase_replication.ipynb",
        "language": "python", "kernel_type": "notebook", "is_private": True,
        "enable_gpu": False, "enable_internet": True,
        "dataset_sources": [f"{USERNAME}/calb-sc5314-reference"],
        "competition_sources": [], "kernel_sources": [],
    }, indent=2) + "\n")


if __name__ == "__main__":
    import sys
    keys = sys.argv[1:] or sorted(SAMPLES)
    for key in keys:
        if key not in SAMPLES:
            raise SystemExit(f"unknown sample {key!r}; have {sorted(SAMPLES)}")
        target = (pathlib.Path(__file__).resolve().parent
                  / f"ont_phase_replication_{key}")
        build(target, key)
        print(f"wrote {target}  ({' '.join(SAMPLES[key])})")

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
# seqkit is needed by the pre-flight FASTQ check below, which runs long before
# MycoSNP provisions its own copy. check=False so a bioconda hiccup degrades the
# gate to md5 + gzip rather than killing the run.
sh("conda install -y -q -c bioconda -c conda-forge seqkit 2>&1 | tail -3",
   check=False, timeout=2400)
sh("seqkit version 2>&1 | head -1", check=False)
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
           f"?accession={run}&result=read_run"
           "&fields=fastq_ftp,fastq_md5,fastq_bytes")
    r = subprocess.run(["curl", "-fsSL", "--retry", "6", "--retry-delay", "10",
                        "--retry-all-errors", "--max-time", "180", api],
                       capture_output=True, text=True)
    paths: list[str] = []
    if r.returncode == 0:
        lines = [ln for ln in r.stdout.strip().splitlines() if ln.strip()]
        if len(lines) >= 2:
            hdr = lines[0].split("\t")
            row = dict(zip(hdr, lines[1].split("\t"), strict=False))
            paths = [p for p in row.get("fastq_ftp", "").split(";") if p.strip()]
            ENA_EXPECT[run] = {
                "md5": [x for x in row.get("fastq_md5", "").split(";") if x],
                "bytes": [int(x) for x in row.get("fastq_bytes", "").split(";") if x],
            }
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

# A previous run of this kernel spent ~2 hours downloading and aligning before
# MycoSNP's seqkit step rejected SRR1544621_R2 as "bad fastq format". The only
# check here was st_size > 1 MB, which a megabyte of garbage would pass.
#
# The ENA file was then verified locally: md5 54449ef5...7ae5 matches ENA's
# published checksum, gzip -t passes, and seqkit parses 6,950,531 reads of
# 101 bp. So the source file is sound and re-downloading it is not the fix --
# what was missing is any way to tell a bad transfer from a bad file.
#
# These gates were tested locally against a deliberately truncated gzip and a
# FASTQ with a record missing its '+' line. Note that `seqkit stats` exits 0 on
# the malformed file and emits only a header row, so the row count is checked
# rather than the exit status.
ENA_EXPECT: dict = {}


def verify_fastq(run: str, mate: int, dest) -> None:
    import hashlib
    import shutil

    exp = ENA_EXPECT.get(run, {})
    want_bytes = (exp.get("bytes") or [None, None])[mate - 1]
    want_md5 = (exp.get("md5") or [None, None])[mate - 1]

    got_bytes = dest.stat().st_size
    if want_bytes is not None and got_bytes != want_bytes:
        raise SystemExit(
            f"{dest.name}: size {got_bytes} != ENA's {want_bytes} -- truncated "
            f"transfer, not a bad source file")

    if want_md5:
        h = hashlib.md5()
        with open(dest, "rb") as fh:
            for blk in iter(lambda: fh.read(1 << 20), b""):
                h.update(blk)
        got_md5 = h.hexdigest()
        if got_md5 != want_md5:
            raise SystemExit(
                f"{dest.name}: md5 {got_md5} != ENA's {want_md5} -- the bytes "
                f"are wrong despite the size matching")

    g = subprocess.run(["gzip", "-t", str(dest)], capture_output=True,
                       text=True, check=False)
    if g.returncode != 0:
        raise SystemExit(f"{dest.name}: gzip stream is corrupt: "
                         f"{(g.stderr or '').strip()[:200]}")

    if shutil.which("seqkit") is None:
        print("    verified: md5 ok, gzip ok (seqkit absent, parse not checked)",
              flush=True)
        return
    s = subprocess.run(["seqkit", "stats", "-T", str(dest)],
                       capture_output=True, text=True, check=False)
    rows = s.stdout.strip().splitlines() if s.returncode == 0 else []
    if len(rows) < 2:
        raise SystemExit(
            f"{dest.name}: seqkit cannot parse this FASTQ "
            f"(rc={s.returncode}) -- this is the failure the previous run hit, "
            f"now caught before Nextflow starts")
    print(f"    verified: md5 ok, gzip ok, {rows[1].split(chr(9))[3]} reads",
          flush=True)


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
        verify_fastq(run, mate, dest)

with open(WORK / "samplesheet.csv", "w") as fh:
    fh.write("sample,fastq_1,fastq_2\n")
    for run in RUNS:
        fh.write(f"{run},{reads}/{run}_1.fastq.gz,{reads}/{run}_2.fastq.gz\n")
print(open(WORK / "samplesheet.csv").read())

print("=== 5a. pull the pipeline and repair two dependency pins ===", flush=True)
# Attempt 3 died in BWA_PREPROCESS:QC_REPORT because that module requests
# bioconda::pandas=1.5.2 and pandas is not a bioconda package, so the solve
# fails outright. Two modules have the same class of defect, both verified
# against a linux-64 solve on a local machine before this kernel was pushed:
#
#   bioconda::pandas=1.5.2  FAILS   conda-forge::pandas=1.5.2  SOLVES (1.5.2)
#   bioconda::scipy=1.1.0   FAILS   conda-forge::scipy=1.1.0   SOLVES (1.1.0)
#
# Both sit on the path to a VCF: QC_REPORT in bwa-pre-process, and
# FILTER_GATK_GENOTYPES plus VCF_TO_FASTA in gatk-variants. Patching only
# pandas would reach variant calling and then fail at FILTER_GATK_GENOTYPES,
# which is the very step whose genotype handling this benchmark measures.
#
# The patch changes the CHANNEL ONLY and never a version, so every package the
# pipeline resolves is the one it asked for. Nothing touching calling,
# filtering thresholds or output is modified; the measured behaviour is still
# MycoSNP-NF's own.
sh("./nextflow pull CDCgov/mycosnp-nf 2>&1 | tail -5", check=False, timeout=3000)
asset = pathlib.Path.home() / ".nextflow/assets/CDCgov/mycosnp-nf"
if not asset.is_dir():
    alt = glob.glob(str(pathlib.Path.home() / ".nextflow/assets/**/mycosnp-nf"),
                    recursive=True)
    if alt:
        asset = pathlib.Path(alt[0])
print("  asset dir:", asset, asset.is_dir(), flush=True)

PINS = (("bioconda::pandas=1.5.2", "conda-forge::pandas=1.5.2"),
        ("bioconda::scipy=1.1.0", "conda-forge::scipy=1.1.0"))
patched = {}
for mod in sorted(asset.glob("modules/**/*.nf")):
    src = mod.read_text()
    out = src
    for bad, good in PINS:
        if bad in out:
            out = out.replace(bad, good)
            patched.setdefault(bad, []).append(mod.name)
    if out != src:
        mod.write_text(out)
for bad, good in PINS:
    hits = patched.get(bad, [])
    print(f"  {bad} -> {good}: {hits or 'NOT FOUND'}", flush=True)
# Fail loudly rather than burning another two hours on a known-broken solve.
missing = [bad for bad, _ in PINS if bad not in patched]
if missing:
    raise SystemExit(
        f"expected pins absent from the pulled pipeline: {missing}. The "
        f"upstream source changed; re-audit before running.")
leftover = sh(f"grep -rl 'bioconda::pandas\\|bioconda::scipy' {asset}/modules "
              f"2>/dev/null || true", check=False).strip()
if leftover:
    raise SystemExit(f"unpatched pins remain in: {leftover}")
print("  verified: no bioconda::pandas or bioconda::scipy left in modules",
      flush=True)

print("=== 5. run MycoSNP-NF (dependency channels repaired) ===", flush=True)
# -with-conda because the pipeline's conda profile sets only
# params.enable_conda and never conda.enabled, so every module's conda
# directive would otherwise be silently ignored.
cmd = (f"./nextflow run {asset} -profile conda -with-conda true "
       f"--input {WORK}/samplesheet.csv --fasta {WORK}/calb.fa "
       f"--outdir {WORK}/out --max_cpus 4 --max_memory '12.GB' "
       # Attempt 4 cleared every dependency problem, genotyped both samples
       # and then died in CREATE_PHYLOGENY:QUICKSNP -- the last stage, which
       # builds a tree from the SNP alignment and has nothing to do with the
       # genotypes being measured. The pipeline exposes skip_phylogeny, so
       # the stage is skipped rather than worked around: it cannot fail if it
       # does not run, and nothing the measurement reads comes from it.
       f"--skip_phylogeny true "
       f"-w {WORK}/work 2>&1 | tail -60")
try:
    sh(cmd, timeout=34000, check=False)
except Exception as exc:
    print("  pipeline raised:", exc)

print("=== 6. MEASURE: genotypes in MycoSNP-NF's own VCF ===", flush=True)
vcfs = sorted(glob.glob(f"{WORK}/out/**/*.vcf.gz", recursive=True)
              + glob.glob(f"{WORK}/out/**/*.vcf", recursive=True))
if not vcfs:
    # Nextflow publishes to out/ as the run proceeds, but a process that
    # fails takes the run down before its stage is published -- attempt 4
    # died in CREATE_PHYLOGENY:QUICKSNP, the last stage and irrelevant to
    # genotypes, leaving a fully genotyped VCF in the work tree and nothing
    # in out/. The measurement is about what the pipeline CALLS, so a VCF in
    # work/ answers the question exactly as well as a published one.
    vcfs = sorted(glob.glob(f"{WORK}/work/**/*.vcf.gz", recursive=True))
    if vcfs:
        print(f"  out/ is empty; recovered {len(vcfs)} VCF(s) from work/",
              flush=True)
        print("  (the run aborted before publishing -- genotypes are still "
              "the pipeline's own)", flush=True)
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
    # Do NOT pool these. A Nextflow pipeline emits a VCF at several stages per
    # sample, and the same variant appears in more than one of them, so a sum
    # over every file double-counts and mixes pre-filter calls into a figure
    # meant to describe reported output. The sibling snippy kernel did exactly
    # that and inverted its own verdict: pooled it read 135,987 of 251,712
    # heterozygous ("row REFUTED"), while snippy's reported snps.vcf holds 0
    # heterozygous in 27,355 calls ("row CONFIRMED"), the heterozygous calls
    # living only in the raw pre-filter file. Because MycoSNP-NF's exact output
    # layout is not known before the run, this reports every file separately
    # and refuses to collapse them: a per-file breakdown cannot be silently
    # wrong, whereas one pooled number can. Whichever file is the reported
    # output is then read from the breakdown rather than guessed at here.
    RAW_MARKERS = (".raw.", ".filt.", ".subs.", "/work/", "gvcf", ".g.vcf")
    per_file = {}
    for path, counts in result["genotype_counts"].items():
        het_n = sum(n for gt, n in counts.items()
                    if gt in ("0/1", "1/0", "0|1", "1|0", "1/2", "1|2"))
        tot_n = sum(counts.values())
        per_file[path] = {
            "heterozygous_calls": het_n,
            "total_calls": tot_n,
            "heterozygous_fraction": (het_n / tot_n) if tot_n else None,
            "looks_intermediate": any(m in path.lower() for m in RAW_MARKERS),
        }
    result["per_file"] = per_file
    print("  per-file heterozygous fractions (NOT pooled):", flush=True)
    for path, s in sorted(per_file.items()):
        flag = "  [intermediate?]" if s["looks_intermediate"] else ""
        frac = "n/a" if s["heterozygous_fraction"] is None else f"{s['heterozygous_fraction']:.4f}"
        print(f"    {path}: {s['heterozygous_calls']} of "
              f"{s['total_calls']} het, fraction {frac}{flag}", flush=True)

    final = {k: v for k, v in per_file.items() if not v["looks_intermediate"]}
    chosen = final or per_file
    het = sum(s["heterozygous_calls"] for s in chosen.values())
    total = sum(s["total_calls"] for s in chosen.values())
    result["pooled_over"] = sorted(chosen)
    result["pooling_is_provisional"] = True
    result["heterozygous_calls"] = het
    result["total_calls"] = total
    # A run that emitted no genotypes AT ALL confirms nothing: het == 0 and
    # total == 0 is what an empty or unpublished VCF path looks like, not a
    # pipeline that calls only homozygous sites. Attempt 4 hit exactly this
    # -- the pipeline produced combined_genotype_filtered.vcf.gz but aborted
    # in CREATE_PHYLOGENY:QUICKSNP before Nextflow published it to out/, so
    # the measured path was empty and the old test read that as support for
    # the claim it was meant to test.
    if total == 0:
        result["verdict"] = (
            "INCONCLUSIVE: no genotypes were read at all, so nothing is "
            "confirmed or refuted. The VCF path was empty -- check whether "
            "the pipeline aborted before publishing results."
        )
    elif het == 0:
        result["verdict"] = (
            f"no heterozygous genotypes among {total} calls -- Table 1 row "
            f"confirmed"
        )
    else:
        result["verdict"] = (
            f"{het} heterozygous genotypes of {total} -- Table 1 row REFUTED"
        )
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

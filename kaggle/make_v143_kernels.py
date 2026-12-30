"""Build the v1.43 kernels: the trans asymptote in a second species.

Registered in ANALYSIS_PLAN.md v1.43 and its amendment 1, both committed
before this file was written. The plan fixes the 12 accessions, the reference,
the measurement code path, all three thresholds and the evaluability floor.
Nothing here chooses any of them.

Four kernels of three isolates each, rather than three of four, for headroom
against the 12-hour session cap: this pipeline does NOT downsample, so each
isolate costs more than v1.38's did.

**No downsampling, and that is a registered design choice, not an oversight.**
v1.38 capped every isolate at READ_PAIR_CAP so heterozygous-site density was
comparable across the cohort, because its endpoint depended on that density.
This endpoint depends on the number of read-resolved heterozygous pairs, which
downsampling destroys, and its floor is 100,000 pairs per isolate. Mean depth
is recorded per isolate so any depth dependence in the measurement is visible
rather than hidden.

**No bcftools csq.** This endpoint needs read-backed phase, not consequence
annotation, so the GFF and the panel-gene alias problem do not arise.

    python kaggle/make_v143_kernels.py          # build all four
    python kaggle/make_v143_kernels.py 2        # or one by number
"""

from __future__ import annotations

import json
import pathlib
import sys

USERNAME = "harshinisuresha"
REPO = pathlib.Path(__file__).resolve().parents[1]
PLAN = REPO / "ANALYSIS_PLAN.md"
REPO_URL = "https://github.com/Harshini-Suresha/mycoamr.git"

# Four BioProjects, none of them Fan 2023's PRJNA946688, exactly as
# ANALYSIS_PLAN.md v1.43 pins them: the four non-Fan studies with the most
# qualifying runs in data/ctropicalis_ena_snapshot.tsv, and from each the
# first three qualifying accessions in sorted order. A run qualifies if it is
# paired and carries at least 500,000,000 bases. One kernel per study, so a
# study that fails fails alone and the per-study consistency criterion can
# still be scored on the rest.
GROUPS = {
    1: "SRR35650153 SRR35650154 SRR35650155",   # PRJNA1334599
    2: "SRR20760335 SRR20760336 SRR20760337",   # PRJNA865384, Keighley 2022
    3: "SRR10999803 SRR12823702 SRR12823703",   # PRJNA604451
    4: "SRR33510693 SRR33510695 SRR33510696",   # PRJNA1261104
}
STUDIES = {1: "PRJNA1334599", 2: "PRJNA865384",
           3: "PRJNA604451", 4: "PRJNA1261104"}
MIN_PAIRS = 100_000  # the plan's per-isolate floor

BODY = r'''
# mycoamr - v1.43 study __STUDY__ (__N__ of 4): is 0.1908 the species' or Fan 2023's?
#
# Registered in ANALYSIS_PLAN.md v1.43. This notebook measures, it does not
# decide: the thresholds live in the plan and the verdict is scored locally
# once all four batches are in.
#
# CPU session. bwa, samtools and bcftools are CPU and I/O bound; an
# accelerator would sit idle. Settings -> Accelerator -> None, Internet -> On.

import json, os, pathlib, shutil, subprocess, time

RUNS = __RUNS_LIST__
MIN_PAIRS = __MIN_PAIRS__
STUDY = "__STUDY__"
THREADS = 4
WORK = pathlib.Path("/kaggle/working")
TMP = pathlib.Path("/tmp/v143")
REF = TMP / "ref"
CLONE = pathlib.Path("/tmp/mycoamr")   # NOT under /kaggle/working
REPO_URL = "__REPO_URL__"
OUT = WORK / "trans_prior"
OUT.mkdir(parents=True, exist_ok=True)
TMP.mkdir(parents=True, exist_ok=True)
T0 = time.time()


def sh(cmd, timeout=None):
    r = subprocess.run(cmd, shell=True, text=True,
                       capture_output=True, timeout=timeout)
    if r.returncode:
        raise RuntimeError(f"failed: {cmd}\n{r.stderr[-2000:]}")
    return r.stdout


print("=== 1. TOOLS ===", flush=True)
os.system("apt-get -qq install -y bwa samtools bcftools pigz > /dev/null 2>&1")
os.system("pip -q install sra-tools 2>/dev/null")
for tool in ("bwa", "samtools", "bcftools"):
    print(tool, sh(f"which {tool}").strip() or "MISSING", flush=True)
# SRA toolkit, pinned: Ubuntu's lags far enough that prefetch fails on recent
# submissions. v1.40's batch 5 and 7 lost 7 isolates to the ENA portal API,
# and the SRA path recovered every one of them, so it is the primary here.
SRA = TMP / "sratoolkit"
if not SRA.exists():
    sh(f"cd {TMP} && curl -sL -o sra.tar.gz "
       "https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/3.1.1/"
       "sratoolkit.3.1.1-ubuntu64.tar.gz && tar xzf sra.tar.gz && "
       "mv sratoolkit.3.1.1-ubuntu64 sratoolkit")
os.environ["PATH"] = f"{SRA}/bin:" + os.environ["PATH"]
print("prefetch", sh("prefetch --version | head -2").strip(), flush=True)

print("=== 2. THE REGISTRATION, AND THE PACKAGE ===", flush=True)
if CLONE.exists():
    shutil.rmtree(CLONE)
sh(f"git clone --depth 1 {REPO_URL} {CLONE}")
commit = sh(f"git -C {CLONE} rev-parse HEAD").strip()
plan = CLONE / "ANALYSIS_PLAN.md"
if not plan.exists() or "v1.43" not in plan.read_text():
    raise SystemExit("v1.43 is not registered in this commit; refusing to run")
import hashlib
plan_sha = hashlib.sha256(plan.read_bytes()).hexdigest()
print(f"commit {commit}\nplan sha256 {plan_sha}", flush=True)
sh(f"pip -q install -e {CLONE} 2>&1 | tail -2")
print(sh(f"cd {CLONE} && python -c 'import mycoamr; print(mycoamr.__file__)'"),
      flush=True)

print("=== 3. REFERENCE ===", flush=True)
# C. tropicalis MYA-3404, GCF_000006335.3 (ASM633v3): the assembly v1.38 and
# v1.40 called against. Fingerprint verified below so a silent NCBI republish
# cannot change the frame under us.
REF.mkdir(parents=True, exist_ok=True)
FA = REF / "ctrop.fa"
if not FA.exists():
    url = ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/006/335/"
           "GCF_000006335.3_ASM633v3/"
           "GCF_000006335.3_ASM633v3_genomic.fna.gz")
    for attempt in range(6):
        try:
            sh(f"curl -fsL --retry 5 --retry-all-errors -o {REF}/ctrop.fa.gz "
               f"'{url}' && gzip -t {REF}/ctrop.fa.gz")
            break
        except RuntimeError:
            if attempt == 5:
                raise
            time.sleep(10 * (attempt + 1))
    sh(f"gunzip -c {REF}/ctrop.fa.gz > {FA}")
contigs = int(sh(f"grep -c '^>' {FA}"))
bases = int(sh(f"grep -v '^>' {FA} | tr -d '\\n' | wc -c"))
digest = hashlib.sha256(
    sh(f"grep -v '^>' {FA} | tr -d '\\n' | tr 'acgtn' 'ACGTN'").encode()
).hexdigest()[:16]
print(f"contigs {contigs}, bases {bases}, digest {digest}", flush=True)
if (contigs, bases) != (24, 14630139) or digest != "7dd0fcbf98d1d73c":
    raise SystemExit(
        f"reference fingerprint changed: {contigs}/{bases}/{digest} "
        "vs the 24/14630139/7dd0fcbf98d1d73c that amendment 2 fixes")
if not (REF / "ctrop.fa.bwt").exists():
    sh(f"bwa index -p {REF}/ctrop.fa {FA}", timeout=3600)
sh(f"samtools faidx {FA}")


def fetch(run, d):
    """Reads, SRA first. v1.40 proved the ENA portal API the weaker path."""
    r1, r2 = d / f"{run}_1.fastq.gz", d / f"{run}_2.fastq.gz"
    if r1.exists() and r2.exists():
        return r1, r2
    sh(f"prefetch --max-size 100G -O {d} {run}", timeout=10800)
    sra = next(iter(d.rglob(f"{run}.sra")), None)
    if sra is None:
        raise RuntimeError(f"{run}: prefetch produced no .sra")
    sh(f"cd {d} && fasterq-dump --split-files -e {THREADS} -O {d} {sra}",
       timeout=10800)
    for m in (1, 2):
        plain = d / f"{run}_{m}.fastq"
        if plain.exists():
            sh(f"pigz -p {THREADS} -f {plain}")
    if not (r1.exists() and r2.exists()):
        raise RuntimeError(f"{run}: fasterq-dump gave no paired FASTQ")
    return r1, r2


def process(run):
    out_json = OUT / f"{run}.json"
    if out_json.exists():
        print(f"  {run}: already done", flush=True)
        return json.loads(out_json.read_text())
    d = TMP / run
    d.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    r1, r2 = fetch(run, d)

    # Align at FULL depth: no downsampling. The registered floor is 100,000
    # read-resolved pairs and downsampling destroys exactly that.
    bam = d / f"{run}.bam"
    sh(f"bwa mem -t {THREADS} -R '@RG\\tID:{run}\\tSM:{run}' "
       f"{REF}/ctrop.fa {r1} {r2} 2>/dev/null "
       f"| samtools sort -@ 2 -m 1G -o {bam} -", timeout=36000)
    sh(f"samtools index {bam}")
    depth = sh(f"samtools depth -a {bam} | "
               "awk '{t+=$3; n++} END {printf \"%.2f\", (n? t/n : 0)}'",
               timeout=7200).strip()

    # Call, then keep heterozygous sites. Same bcftools path as v1.38; no csq,
    # because this endpoint needs phase rather than consequence.
    sh(f"bcftools mpileup -f {FA} -a AD,DP -q 20 -Q 20 -Ou {bam} 2>/dev/null "
       f"| bcftools call -mv -Oz -o {d}/raw.vcf.gz 2>/dev/null", timeout=36000)
    sh(f"bcftools filter -i 'QUAL>=30 && FORMAT/DP>=10' -Oz "
       f"-o {d}/filt.vcf.gz {d}/raw.vcf.gz 2>/dev/null")
    sh(f"bcftools index -f {d}/filt.vcf.gz")

    # The measurement, through the package's own supported entry point: the
    # same code that produced the archived C. albicans artifacts.
    meas = d / "trans.json"
    sh(f"cd {CLONE} && python -m mycoamr.cli calibrate "
       f"--bam {bam} --vcf {d}/filt.vcf.gz --ref {FA} "
       f"--jobs {THREADS} --json --out {meas} || true", timeout=36000)
    if not meas.exists():
        raise RuntimeError(f"{run}: calibrate wrote no measurement")
    payload = json.loads(meas.read_text())
    # Resolved pairs: the registered floor is 100,000 of these per isolate.
    # v1.43's and v1.42's kernels summed a "genomewide" list of per-bin dicts
    # that this invocation of calibrate does not emit, so their own
    # resolved_pairs and meets_pair_floor fields read 0/false in every output
    # file. The measurement was unaffected and was scored from the real
    # field, but the derived ones were wrong. Read the real field here, and
    # fail loudly rather than silently recording a zero if it is missing.
    if "n_resolved_pairs" not in payload:
        raise RuntimeError(
            f"{run}: calibrate emitted no n_resolved_pairs; keys="
            f"{sorted(payload)}")
    resolved = int(payload["n_resolved_pairs"])
    payload["resolved_pairs"] = resolved
    payload["meets_pair_floor"] = resolved >= MIN_PAIRS
    payload["study"] = STUDY
    payload["run"] = run
    payload["mean_depth"] = depth
    payload["commit"] = commit
    payload["plan_sha256"] = plan_sha
    payload["minutes"] = round((time.time() - t0) / 60, 1)
    out_json.write_text(json.dumps(payload, indent=1))

    shutil.rmtree(d, ignore_errors=True)   # BAMs are large; the JSON is the output
    print(f"  {run}: depth {depth}x, {payload['minutes']} min", flush=True)
    return payload


print(f"=== 4. MEASURE {len(RUNS)} ISOLATES ===", flush=True)
rows, failures = [], []
for run in RUNS:
    try:
        rows.append(process(run))
    except Exception as err:
        failures.append({"run": run, "error": repr(err)[:400]})
        print(f"  {run}: FAILED {err!r:.300}", flush=True)
        shutil.rmtree(TMP / run, ignore_errors=True)

(WORK / "v143_failures.json").write_text(json.dumps(failures, indent=1))
print(f"=== DONE {len(rows)} measured, {len(failures)} failed, "
      f"{(time.time() - T0) / 3600:.2f} h ===", flush=True)
for r in rows:
    ok = "ok" if r["meets_pair_floor"] else "BELOW FLOOR"
    print(f"  {r['run']}: {r['resolved_pairs']:,} resolved pairs "
          f"(floor {MIN_PAIRS:,}) {ok}", flush=True)
'''


def build(n: int) -> pathlib.Path:
    if not PLAN.exists() or "v1.43" not in PLAN.read_text():
        raise SystemExit("v1.43 must be registered in ANALYSIS_PLAN.md first")
    runs = GROUPS[n]
    body = (BODY
            .replace("__REPO_URL__", REPO_URL)
            .replace("__RUNS_LIST__", repr(runs.split()))
            .replace("__MIN_PAIRS__", str(MIN_PAIRS))
            .replace("__STUDY__", STUDIES[n])
            .replace("__N__", str(n)))
    slug = f"mycoamr-v143-trans-{n}"
    out = REPO / "kaggle" / f"v143_trans_{n}"
    out.mkdir(parents=True, exist_ok=True)
    nb = {"cells": [{"cell_type": "code", "execution_count": None,
                     "metadata": {}, "outputs": [],
                     "source": body.splitlines(True)}],
          "metadata": {"kernelspec": {"display_name": "Python 3",
                                      "language": "python", "name": "python3"},
                       "language_info": {"name": "python"}},
          "nbformat": 4, "nbformat_minor": 5}
    (out / "v143_trans.ipynb").write_text(json.dumps(nb, indent=1))
    (out / "kernel-metadata.json").write_text(json.dumps({
        "id": f"{USERNAME}/{slug}",
        "title": f"mycoamr v143 trans {n}",
        "code_file": "v143_trans.ipynb", "language": "python",
        "kernel_type": "notebook", "is_private": True,
        "enable_gpu": False, "enable_internet": True,
        "dataset_sources": [], "competition_sources": [], "kernel_sources": [],
    }, indent=1))
    print(f"wrote {out.name}: {len(runs.split())} isolates ({runs})")
    return out


def main() -> int:
    keys = [int(a) for a in sys.argv[1:]] or sorted(GROUPS)
    planned = sorted(" ".join(GROUPS.values()).split())
    if len(planned) != 12 or len(set(planned)) != 12:
        raise SystemExit(f"the groups do not carry 12 distinct runs: {planned}")
    for k in keys:
        if k not in GROUPS:
            raise SystemExit(f"unknown batch {k}; choose from {sorted(GROUPS)}")
        build(k)
    print("\npush with:")
    for k in keys:
        print(f"  kaggle kernels push -p kaggle/v143_trans_{k}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Build the v1.42 kernel: the trans asymptote in a different C. albicans study.

Registered in ANALYSIS_PLAN.md v1.42, committed before this file was written.
The plan fixes the three accessions, the reference, both criteria, the pair
floor and the demotion of the log-loss to descriptive. Nothing here chooses any
of them.

**The reference comes from the clone, not from NCBI.** `data/reference/calb.fa`
is tracked, so the kernel gets byte-for-byte the assembly the original six
isolates were called against. v1.41 downloaded its reference and had to be
amended when a guessed digest did not reproduce; this avoids the class of error
entirely rather than guarding against it. The fingerprint is still verified.

    python kaggle/make_v142_kernel.py
"""

from __future__ import annotations

import json
import pathlib

USERNAME = "harshinisuresha"
REPO = pathlib.Path(__file__).resolve().parents[1]
PLAN = REPO / "ANALYSIS_PLAN.md"
REPO_URL = "https://github.com/Harshini-Suresha/mycoamr.git"

# The first 3 accessions in sorted order of data/scott2026_cohort.tsv, as
# ANALYSIS_PLAN.md v1.42 pins them.
RUNS = "SRR27719056 SRR27719057 SRR27719058"
MIN_PAIRS = 100_000
REF_CONTIGS = 8
REF_BASES = 14_282_666
REF_DIGEST = "504c7ff6b5592170"

BODY = r'''
# mycoamr - v1.42: the trans asymptote in a different C. albicans study
#
# Registered in ANALYSIS_PLAN.md v1.42. Section 3.3's measurement rests on six
# isolates, five of them consecutive samples from one study. v1.41 tests
# whether the number crosses species; this tests whether it crosses studies
# within C. albicans, which the registration states is the heavier test of the
# two for the published value's transferability.
#
# This notebook measures. It does not decide: the thresholds live in the plan
# and the verdict is scored locally.
#
# CPU session. Settings -> Accelerator -> None, Internet -> On.

import hashlib, json, os, pathlib, shutil, subprocess, time

RUNS = "__RUNS__".split()
MIN_PAIRS = __MIN_PAIRS__
REF_CONTIGS, REF_BASES, REF_DIGEST = __CONTIGS__, __BASES__, "__DIGEST__"
REPO_URL = "__REPO_URL__"
THREADS = 4
WORK = pathlib.Path("/kaggle/working")
TMP = pathlib.Path("/tmp/v142")
CLONE = pathlib.Path("/tmp/mycoamr")   # NOT under /kaggle/working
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
for tool in ("bwa", "samtools", "bcftools"):
    print(tool, sh(f"which {tool}").strip(), flush=True)
SRA = TMP / "sratoolkit"
if not SRA.exists():
    sh(f"cd {TMP} && curl -sL -o sra.tar.gz "
       "https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/3.1.1/"
       "sratoolkit.3.1.1-ubuntu64.tar.gz && tar xzf sra.tar.gz && "
       "mv sratoolkit.3.1.1-ubuntu64 sratoolkit")
os.environ["PATH"] = f"{SRA}/bin:" + os.environ["PATH"]
print("prefetch", sh("prefetch --version | head -2").strip(), flush=True)

print("=== 2. THE REGISTRATION, THE PACKAGE, THE REFERENCE ===", flush=True)
if CLONE.exists():
    shutil.rmtree(CLONE)
sh(f"git clone --depth 1 {REPO_URL} {CLONE}")
commit = sh(f"git -C {CLONE} rev-parse HEAD").strip()
plan = CLONE / "ANALYSIS_PLAN.md"
if not plan.exists() or "v1.42" not in plan.read_text():
    raise SystemExit("v1.42 is not registered in this commit; refusing to run")
plan_sha = hashlib.sha256(plan.read_bytes()).hexdigest()
print(f"commit {commit}\nplan sha256 {plan_sha}", flush=True)
sh(f"pip -q install -e {CLONE} 2>&1 | tail -2")

# The reference travels with the clone: byte-for-byte what the original six
# isolates were called against, so there is no download to guess at.
FA = CLONE / "data" / "reference" / "calb.fa"
if not FA.exists():
    raise SystemExit("data/reference/calb.fa is not in this commit")
contigs = int(sh(f"grep -c '^>' {FA}"))
bases = int(sh(f"grep -v '^>' {FA} | tr -d '\\n' | wc -c"))
digest = hashlib.sha256(
    sh(f"grep -v '^>' {FA} | tr -d '\\n' | tr 'acgtn' 'ACGTN'").encode()
).hexdigest()[:16]
print(f"contigs {contigs}, bases {bases}, digest {digest}", flush=True)
if (contigs, bases, digest) != (REF_CONTIGS, REF_BASES, REF_DIGEST):
    raise SystemExit(
        f"reference fingerprint {contigs}/{bases}/{digest} does not match the "
        f"registered {REF_CONTIGS}/{REF_BASES}/{REF_DIGEST}")
REF = TMP / "ref"
REF.mkdir(parents=True, exist_ok=True)
shutil.copy(FA, REF / "calb.fa")
FA = REF / "calb.fa"
sh(f"bwa index -p {REF}/calb.fa {FA}", timeout=3600)
sh(f"samtools faidx {FA}")


def fetch(run, d):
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
        return json.loads(out_json.read_text())
    d = TMP / run
    d.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    r1, r2 = fetch(run, d)

    # Full depth, no downsampling: the floor is 100,000 read-resolved pairs and
    # capping destroys exactly those. Depth is recorded instead.
    bam = d / f"{run}.bam"
    sh(f"bwa mem -t {THREADS} -R '@RG\\tID:{run}\\tSM:{run}' "
       f"{REF}/calb.fa {r1} {r2} 2>/dev/null "
       f"| samtools sort -@ 2 -m 1G -o {bam} -", timeout=36000)
    sh(f"samtools index {bam}")
    depth = sh(f"samtools depth -a {bam} | "
               "awk '{t+=$3; n++} END {printf \"%.2f\", (n? t/n : 0)}'",
               timeout=7200).strip()

    sh(f"bcftools mpileup -f {FA} -a AD,DP -q 20 -Q 20 -Ou {bam} 2>/dev/null "
       f"| bcftools call -mv -Oz -o {d}/raw.vcf.gz 2>/dev/null", timeout=36000)
    sh(f"bcftools filter -i 'QUAL>=30 && FORMAT/DP>=10' -Oz "
       f"-o {d}/filt.vcf.gz {d}/raw.vcf.gz 2>/dev/null")
    sh(f"bcftools index -f {d}/filt.vcf.gz")

    meas = d / "trans.json"
    sh(f"cd {CLONE} && python -m mycoamr.cli calibrate "
       f"--bam {bam} --vcf {d}/filt.vcf.gz --ref {FA} "
       f"--jobs {THREADS} --json --out {meas} || true", timeout=36000)
    if not meas.exists():
        raise RuntimeError(f"{run}: calibrate wrote no measurement")
    payload = json.loads(meas.read_text())
    bins = payload.get("genomewide") or []
    resolved = sum(int(b.get("cis", 0)) + int(b.get("trans", 0)) for b in bins)
    payload.update({
        "run": run, "resolved_pairs": resolved,
        "meets_pair_floor": resolved >= MIN_PAIRS, "mean_depth": depth,
        "commit": commit, "plan_sha256": plan_sha,
        "minutes": round((time.time() - t0) / 60, 1),
    })
    out_json.write_text(json.dumps(payload, indent=1))
    shutil.rmtree(d, ignore_errors=True)
    print(f"  {run}: depth {depth}x, {resolved:,} pairs, "
          f"{payload['minutes']} min", flush=True)
    return payload


print(f"=== 3. MEASURE {len(RUNS)} ISOLATES ===", flush=True)
rows, failures = [], []
for run in RUNS:
    try:
        rows.append(process(run))
    except Exception as err:                      # noqa: BLE001
        failures.append({"run": run, "error": repr(err)[:400]})
        print(f"  {run}: FAILED {err!r:.300}", flush=True)
        shutil.rmtree(TMP / run, ignore_errors=True)

(WORK / "v142_failures.json").write_text(json.dumps(failures, indent=1))
print(f"=== DONE {len(rows)} measured, {len(failures)} failed, "
      f"{(time.time() - T0) / 3600:.2f} h ===", flush=True)
for r in rows:
    ok = "ok" if r["meets_pair_floor"] else "BELOW FLOOR"
    print(f"  {r['run']}: {r['resolved_pairs']:,} resolved pairs "
          f"(floor {MIN_PAIRS:,}) {ok}", flush=True)
'''


def main() -> int:
    if not PLAN.exists() or "v1.42" not in PLAN.read_text():
        raise SystemExit("v1.42 must be registered in ANALYSIS_PLAN.md first")
    body = (BODY
            .replace("__REPO_URL__", REPO_URL)
            .replace("__RUNS__", RUNS)
            .replace("__MIN_PAIRS__", str(MIN_PAIRS))
            .replace("__CONTIGS__", str(REF_CONTIGS))
            .replace("__BASES__", str(REF_BASES))
            .replace("__DIGEST__", REF_DIGEST))
    leftover = [t for t in ("__RUNS__", "__MIN_PAIRS__", "__REPO_URL__",
                            "__CONTIGS__", "__BASES__", "__DIGEST__")
                if t in body]
    if leftover:
        raise SystemExit(f"unsubstituted placeholders: {leftover}")
    out = REPO / "kaggle" / "v142_trans_albicans"
    out.mkdir(parents=True, exist_ok=True)
    nb = {"cells": [{"cell_type": "code", "execution_count": None,
                     "metadata": {}, "outputs": [],
                     "source": body.splitlines(True)}],
          "metadata": {"kernelspec": {"display_name": "Python 3",
                                      "language": "python", "name": "python3"},
                       "language_info": {"name": "python"}},
          "nbformat": 4, "nbformat_minor": 5}
    (out / "v142_trans.ipynb").write_text(json.dumps(nb, indent=1))
    (out / "kernel-metadata.json").write_text(json.dumps({
        "id": f"{USERNAME}/mycoamr-v142-trans-albicans",
        "title": "mycoamr v142 trans albicans",
        "code_file": "v142_trans.ipynb", "language": "python",
        "kernel_type": "notebook", "is_private": True,
        "enable_gpu": False, "enable_internet": True,
        "dataset_sources": [], "competition_sources": [], "kernel_sources": [],
    }, indent=1))
    print(f"wrote {out.name}: {RUNS}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

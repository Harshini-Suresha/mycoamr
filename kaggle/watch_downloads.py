"""Download + integrate mycoamr Kaggle outputs as kernels finish.

Launched 2026-12-17 after pushing the last seven kernels (atlas
C3/C4/D3, ChroQueTas-fixed, Scott repair, matched-substitution
batches 2-3). Polls `kaggle kernels status` every five minutes; when a
kernel reaches a terminal state it downloads the output and runs the
dependent local integration:

- scott-call-1-repair -> flatten VCF/BED into the Scott results dir,
  then re-run `examples/scott_buffering_replication.py`.
- atlas-c3/c4/d3 -> `data/atlas_c3|atlas_c4|atlas_d3`, then (once all
  three are in) the expansion merge into `data/atlas_expansion_merged/`.
- chroqueta-assembly -> `data/validation/chroqueta_assembly/`
  (ERROR outputs are downloaded too, for diagnosis; no auto-repush).
- matched-substitution-calling-2/-3 -> VCFs merged into
  `data/matched_substitution/vcf/`, then (once both are in) the
  v1.5 endpoint `examples/matched_substitution_endpoint.py`.

State is `data/watch_downloads_state.json`; completed steps are not
repeated on restart. Run detached:

    nohup .venv/bin/python kaggle/watch_downloads.py \\
        >> data/watch_downloads.log 2>&1 &

The detached loop died silently on 2026-12-18 (last poll 03:11Z) and
the remaining kernels had to be integrated by invoking the handlers
manually. Prefer `--once` under an external scheduler (revived every
few minutes, each run a single poll pass), which survives terminal
closes and reboots:

    */5 * * * * cd <repo> && .venv/bin/python kaggle/watch_downloads.py \\
        --once >> data/watch_downloads.log 2>&1
"""

import argparse
import json
import pathlib
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone

REPO = pathlib.Path(__file__).resolve().parent.parent
PY = REPO / ".venv" / "bin" / "python"
if not PY.exists():
    PY = pathlib.Path(sys.executable)
POLL_SECONDS = 300
STATE = REPO / "data" / "watch_downloads_state.json"
STAGING = REPO / "data" / "kaggle_downloads"
TERMINAL = ("COMPLETE", "ERROR", "FAILED", "CANCEL_ACKNOWLEDGED")

KERNELS = {
    "scott_repair": "harshinisuresha/mycoamr-scott-call-1-repair",
    "atlas_c3": "harshinisuresha/mycoamr-loh-prone-atlas-c3-continuation",
    "atlas_c4": "harshinisuresha/mycoamr-loh-prone-atlas-c4-repair",
    "atlas_d3": "harshinisuresha/mycoamr-loh-prone-atlas-d3-continuation",
    "chroqueta": "harshinisuresha/mycoamr-chroqueta-assembly-comparison",
    "matched_b2": "harshinisuresha/mycoamr-matched-substitution-calling-2",
    "matched_b3": "harshinisuresha/mycoamr-matched-substitution-calling-3",
    "scott_repair2": "harshinisuresha/mycoamr-scott-call-1-repair-2",
    "atlas_c5": "harshinisuresha/mycoamr-loh-prone-atlas-c5-repair",
    "matched_b3repair": "harshinisuresha/mycoamr-matched-substitution-calling-3-repair",
    "matched_b2repair": "harshinisuresha/mycoamr-matched-substitution-calling-2-repair",
    "scott_full1": "harshinisuresha/mycoamr-scott-full-1",
    "scott_full2": "harshinisuresha/mycoamr-scott-full-2",
    "scott_full3": "harshinisuresha/mycoamr-scott-full-3",
    "scott_full4": "harshinisuresha/mycoamr-scott-full-4",
    "scott_full5": "harshinisuresha/mycoamr-scott-full-5",
    "scott_full6": "harshinisuresha/mycoamr-scott-full-6",
    "atlas_e": "harshinisuresha/mycoamr-loh-prone-atlas-e-expansion",
    "deepvariant_truth": "harshinisuresha/mycoamr-deepvariant-truth-cases",
}


def log(msg):
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[{ts}] {msg}", flush=True)


def status(kernel):
    try:
        r = subprocess.run(
            ["kaggle", "kernels", "status", kernel],
            capture_output=True, text=True, timeout=90,
        )
    except Exception as err:
        log(f"status {kernel} failed: {err!r}")
        return "UNKNOWN"
    out = (r.stdout + r.stderr).strip()
    for token in ("RUNNING", "QUEUED", "COMPLETE", "ERROR", "CANCEL_ACKNOWLEDGED"):
        if token in out:
            return token
    if "404" in out or "Cannot access" in out or "Not Found" in out:
        return "NOTFOUND"
    return "UNKNOWN"


def download(kernel, dest: pathlib.Path):
    dest.mkdir(parents=True, exist_ok=True)
    r = subprocess.run(
        ["kaggle", "kernels", "output", kernel, "-p", str(dest)],
        capture_output=True, text=True, timeout=3600, cwd=REPO,
    )
    tail = (r.stdout + r.stderr).strip().splitlines()[-3:]
    log(f"download {kernel} rc={r.returncode} :: {' | '.join(tail)}")
    return r.returncode == 0


def run(cmd):
    log(f"run: {' '.join(cmd)}")
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=86400, cwd=REPO)
    log(f"rc={r.returncode} stdout_tail={r.stdout.strip().splitlines()[-3:] if r.stdout.strip() else []}")
    if r.returncode != 0:
        log(f"stderr_tail={r.stderr.strip().splitlines()[-5:]}")
    return r.returncode == 0


def load_state():
    if STATE.exists():
        return json.loads(STATE.read_text())
    return {"done": []}


def save_state(state):
    STATE.write_text(json.dumps(state, indent=1) + "\n")


def mark(state, step, done):
    if step not in done:
        done.append(step)
        state["done"] = done
        save_state(state)


def handle_scott_repair(name, state, done):
    slug = KERNELS[name]
    stage = STAGING / name
    if not download(slug, stage):
        return
    quota = REPO / "data/scott2026/calling/results"
    prov = REPO / f"data/scott2026/calling/{name}_output"
    prov.mkdir(parents=True, exist_ok=True)
    moved = 0
    for f in sorted(stage.rglob("*.csq.vcf")) + sorted(stage.rglob("*.cov.bed")):
        shutil.copy2(f, quota / f.name)
        moved += 1
    for f in stage.rglob("scott_failures.tsv"):
        shutil.copy2(f, prov / "scott_failures.tsv")
    log(f"scott repair: flattened {moved} files into {quota}")
    if run([str(PY), "examples/scott_buffering_replication.py"]):
        mark(state, f"{name}_integrated", done)


def handle_scott_full(name, state, done):
    # Full-cohort batches flatten into results_full/ ONLY: the frozen
    # protocol script reads results/ (35 runs) and must not be re-run
    # on the expanded set (2026-12-17 deviation, ANALYSIS_DEVIATIONS).
    slug = KERNELS[name]
    stage = STAGING / name
    if not download(slug, stage):
        return False
    quota = REPO / "data/scott2026/calling/results_full"
    quota.mkdir(parents=True, exist_ok=True)
    prov = REPO / f"data/scott2026/calling/{name}_output"
    prov.mkdir(parents=True, exist_ok=True)
    moved = 0
    for f in sorted(stage.rglob("*.csq.vcf")) + sorted(stage.rglob("*.cov.bed")):
        shutil.copy2(f, quota / f.name)
        moved += 1
    for f in stage.rglob("scott_failures.tsv"):
        shutil.copy2(f, prov / "scott_failures.tsv")
    log(f"{name}: flattened {moved} files into {quota} (no protocol re-run)")
    return True


def handle_atlas_simple(name, dest_rel):
    slug = KERNELS[name]
    dest = REPO / dest_rel
    if (dest / "run_qc.tsv").exists():
        log(f"{name}: {dest_rel} already present; skipping download")
        return True
    stage = STAGING / name
    if not download(slug, stage):
        return False
    # Kernel output is the working dir verbatim; atlas kernels write
    # run_qc.tsv at its root, so download straight to the target instead
    # when the staging copy has it at root.
    if (stage / "run_qc.tsv").exists():
        if dest.exists():
            shutil.rmtree(dest)
        shutil.move(str(stage), str(dest))
        log(f"{name}: staged output moved to {dest_rel}")
        return True
    log(f"{name}: WARNING no run_qc.tsv in download; left in {stage}")
    return False


def maybe_merge_atlas(state, done):
    parts = {
        "C": ["data/atlas_c", "data/atlas_c2", "data/atlas_c3", "data/atlas_c4", "data/atlas_c5"],
        "D": ["data/atlas_d", "data/atlas_d2", "data/atlas_d3"],
        "E": ["data/atlas_e"],
    }
    if not all((REPO / p / "run_qc.tsv").exists() for ps in parts.values() for p in ps):
        log("atlas merge: not all partition dirs present yet; waiting")
        return
    cmd = [str(PY), "examples/merge_atlas.py"]
    for label, ps in parts.items():
        cmd += [item for p in ps for item in ("--partition", f"{label}={p}")]
    cmd += ["--gff", "data/reference/calb.gff",
            "--out-dir", "data/atlas_expansion_merged"]
    if run(cmd):
        mark(state, "atlas_expansion_merged", done)


def handle_matched_batch(name):
    slug = KERNELS[name]
    stage = STAGING / name
    if not download(slug, stage):
        return False
    vcf_dir = REPO / "data/matched_substitution/vcf"
    moved = 0
    for f in sorted(stage.rglob("*.csq.vcf.gz")) + sorted(stage.rglob("*.cov.bed")):
        shutil.copy2(f, vcf_dir / f.name)
        moved += 1
    for f in stage.rglob("depths.tsv"):
        shutil.copy2(f, REPO / f"data/matched_substitution/depths_{name}.tsv")
    log(f"{name}: flattened {moved} files into {vcf_dir}")
    return True


def maybe_matched_endpoint(state, done):
    # Gate on cohort completeness itself (26 manifest runs), not on
    # which batch/repair produced them; the endpoint script also
    # refuses to run until every manifest VCF is present.
    import csv as _csv
    cohort = REPO / "data/matched_substitution_cohort.tsv"
    runs = [r["run_accession"] for r in _csv.DictReader(
        cohort.open(encoding="utf-8"), delimiter="\t")]
    vcf_dir = REPO / "data/matched_substitution/vcf"
    missing = [r for r in runs if not (vcf_dir / f"{r}.csq.vcf.gz").exists()]
    if missing:
        log(f"matched endpoint: {len(missing)} VCFs still missing; waiting")
        return
    if run([str(PY), "examples/matched_substitution_endpoint.py"]):
        mark(state, "matched_endpoint_integrated", done)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--once", action="store_true",
        help="single poll pass then exit (for cron/launchd scheduling)",
    )
    args = parser.parse_args(argv)
    state = load_state()
    done = state["done"]
    log(f"watch_downloads started; already done: {done}")
    while True:
        pending = []
        for name, slug in KERNELS.items():
            step = f"{name}_downloaded"
            if step in done:
                continue
            st = status(slug)
            log(f"{name}: {st}")
            if st in TERMINAL or st == "ERROR":
                log(f"{name}: terminal ({st}); downloading")
                if name in ("scott_repair", "scott_repair2"):
                    handle_scott_repair(name, state, done)
                    mark(state, step, done)
                elif name.startswith("scott_full"):
                    if handle_scott_full(name, state, done):
                        mark(state, step, done)
                elif name in ("atlas_c3", "atlas_c4", "atlas_c5", "atlas_d3", "atlas_e"):
                    dest = {"atlas_c3": "data/atlas_c3", "atlas_c4": "data/atlas_c4",
                            "atlas_c5": "data/atlas_c5", "atlas_e": "data/atlas_e",
                            "atlas_d3": "data/atlas_d3"}[name]
                    if handle_atlas_simple(name, dest):
                        mark(state, step, done)
                elif name == "deepvariant_truth":
                    if download(slug, REPO / "data/validation/deepvariant_truth"):
                        mark(state, step, done)
                        log("deepvariant_truth downloaded; per-isolate "
                            "scoring vs bcftools primaries is manual")
                elif name == "chroqueta":
                    if download(slug, REPO / "data/validation/chroqueta_assembly"):
                        mark(state, step, done)
                        log(f"chroqueta terminal={st}: output in "
                            "data/validation/chroqueta_assembly/; "
                            "assembly-level concordance scoring is manual")
                elif name in ("matched_b2", "matched_b3", "matched_b3repair", "matched_b2repair") \
                        and handle_matched_batch(name):
                    mark(state, step, done)
            elif st == "NOTFOUND":
                log(f"{name}: NOTFOUND (never pushed?) - will keep retrying")
                pending.append(name)
            else:
                pending.append(name)
        if "atlas_c3_downloaded" in done and "atlas_c4_downloaded" in done \
                and "atlas_c5_downloaded" in done and "atlas_d3_downloaded" in done \
                and "atlas_e_downloaded" in done \
                and "atlas_expansion_merged" not in done:
            maybe_merge_atlas(state, done)
        if "matched_b2_downloaded" in done and "matched_b3_downloaded" in done \
                and "matched_b3repair_downloaded" in done \
                and "matched_b2repair_downloaded" in done \
                and "matched_endpoint_integrated" not in done:
            maybe_matched_endpoint(state, done)
        if not pending and all(f"{n}_downloaded" in done for n in KERNELS) \
                and "atlas_expansion_merged" in done \
                and "matched_endpoint_integrated" in done \
                and "scott_repair_integrated" in done \
                and "scott_repair2_integrated" in done:
            log("watch_downloads: all kernels downloaded and integrated; exiting")
            return 0
        if args.once:
            log(f"watch_downloads --once: {len(pending)} kernel(s) pending; "
                "exiting for external scheduler")
            return 0
        time.sleep(POLL_SECONDS)


if __name__ == "__main__":
    raise SystemExit(main())

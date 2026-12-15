"""Watch Kaggle slots (either pool); push atlas-D when one frees.

Kaggle caps concurrent sessions per pool: 5 CPU, 2 GPU (push beyond
the cap is rejected, not queued). Polls the five CPU kernels and the
two GPU kernels every POLL_SECONDS. When a CPU slot is free, pushes
kaggle/loh_atlas_d with enable_gpu=false; else when a GPU slot is
free, flips enable_gpu=true and pushes (the notebook apt-installs
bwa/samtools/bcftools, so it runs on either image). Exits after D
reaches QUEUED/RUNNING. Lightweight: status calls only.

    .venv/bin/python kaggle/loh_atlas_d/watch_and_push.py
"""

import json
import pathlib
import subprocess
import time
from datetime import datetime, timezone

CPU_KERNELS = [
    "harshinisuresha/mycoamr-loh-prone-atlas-c-expansion",
    "harshinisuresha/mycoamr-scott-call-1",
    "harshinisuresha/mycoamr-scott-call-2",
    "harshinisuresha/mycoamr-scott-call-3",
    "harshinisuresha/mycoamr-deepvariant-batch4-orthogonal-calling",
]
GPU_KERNELS = [
    "harshinisuresha/mycoamr-ont-sc5314-trans-prior-srr24449796",
    "harshinisuresha/mycoamr-coste-2007-cohort-calling",
]
D_KERNEL = "harshinisuresha/mycoamr-loh-prone-atlas-d-expansion"
METADATA = pathlib.Path("kaggle/loh_atlas_d/kernel-metadata.json")
POLL_SECONDS = 180


def log(msg):
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[{ts}] {msg}", flush=True)


def status(kernel):
    r = subprocess.run(
        ["kaggle", "kernels", "status", kernel],
        capture_output=True, text=True, timeout=60,
    )
    out = (r.stdout + r.stderr).strip()
    for token in ("RUNNING", "QUEUED", "COMPLETE", "ERROR", "FAILED", "CANCELACKNOWLEDGED"):
        if token in out:
            return token
    return f"UNKNOWN({out[:120]})"


def set_gpu(flag):
    meta = json.loads(METADATA.read_text())
    meta["enable_gpu"] = flag
    METADATA.write_text(json.dumps(meta, indent=1) + "\n", encoding="utf-8")
    log(f"metadata enable_gpu={flag}")


def try_push(gpu_flag):
    set_gpu(gpu_flag)
    r = subprocess.run(
        ["kaggle", "kernels", "push", "-p", "kaggle/loh_atlas_d"],
        capture_output=True, text=True, timeout=600,
    )
    log(f"push (gpu={gpu_flag}) stdout: {r.stdout.strip()[-400:]}")
    log(f"push (gpu={gpu_flag}) stderr: {r.stderr.strip()[-400:]}")
    return "successfully pushed" in (r.stdout + r.stderr)


def main():
    log(f"watcher v2 started pid={__import__('os').getpid()}")
    while True:
        try:
            cpu = {k: status(k) for k in CPU_KERNELS}
            gpu = {k: status(k) for k in GPU_KERNELS}
        except Exception as err:  # transient CLI/network failure: retry
            log(f"status check failed: {err!r}; retrying")
            time.sleep(POLL_SECONDS)
            continue
        n_cpu = sum(1 for s in cpu.values() if s == "RUNNING")
        n_gpu = sum(1 for s in gpu.values() if s == "RUNNING")
        log(f"poll: CPU {n_cpu}/5 RUNNING, GPU {n_gpu}/2 RUNNING")
        pushed = False
        if n_cpu < 5:
            log("CPU slot free; pushing atlas D (CPU)")
            pushed = try_push(False)
        elif n_gpu < 2:
            log("GPU slot free; pushing atlas D (GPU)")
            pushed = try_push(True)
        if pushed:
            for _ in range(10):
                time.sleep(30)
                s = status(D_KERNEL)
                log(f"D status: {s}")
                if s in ("RUNNING", "QUEUED", "ERROR", "FAILED", "COMPLETE"):
                    break
            log("watcher done")
            return 0
        time.sleep(POLL_SECONDS)


if __name__ == "__main__":
    raise SystemExit(main())

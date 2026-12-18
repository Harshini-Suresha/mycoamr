"""Push the Scott full-cohort wave as Kaggle slots free (2026-12-17).

Ordered queue: scott-full-1 is GPU-flagged (fills the GPU pool once the
weekly GPU quota resets; quota rejections are waits), batches 2-6 are
CPU. Each cycle tries every not-yet-pushed kernel once; session-cap
and quota rejections are waits, not failures. Exits when every kernel
in the wave exists (RUNNING/QUEUED/COMPLETE).
`kaggle/watch_downloads.py` downloads and flattens each output to
`data/scott2026/calling/results_full/` on completion.

    nohup .venv/bin/python kaggle/queue_wave.py >> data/queue_wave.log 2>&1 &
"""

import pathlib
import subprocess
import time
from datetime import datetime, timezone

REPO = pathlib.Path(__file__).resolve().parent.parent

WAVE = [
    ("kaggle/scott_full_1", "harshinisuresha/mycoamr-scott-full-1"),
    ("kaggle/scott_full_2", "harshinisuresha/mycoamr-scott-full-2"),
    ("kaggle/scott_full_3", "harshinisuresha/mycoamr-scott-full-3"),
    ("kaggle/scott_full_4", "harshinisuresha/mycoamr-scott-full-4"),
    ("kaggle/scott_full_5", "harshinisuresha/mycoamr-scott-full-5"),
    ("kaggle/scott_full_6", "harshinisuresha/mycoamr-scott-full-6"),
]


def log(msg):
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[{ts}] {msg}", flush=True)


def status(kernel):
    try:
        r = subprocess.run(["kaggle", "kernels", "status", kernel],
                           capture_output=True, text=True, timeout=90)
    except Exception as err:
        log(f"status {kernel} failed: {err!r}")
        return "UNKNOWN"
    out = (r.stdout + r.stderr).strip()
    for token in ("RUNNING", "QUEUED", "COMPLETE", "ERROR"):
        if token in out:
            return token
    return "NOTFOUND"


def main():
    log("queue_wave watcher started (scott full cohort, 6 batches)")
    pushed = set()
    while True:
        for rel_dir, kernel in WAVE:
            name = kernel.split("/")[-1]
            if name in pushed:
                continue
            if status(kernel) in ("RUNNING", "QUEUED", "COMPLETE"):
                log(f"{name}: already exists; marking pushed")
                pushed.add(name)
                continue
            r = subprocess.run(["kaggle", "kernels", "push", "-p", rel_dir],
                               capture_output=True, text=True, timeout=600, cwd=REPO)
            out = (r.stdout + r.stderr).strip()
            if "successfully pushed" in out:
                log(f"{name}: PUSHED")
                pushed.add(name)
            else:
                log(f"{name}: not yet ({out[-160:]})")
        if len(pushed) == len(WAVE):
            log("queue_wave: whole wave pushed; watcher done")
            return 0
        log(f"queue_wave: pending {[k.split('/')[-1] for _, k in WAVE if k.split('/')[-1] not in pushed]}")
        time.sleep(300)


if __name__ == "__main__":
    raise SystemExit(main())

"""Push the atlas C5 repair kernel as a CPU slot frees (2026-12-17).

C5 (three partition-C runs C4 lost to ENA fetch failures) first tried
the GPU pool, but the weekly GPU quota (30 h) is exhausted; the five
CPU slots were full when it was created. This watcher retries
`kaggle kernels push -p kaggle/loh_atlas_c5` every five minutes,
treating session-cap rejections as waits, and exits once the kernel
exists (RUNNING/QUEUED/COMPLETE). `kaggle/watch_downloads.py` then
downloads and merges it.

    nohup .venv/bin/python kaggle/queue_c5.py >> data/queue_c5.log 2>&1 &
"""

import pathlib
import subprocess
import time
from datetime import datetime, timezone

REPO = pathlib.Path(__file__).resolve().parent.parent
KERNEL = "harshinisuresha/mycoamr-loh-prone-atlas-c5-repair"


def log(msg):
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[{ts}] {msg}", flush=True)


def status():
    try:
        r = subprocess.run(["kaggle", "kernels", "status", KERNEL],
                           capture_output=True, text=True, timeout=90)
    except Exception as err:
        log(f"status failed: {err!r}")
        return "UNKNOWN"
    out = (r.stdout + r.stderr).strip()
    for token in ("RUNNING", "QUEUED", "COMPLETE", "ERROR"):
        if token in out:
            return token
    return "NOTFOUND"


def main():
    log("queue_c5 watcher started")
    while True:
        st = status()
        if st in ("RUNNING", "QUEUED", "COMPLETE"):
            log(f"C5 already {st}; watcher done")
            return 0
        r = subprocess.run(["kaggle", "kernels", "push", "-p", "kaggle/loh_atlas_c5"],
                           capture_output=True, text=True, timeout=600, cwd=REPO)
        out = (r.stdout + r.stderr).strip()
        if "successfully pushed" in out:
            log("C5 PUSHED")
            return 0
        log(f"C5 push not accepted yet: {out[-200:]}")
        time.sleep(300)


if __name__ == "__main__":
    raise SystemExit(main())

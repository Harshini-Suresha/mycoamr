"""Push one Kaggle kernel as a CPU session slot frees.

Generic form of queue_c5.py (2026-12-17): retries
`kaggle kernels push -p <dir>` every five minutes, treating
session-cap rejections as waits, and exits once the kernel exists
(RUNNING/QUEUED/COMPLETE). `kaggle/watch_downloads.py` handles the
download/integration side.

    nohup .venv/bin/python kaggle/queue_push.py \\
        kaggle/matched_substitution_call_b3_repair \\
        harshinisuresha/mycoamr-matched-substitution-calling-3-repair \\
        >> data/queue_matched_repair.log 2>&1 &
"""

import pathlib
import subprocess
import sys
import time
from datetime import datetime, timezone

REPO = pathlib.Path(__file__).resolve().parent.parent


def log(msg):
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[{ts}] {msg}", flush=True)


def status(kernel):
    try:
        r = subprocess.run(["kaggle", "kernels", "status", kernel],
                           capture_output=True, text=True, timeout=90)
    except Exception as err:
        log(f"status failed: {err!r}")
        return "UNKNOWN"
    out = (r.stdout + r.stderr).strip()
    for token in ("RUNNING", "QUEUED", "COMPLETE", "ERROR"):
        if token in out:
            return token
    return "NOTFOUND"


def main(argv):
    if len(argv) != 3:
        print(__doc__)
        return 2
    rel_dir, kernel = argv[1], argv[2]
    log(f"queue_push watcher started for {kernel} ({rel_dir})")
    while True:
        st = status(kernel)
        if st in ("RUNNING", "QUEUED", "COMPLETE"):
            log(f"{kernel} already {st}; watcher done")
            return 0
        r = subprocess.run(["kaggle", "kernels", "push", "-p", rel_dir],
                           capture_output=True, text=True, timeout=600, cwd=REPO)
        out = (r.stdout + r.stderr).strip()
        if "successfully pushed" in out:
            log(f"{kernel} PUSHED")
            return 0
        log(f"push not accepted yet: {out[-200:]}")
        time.sleep(300)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))

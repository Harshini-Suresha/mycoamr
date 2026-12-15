"""Watch Kaggle CPU slots; push atlas-D kernel when one frees.

Polls the five running CPU kernels every POLL_SECONDS. When fewer
than five are RUNNING, pushes kaggle/loh_atlas_d (from the mycoamr
repo root) and exits after confirming D reaches QUEUED/RUNNING.
Lightweight by design: one subprocess status call per poll.

    .venv/bin/python kaggle/loh_atlas_d/watch_and_push.py
"""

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
D_KERNEL = "harshinisuresha/mycoamr-loh-prone-atlas-d-expansion"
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


def main():
    log(f"watcher started pid={__import__('os').getpid()}")
    while True:
        try:
            states = {k: status(k) for k in CPU_KERNELS}
        except Exception as err:  # transient CLI/network failure: retry
            log(f"status check failed: {err!r}; retrying")
            time.sleep(POLL_SECONDS)
            continue
        n_running = sum(1 for s in states.values() if s == "RUNNING")
        log(f"poll: {n_running}/5 CPU RUNNING " +
            " ".join(f"{k.rsplit('-', 1)[-1]}={s}" for k, s in states.items()))
        if n_running < 5:
            log("slot free; pushing atlas D")
            r = subprocess.run(
                ["kaggle", "kernels", "push", "-p", "kaggle/loh_atlas_d"],
                capture_output=True, text=True, timeout=600,
            )
            log(f"push stdout: {r.stdout.strip()[-500:]}")
            log(f"push stderr: {r.stderr.strip()[-500:]}")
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

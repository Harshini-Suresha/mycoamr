"""Push the v1.38 wave of 10 kernels as Kaggle slots free (2026-12-26).

2026-12-27: CREATE was abandoned for this endpoint and its working directory
removed, so Kaggle is again the only route for v1.38 and this queue is the
thing that finishes it. The kernels are GPU kernels (enable_gpu=True), so they
contend for the 2-session GPU cap, not the 5-session CPU cap, and they do not
compete with the v1.36 and v1.37 CPU batches.

Ordered queue over the 119 registered runs of ANALYSIS_PLAN.md v1.38, 12 per
kernel. Each cycle tries every not-yet-pushed kernel once; session-cap and
quota rejections are waits, not failures, so this never displaces anything
already running -- not the v1.36 batches and not the v1.37 wave, which is
queued ahead of this one. Exits when every kernel in the wave exists
(RUNNING/QUEUED/COMPLETE).

    nohup .venv/bin/python kaggle/queue_v138.py >> data/queue_v138.log 2>&1 &
"""

import pathlib
import subprocess
import time
from datetime import datetime, timezone

REPO = pathlib.Path(__file__).resolve().parent.parent

# Nothing is excluded. Batch 10 was briefly routed to Colab, which was a
# mistake for this user's pattern: free Colab ties the runtime to an open
# browser tab and reclaims it after roughly 90 minutes idle, so it does not
# survive the laptop being turned off. Kaggle queues server-side and does --
# proven here, since v1.37 batches 6-9 finished during a two-hour shutdown.
# Colab is only useful while someone sits at the machine with the tab open.
COLAB_BATCHES = set()

WAVE = [
    (f"kaggle/v138_batch_{n}", f"harshinisuresha/mycoamr-v138-batch-{n}")
    for n in range(1, 11)  # 1-6 already pushed; the loop skips what exists
    if n not in COLAB_BATCHES
]


def log(msg):
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[{ts}] {msg}", flush=True)


def status(kernel):
    try:
        r = subprocess.run(
            ["kaggle", "kernels", "status", kernel],
            capture_output=True,
            text=True,
            timeout=90,
        )
    except Exception as err:
        log(f"status {kernel} failed: {err!r}")
        return "UNKNOWN"
    out = (r.stdout + r.stderr).strip()
    for token in ("RUNNING", "QUEUED", "COMPLETE", "ERROR"):
        if token in out:
            return token
    return "NOTFOUND"


def main():
    log(f"queue_v138 watcher started ({len(WAVE)} kernels, 119 runs)")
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
            r = subprocess.run(
                ["kaggle", "kernels", "push", "-p", rel_dir],
                capture_output=True,
                text=True,
                timeout=600,
                cwd=REPO,
            )
            out = (r.stdout + r.stderr).strip()
            if "successfully pushed" in out:
                log(f"{name}: PUSHED")
                pushed.add(name)
            else:
                log(f"{name}: not yet ({out[-160:]})")
        if len(pushed) == len(WAVE):
            log("queue_v138: whole wave pushed; watcher done")
            return 0
        pending = [k.split("/")[-1] for _, k in WAVE if k.split("/")[-1] not in pushed]
        log(f"queue_v138: pending {pending}")
        time.sleep(300)


if __name__ == "__main__":
    raise SystemExit(main())

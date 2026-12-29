"""Push v1.40's DeepVariant kernels as Kaggle slots free up.

    python kaggle/queue_v140.py

All five CPU slots are busy with v1.37's last batch and v1.38's tail, and a
push beyond the cap is rejected rather than queued, so this waits and retries
instead of failing. It pushes nothing that is already pushed.
"""

from __future__ import annotations

import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
# Kernels 6 and 7 run on Colab (colab/v140_dv_6_colab.ipynb and _7), so the
# five left fit one Kaggle wave instead of two. Excluded here so the same
# eight isolates are not called twice. If Colab fails, clear this set and the
# queue picks them up again.
# Batches 6 and 7 were ported to Colab, but Colab would not run them:
# the free runtime is tied to an open browser tab and the port never
# executed. They are Kaggle's again, so nothing is held back here.
COLAB_KERNELS: set[int] = set()

# v1.40's remaining batches first -- they are the registered, unrun endpoint
# and nothing else is waiting on them. The v1.38 SRA retries follow: they
# recover isolates already lost, so they cost nothing by going second.
WAVE = [(f"kaggle/deepvariant_v140_{n}",
         f"harshinisuresha/mycoamr-deepvariant-v140-batch-{n}")
        for n in range(1, 8) if n not in COLAB_KERNELS]
WAVE += [(f"kaggle/v138_sra_retry_{n}",
          f"harshinisuresha/mycoamr-v138-sra-retry-{n}")
         for n in (1, 2, 3)]
# v1.40's transport retry, per data/validation/transport_retry_policy.md.
WAVE += [("kaggle/v140_retry_1",
          "harshinisuresha/mycoamr-v140-retry-1")]
POLL = 600


def log(msg: str) -> None:
    print(f"[{datetime.now(timezone.utc):%Y-%m-%dT%H:%M:%SZ}] queue: {msg}",
          flush=True)


def status(kernel: str) -> str:
    out = subprocess.run(["kaggle", "kernels", "status", kernel],
                         capture_output=True, text=True).stdout
    for state in ("COMPLETE", "RUNNING", "QUEUED", "ERROR", "CANCEL"):
        if state in out:
            return state
    return "ABSENT"


def main() -> int:
    pending = [(d, k) for d, k in WAVE if status(k) == "ABSENT"]
    log(f"pending {[k.rsplit('-', 1)[-1] for _, k in pending]}")
    while pending:
        directory, kernel = pending[0]
        out = subprocess.run(["kaggle", "kernels", "push", "-p",
                              str(REPO / directory)],
                             capture_output=True, text=True)
        blob = out.stdout + out.stderr
        if "successfully pushed" in blob:
            log(f"pushed {kernel.rsplit('-', 1)[-1]}")
            pending.pop(0)
            time.sleep(30)
            continue
        # A cap rejection is a wait, not a failure: the slot will free.
        # "Maximum" alone is not a slot cap: the weekly GPU quota uses the same
        # word, and reporting it as "slots full" hid a GPU-quota block for
        # hours on 2026-12-29 while four kernels sat unpushed.
        if "quota" in blob.lower():
            log(f"BLOCKED, not a slot cap: {blob.strip()[:120]}")
        elif "Maximum" in blob or "concurrent" in blob.lower():
            log(f"slots full; {len(pending)} left")
        else:
            log(f"unexpected: {blob.strip()[:150]}")
        time.sleep(POLL)
    log("whole wave pushed; watcher done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

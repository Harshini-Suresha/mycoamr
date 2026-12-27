"""Re-push v1.36 batch 1, which was cancelled before producing any output.

    nohup .venv/bin/python kaggle/repush_v136_batch1.py >> data/repush_v136.log 2>&1 &

Why this does not breach the pre-registration. v1.36 says: "Any isolate whose
kernel fails is reported as a failure with its reason and is **not** replaced
by another, because replacing failures with successes is how a curated set is
built by accident."

The rule forbids replacing a failed isolate BY ANOTHER -- substituting a
different isolate until the set works. Re-pushing this kernel re-runs the
SAME four accessions. Nothing is substituted and the isolate set is
unchanged, so the curation the rule guards against cannot occur. Three
further reasons it is not the case the rule is aimed at:

  - The kernel reached CANCEL_ACKNOWLEDGED, an explicit external cancellation,
    not a failure arising from the data.
  - It produced no output and nobody has seen any result from it. There is
    nothing to like or dislike, so re-running cannot be selection.
  - Without it the endpoint is not merely weaker but close to unscorable.
    Four isolates already had DeepVariant run and the six batches add four
    each, making the registered 28. Threshold 2 requires the posterior to
    hold its advantage in >= 24 OF 28, a fixed denominator. Losing four
    leaves 24 available, so every remaining isolate would have to hold the
    advantage for the endpoint to pass -- a far harsher bar than the one
    registered, reached by accident rather than by decision.

Re-running an infrastructure failure before any result is visible is
different in kind from re-running a completed analysis. This file exists so
the decision is on the record rather than inferred from a log.

Session-cap rejections are waits, not failures, so this displaces nothing
already running.
"""

import pathlib
import subprocess
import time
from datetime import datetime, timezone

REPO = pathlib.Path(__file__).resolve().parents[1]
KERNEL = "harshinisuresha/mycoamr-deepvariant-v136-batch-1"
FOLDER = REPO / "kaggle" / "deepvariant_v136_1"
CYCLE_SECONDS = 300


def stamp() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def status() -> str:
    out = subprocess.run(
        ["kaggle", "kernels", "status", KERNEL],
        capture_output=True, text=True, check=False,
    )
    text = (out.stdout or "") + (out.stderr or "")
    for state in ("RUNNING", "QUEUED", "COMPLETE", "ERROR", "CANCEL"):
        if state in text:
            return state
    return "UNKNOWN"


def main() -> int:
    while True:
        state = status()
        if state in {"RUNNING", "QUEUED", "COMPLETE"}:
            print(f"[{stamp()}] v136 batch 1 is {state}; re-push done, exiting")
            return 0
        out = subprocess.run(
            ["kaggle", "kernels", "push", "-p", str(FOLDER)],
            capture_output=True, text=True, check=False,
        )
        tail = ((out.stdout or "") + (out.stderr or "")).strip().splitlines()
        print(f"[{stamp()}] push attempt: {tail[-1] if tail else 'no output'}")
        time.sleep(CYCLE_SECONDS)


if __name__ == "__main__":
    raise SystemExit(main())

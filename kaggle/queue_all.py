"""Push remaining mycoamr kernels as Kaggle slots free (CPU cap 5, GPU cap 2).

Queue (in order, each waits for its precondition):
  1. coste_repair_srr33615100  - single-run repair; tries GPU pool, falls
     back to CPU pool (notebook apt-installs its tools, runs on either).
  2. scott_call_3 repush       - only if the current session ends ERROR
     (old code raises on any failure, so COMPLETE means clean).
  3. deepvariant_batch4        - recreated (kernel was deleted to free a
     slot for the smoke test); only after the smoke kernel COMPLETEs.
  4. loh_atlas_c2 -> c3        - only after the predecessor is terminal.
  5. loh_atlas_d2 -> d3        - only after the predecessor is terminal.

Push rejections due to session caps are waits, not failures. Each task is
pushed at most once by this watcher. Deadline 48 h.

    .venv/bin/python kaggle/queue_all.py >> data/queue_all.log 2>&1 &
"""

import json
import pathlib
import subprocess
import time
from datetime import datetime, timezone

REPO = pathlib.Path(__file__).resolve().parent.parent
POLL_SECONDS = 300
DEADLINE_SECONDS = 48 * 3600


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
    for token in ("RUNNING", "QUEUED", "COMPLETE", "ERROR", "FAILED",
                  "CANCEL_ACKNOWLEDGED"):
        if token in out:
            return token
    if "404" in out or "Cannot access" in out or "Not Found" in out:
        return "NOTFOUND"
    return "UNKNOWN"


def try_push(rel_dir):
    try:
        r = subprocess.run(
            ["kaggle", "kernels", "push", "-p", rel_dir],
            capture_output=True, text=True, timeout=600, cwd=REPO,
        )
    except Exception as err:
        log(f"push {rel_dir} failed: {err!r}")
        return "CAP"
    out = (r.stdout + r.stderr).strip()
    if "successfully pushed" in out:
        return "PUSHED"
    if "session count of" in out and "reached" in out:
        return "CAP"
    log(f"push {rel_dir} unexpected: {out[-300:]}")
    return "CAP"  # transient CLI/network errors also retry next cycle


def set_gpu(rel_dir, flag):
    meta_path = REPO / rel_dir / "kernel-metadata.json"
    meta = json.loads(meta_path.read_text())
    if meta.get("enable_gpu") != flag:
        meta["enable_gpu"] = flag
        meta_path.write_text(json.dumps(meta, indent=1) + "\n")
        log(f"{rel_dir}: enable_gpu={flag}")


def push_with_pool_fallback(rel_dir, prefer_gpu):
    """Try preferred pool; on cap, flip metadata and try the other pool."""
    set_gpu(rel_dir, prefer_gpu)
    res = try_push(rel_dir)
    if res == "PUSHED":
        return res
    set_gpu(rel_dir, not prefer_gpu)
    res2 = try_push(rel_dir)
    set_gpu(rel_dir, prefer_gpu)
    return res2


TERMINAL = ("COMPLETE", "ERROR", "FAILED", "CANCEL_ACKNOWLEDGED")


def main():
    start = time.time()
    done = set()
    smoke = "harshinisuresha/mycoamr-deepvariant-batch4-smoke-srr1544616"
    atlas_c = "harshinisuresha/mycoamr-loh-prone-atlas-c-expansion"
    atlas_d = "harshinisuresha/mycoamr-loh-prone-atlas-d-expansion"
    c2 = "harshinisuresha/mycoamr-loh-prone-atlas-c2-continuation"
    d2 = "harshinisuresha/mycoamr-loh-prone-atlas-d2-continuation"
    scott3 = "harshinisuresha/mycoamr-scott-call-3"

    # (name, rel_dir, kernel_id, precondition_fn)
    # NOTE: coste_repair_srr33615100 task removed 2026-12-15: coste-group-a's
    # 5th run is SRR33615100 itself, so the repair kernel would duplicate it.
    tasks = [
        ("scott1_repush", "kaggle/scott_call_1",
         "harshinisuresha/mycoamr-scott-call-1",
         lambda: status("harshinisuresha/mycoamr-scott-call-1") in ("ERROR", "NOTFOUND")),
        ("scott3_repush", "kaggle/scott_call_3", scott3,
         lambda: status(scott3) in ("ERROR", "NOTFOUND")),
        ("deepvariant_batch4", "kaggle/deepvariant_batch4",
         "harshinisuresha/mycoamr-deepvariant-batch4-orthogonal-calling",
         lambda: status(smoke) == "COMPLETE"),
        ("atlas_c2", "kaggle/loh_atlas_c2", c2,
         lambda: status(atlas_c) in TERMINAL),
        ("atlas_c3", "kaggle/loh_atlas_c3",
         "harshinisuresha/mycoamr-loh-prone-atlas-c3-continuation",
         lambda: status(c2) in TERMINAL),
        ("atlas_d2", "kaggle/loh_atlas_d2", d2,
         lambda: status(atlas_d) in TERMINAL),
        ("atlas_d3", "kaggle/loh_atlas_d3",
         "harshinisuresha/mycoamr-loh-prone-atlas-d3-continuation",
         lambda: status(d2) in TERMINAL),
        # Assembly-level ChroQueTas comparison (notes/chroqueta-scope.md
        # minimum protocol). Lowest priority: pushed only after the
        # atlas chains in each watcher cycle; precondition always met,
        # so the 5-session cap is the only gate.
        ("chroqueta_assembly", "kaggle/chroqueta_assembly",
         "harshinisuresha/mycoamr-chroqueta-assembly-comparison",
         lambda: True),
    ]

    log("queue_all watcher started")
    while time.time() - start < DEADLINE_SECONDS:
        for name, rel_dir, kid, precond in tasks:
            if name in done:
                continue
            try:
                if not precond():
                    continue
                # Guard against double-push after a watcher restart: never
                # push a kernel that is already queued/running/complete.
                if status(kid) in ("RUNNING", "QUEUED", "COMPLETE"):
                    log(f"{name}: {kid} already {status(kid)}; marking done")
                    done.add(name)
                    continue
            except Exception as err:
                log(f"{name}: precondition check failed: {err!r}")
                continue
            log(f"{name}: precondition met, pushing {rel_dir}")
            if name == "coste_repair":
                res = push_with_pool_fallback(rel_dir, prefer_gpu=True)
            else:
                res = try_push(rel_dir)
            if res == "PUSHED":
                log(f"{name}: PUSHED")
                done.add(name)
            else:
                log(f"{name}: waiting for a free session slot")
        if len(done) == len(tasks):
            log("queue_all: all tasks pushed; watcher done")
            return 0
        pending = [n for n, *_ in tasks if n not in done]
        log(f"queue_all: pending {pending}")
        time.sleep(POLL_SECONDS)
    log(f"queue_all: deadline reached, still pending {[n for n, *_ in tasks if n not in done]}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())

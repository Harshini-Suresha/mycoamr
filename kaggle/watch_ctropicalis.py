"""Download and integrate the C. tropicalis calling batches as they finish.

Kept separate from ``watch_downloads.py`` rather than added to it. That
watcher carries a handler per historical cohort and a shared state file;
adding an eighth cohort to it would put this run's integration at the mercy
of a bug in someone else's handler, and the one failure already recorded
there is a silent death of the detached loop.

Seven batches land in ``data/kaggle_downloads/ctropicalis_<n>/`` and are
flattened into ``data/ctropicalis/vcf/`` with their ``depths.tsv`` kept per
batch next to it, which is the layout
``examples/cross_sectional_endpoint.py`` reads. The registered endpoint runs
only when **all seven** batches are in: a partial cohort would give a
perfectly computable rho over whichever isolates happened to finish first,
and the batches are in manifest order, so that subset is not random with
respect to jurisdiction or year. Running it early and looking would also be
the one thing the pre-registration exists to prevent.

Run detached, or better under an external scheduler, as the sibling
watcher's docstring recommends after its loop died once:

    nohup .venv/bin/python kaggle/watch_ctropicalis.py \\
        >> data/watch_ctropicalis.log 2>&1 &

    */10 * * * * cd <repo> && .venv/bin/python kaggle/watch_ctropicalis.py \\
        --once >> data/watch_ctropicalis.log 2>&1
"""

from __future__ import annotations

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
BATCHES = 7
#: Isolates in data/keighley2022_cohort.tsv.
EXPECTED_VCFS = 83
STATE = REPO / "data" / "watch_ctropicalis_state.json"
STAGING = REPO / "data" / "kaggle_downloads"
RESULTS = REPO / "data" / "ctropicalis" / "vcf"
SLUG = "harshinisuresha/mycoamr-c-tropicalis-keighley-2022-batch-{n}"

#: States worth downloading from. Deliberately NOT including ``CANCEL`` or
#: ``CANCEL_ACKNOWLEDGED``.
#:
#: Kaggle reports both for a kernel it created while the batch CPU session cap
#: was full and then never started -- which is what batches 5 and 6 did at
#: 18:02Z. The sibling watcher's list treats ``CANCEL_ACKNOWLEDGED`` as
#: terminal, and the first run of this one inherited that: it downloaded two
#: empty outputs, integrated nought files and marked both batches done. Twenty
#: three isolates would have left the cohort with nothing in the log but two
#: lines reading "flattened 0 file(s)", and the endpoint would have run
#: happily over the other sixty. A cancelled kernel is a kernel to re-push,
#: which ``queue_push.py`` is already doing.
TERMINAL = ("COMPLETE", "ERROR", "FAILED")


def log(msg: str) -> None:
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[{ts}] {msg}", flush=True)


def status(kernel: str) -> str:
    try:
        r = subprocess.run(
            ["kaggle", "kernels", "status", kernel],
            capture_output=True,
            text=True,
            timeout=90,
        )
    except Exception as err:  # a transient CLI failure is not fatal
        log(f"status {kernel} failed: {err!r}")
        return "UNKNOWN"
    out = (r.stdout + r.stderr).strip()
    for token in (
        "RUNNING",
        "QUEUED",
        "COMPLETE",
        "ERROR",
        "CANCEL_ACKNOWLEDGED",
        "CANCEL",
    ):
        if token in out:
            return token
    if "404" in out or "Cannot access" in out or "Not Found" in out:
        return "NOTFOUND"
    return "UNKNOWN"


def download(kernel: str, dest: pathlib.Path) -> bool:
    dest.mkdir(parents=True, exist_ok=True)
    r = subprocess.run(
        ["kaggle", "kernels", "output", kernel, "-p", str(dest)],
        capture_output=True,
        text=True,
        timeout=3600,
        cwd=REPO,
    )
    tail = (r.stdout + r.stderr).strip().splitlines()[-2:]
    log(f"download {kernel} rc={r.returncode} :: {' | '.join(tail)}")
    return r.returncode == 0


def integrate(n: int) -> int:
    """Flatten one batch's VCFs and BEDs into the shared results directory."""
    stage = STAGING / f"ctropicalis_{n}"
    RESULTS.mkdir(parents=True, exist_ok=True)
    moved = 0
    for pattern in ("*.csq.vcf.gz", "*.csq.vcf", "*.cov.bed"):
        for path in sorted(stage.rglob(pattern)):
            shutil.copy2(path, RESULTS / path.name)
            moved += 1
    # depths.tsv is per batch and must not overwrite another batch's, so it
    # is kept beside the results under the batch's own name. The endpoint
    # script is given each with --depths.
    for path in stage.rglob("depths.tsv"):
        shutil.copy2(path, RESULTS.parent / f"depths_batch{n}.tsv")
    log(f"batch {n}: flattened {moved} file(s) into {RESULTS}")
    return moved


def load_state() -> dict[str, list[str]]:
    if STATE.exists():
        data: dict[str, list[str]] = json.loads(STATE.read_text())
        return data
    return {"done": []}


def save_state(state: dict[str, list[str]]) -> None:
    STATE.write_text(json.dumps(state, indent=1) + "\n")


def run_endpoint() -> bool:
    depths: list[str] = []
    for path in sorted(RESULTS.parent.glob("depths_batch*.tsv")):
        depths += ["--depths", str(path.relative_to(REPO))]
    cmd = [
        str(PY),
        "examples/cross_sectional_endpoint.py",
        "--results",
        str(RESULTS.relative_to(REPO)),
        *depths,
        "--out",
        "data/validation/ctropicalis_cross_sectional.md",
        "--json",
        "data/validation/ctropicalis_cross_sectional.json",
    ]
    log(f"run: {' '.join(cmd)}")
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=86400, cwd=REPO)
    log(f"endpoint rc={r.returncode}")
    for line in (r.stdout or "").strip().splitlines()[-8:]:
        log(f"  {line}")
    if r.returncode != 0:
        for line in (r.stderr or "").strip().splitlines()[-6:]:
            log(f"  err: {line}")
    return r.returncode == 0


def poll(state: dict[str, list[str]]) -> list[int]:
    """One pass. Returns the batches still outstanding."""
    done = state["done"]
    pending: list[int] = []
    for n in range(1, BATCHES + 1):
        step = f"batch{n}"
        if step in done:
            continue
        st = status(SLUG.format(n=n))
        log(f"batch {n}: {st}")
        if st in TERMINAL and download(
            SLUG.format(n=n), STAGING / f"ctropicalis_{n}"
        ):
            # A batch counts as done only once it has actually yielded files.
            # Without this a terminal-but-empty kernel -- a cancellation, an
            # ERROR that died before writing anything -- is marked complete
            # and its isolates vanish from the cohort silently. Staying
            # pending for ever is the better failure: the log keeps saying so
            # and the endpoint never runs.
            if integrate(n) > 0:
                done.append(step)
                state["done"] = done
                save_state(state)
                continue
            log(f"batch {n}: {st} but produced no files; staying pending")
        pending.append(n)

    if not pending and "endpoint" not in done:
        vcfs = len(list(RESULTS.glob("*.csq.vcf*")))
        log(f"all {BATCHES} batches in; {vcfs} VCF(s) present, running endpoint")
        if vcfs < EXPECTED_VCFS:
            # Not a refusal to report -- the endpoint script already names the
            # isolates it could not analyse, and a cohort short a few isolates
            # is a reportable result. This only says so in the log, because a
            # count well below 83 means a batch failed rather than a few
            # isolates did.
            log(f"NOTE: {EXPECTED_VCFS - vcfs} isolate(s) short of the manifest")
        if run_endpoint():
            done.append("endpoint")
            state["done"] = done
            save_state(state)
    return pending


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--once",
        action="store_true",
        help="single poll pass then exit (for cron/launchd scheduling)",
    )
    args = parser.parse_args(argv)
    state = load_state()
    log(f"watch_ctropicalis started; already done: {state['done']}")
    while True:
        pending = poll(state)
        if not pending and "endpoint" in state["done"]:
            log("all batches integrated and the endpoint has run; exiting")
            return 0
        if args.once:
            log(f"--once: {len(pending)} batch(es) pending; exiting for scheduler")
            return 0
        time.sleep(POLL_SECONDS)


if __name__ == "__main__":
    raise SystemExit(main())

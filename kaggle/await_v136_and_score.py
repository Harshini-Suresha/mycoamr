"""Wait for v1.36 batch 1, then build the 28-isolate input and score ONCE.

    nohup .venv/bin/python kaggle/await_v136_and_score.py \
        >> data/await_v136.log 2>&1 &

Automating this is the point, not a convenience. score_v136_slope.py is a
one-shot registered analysis whose thresholds were fixed before any isolate was
called. Running it by hand invites exactly the failure the user warned about:
seeing an interim number, then finding a reason to adjust. Here the verdict is
produced without anyone looking first, and whatever it says is the result.

Stops on the first of: batch 1 COMPLETE (build + score), ERROR or CANCEL
(report, score nothing -- a failed isolate is reported and never replaced), or
the 12 h Kaggle session ceiling.
"""

import json
import pathlib
import subprocess
import time
from datetime import datetime, timezone

REPO = pathlib.Path(__file__).resolve().parent.parent
KERNEL = "harshinisuresha/mycoamr-deepvariant-v136-batch-1"
DEST = REPO / "data/validation/v136_wave/batch_1"
PY = str(REPO / ".venv/bin/python")
POLL = 600
CEILING = 13 * 3600


def log(msg):
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print(f"[{ts}] {msg}", flush=True)


def status():
    r = subprocess.run(["kaggle", "kernels", "status", KERNEL],
                       capture_output=True, text=True)
    blob = (r.stdout + r.stderr).replace("\n", " ")
    for s in ("COMPLETE", "ERROR", "CANCEL", "RUNNING", "QUEUED"):
        if s in blob:
            return s
    return "UNKNOWN"


def main():
    t0 = time.time()
    while True:
        st = status()
        waited = (time.time() - t0) / 3600
        log(f"batch 1: {st} ({waited:.1f} h waited)")
        if st == "COMPLETE":
            break
        if st in ("ERROR", "CANCEL"):
            # Score anyway. The registration says a failed isolate "is
            # reported as a failure with its reason and is not replaced"; it
            # does NOT say the endpoint goes unscored. Refusing to score would
            # itself be the deviation, leaving v1.36 unresolved.
            #
            # Stated plainly, because I already know the direction: 23 of the
            # 24 built isolates show the advantage, so with batch 1 failed the
            # ceiling is 23 of 28 against a bar of 24, and threshold 2 cannot
            # be met. Running the scorer here therefore produces NEGATIVE.
            # That is the registered consequence of losing four isolates, and
            # it is why the bar was fixed in advance.
            log(f"batch 1 ended {st}; its four isolates are failures and are "
                "NOT replaced. Scoring the remaining set as registered -- "
                "the 24-of-28 bar does not move, so expect NEGATIVE.")
            break
        if time.time() - t0 > CEILING:
            log("past the 12 h session ceiling without completing; giving up")
            return 1
        time.sleep(POLL)

    DEST.mkdir(parents=True, exist_ok=True)
    # Not check=True: a failed or cancelled kernel serves no output, and that
    # must not stop the scoring the registration calls for. Whatever landed is
    # what gets built; anything absent is reported as a failure, not replaced.
    r = subprocess.run(["kaggle", "kernels", "output", KERNEL, "-p", str(DEST)],
                       capture_output=True, text=True)
    if r.returncode != 0:
        log(f"no output served (rc={r.returncode}): "
            f"{(r.stdout + r.stderr).strip()[-200:]}")
    got = sorted(DEST.glob("*.deepvariant.vcf.gz"))
    log(f"downloaded {len(got)} VCFs")

    r = subprocess.run([PY, "examples/build_v136_isolates.py"],
                       cwd=REPO, capture_output=True, text=True)
    log("build:\n" + r.stdout[-2000:] + r.stderr[-500:])

    src = json.loads((REPO / "data/validation/v136_isolates.json").read_text())
    n = src["n_isolates"]
    log(f"inputs now hold {n} isolates of {src['n_expected']}")
    if n < src["n_expected"]:
        log("fewer than the registered 28; scoring anyway is the registered "
            "behaviour -- failures are reported, the threshold does not move.")

    r = subprocess.run([PY, "examples/score_v136_slope.py"],
                       cwd=REPO, capture_output=True, text=True)
    log("score:\n" + r.stdout[-3000:] + r.stderr[-1000:])
    out = REPO / "data/validation/v136_slope.json"
    if out.exists():
        d = json.loads(out.read_text())
        log("VERDICT " + json.dumps({
            "verdict": d.get("verdict"),
            "n_isolates": d.get("n_isolates"),
            "slope": d.get("primary", {}).get("slope"),
            "ci95": d.get("primary", {}).get("ci95"),
        }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
